"""Generate an Elmer SIF for a 2D harmonic magnetodynamic run of the sectioned magnetic.

Geometry is already meshed by fem_mas.meshing and written as gmsh .msh; this
module converts it to an Elmer mesh via ElmerGrid and writes case.sif.

Physical groups expected in the mesh:
    air                     (bulk)
    core_<i>                (one per core piece)
    turn_<winding>_<i>      (one per turn; each physical group may contain several
                             fragmented surfaces, representing both crossings of a ring)
"""
from __future__ import annotations
import math
import re
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from .materials import CoreProps, WireProps


ELMERGRID = "/home/alf/elmer/install/bin/ElmerGrid"
ELMERSOLVER = "/home/alf/elmer/install/bin/ElmerSolver"


@dataclass
class ElmerCase:
    work_dir: Path
    mesh_dir: Path          # ElmerGrid output
    sif_path: Path
    physical_to_body: dict[str, int]   # physical name -> Elmer body id


def convert_gmsh_to_elmer(gmsh_msh: Path, work_dir: Path) -> Path:
    """Call ElmerGrid: gmsh .msh (format 14) -> Elmer mesh directory."""
    work_dir.mkdir(parents=True, exist_ok=True)
    # ElmerGrid 14 2 <file>.msh -out <dir>
    # Resolve paths before running with cwd=work_dir: a relative out_dir combined
    # with cwd=work_dir produces a nested path ElmerGrid cannot create.
    gmsh_msh = Path(gmsh_msh).resolve()
    work_dir = Path(work_dir).resolve()
    out_dir = work_dir / "mesh"
    if out_dir.exists():
        import shutil
        shutil.rmtree(out_dir)
    cmd = [ELMERGRID, "14", "2", str(gmsh_msh), "-out", str(out_dir), "-autoclean"]
    res = subprocess.run(cmd, capture_output=True, text=True, cwd=work_dir)
    if res.returncode != 0:
        raise RuntimeError(f"ElmerGrid failed:\n{res.stdout}\n{res.stderr}")
    if not (out_dir / "mesh.names").exists():
        raise RuntimeError(
            f"ElmerGrid returned 0 but mesh.names missing in {out_dir}.\n"
            f"cmd: {' '.join(cmd)}\nstdout:\n{res.stdout}\nstderr:\n{res.stderr}"
        )
    return out_dir


def parse_elmer_mesh_bodies(mesh_dir: Path) -> tuple[dict[str, int], dict[str, int]]:
    """Return ({body_name: body_id}, {boundary_name: boundary_id}).

    mesh.names uses `! ----- names for bodies -----` and
    `! ----- names for boundaries -----` section headers.
    """
    names_file = mesh_dir / "mesh.names"
    bodies: dict[str, int] = {}
    boundaries: dict[str, int] = {}
    mode = None
    if not names_file.exists():
        return bodies, boundaries
    with names_file.open() as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            if s.startswith("!"):
                low = s.lower()
                if "bodies" in low:
                    mode = "body"
                elif "boundaries" in low:
                    mode = "boundary"
                continue
            m = re.match(r"^\$\s*(.+?)\s*=\s*(\d+)\s*$", s)
            if not m:
                continue
            name, idx = m.group(1), int(m.group(2))
            if mode == "body":
                bodies[name] = idx
            elif mode == "boundary":
                boundaries[name] = idx
    return bodies, boundaries


def _winding_name_from_role(role: str) -> str:
    """Extract winding name from turn role like 'turn_Primary_0_plus'."""
    # role format: turn_<winding>_<idx>_<polarity>
    parts = role.split("_")
    # parts[0]='turn', parts[1]=winding, parts[2]=idx, parts[3]=polarity
    return parts[1] if len(parts) >= 2 else role


def _write_circuit_definitions(
    def_path: Path,
    turn_roles: list[str],
    turn_I: dict[str, float],
) -> None:
    """Write a CircuitsAndDynamics .definitions file.

    One circuit per turn body (= one independent current source per physical
    turn cross-section).  Each turn carries the full winding current I so that
    the N-turn series winding produces the correct N×λ flux linkage and the
    correct J distribution for skin/proximity computation.
    """
    N = len(turn_roles)
    lines: list[str] = [f"$ Circuits = {N}", ""]

    for k, role in enumerate(turn_roles, start=1):
        src = f"src{k}"
        lines += [
            f"! Circuit {k}: {role}",
            f"$ C.{k}.variables = 4",
            f"$ C.{k}.A = zeros(4,4)",
            f"$ C.{k}.B = zeros(4,4)",
            f"$ C.{k}.Mre = zeros(4,4)",
            f"$ C.{k}.Mim = zeros(4,4)",
            f"$ C.{k}.perm = zeros(4)",
            f"$ C.{k}.perm(0) = 0",
            f"$ C.{k}.perm(2) = 1",
            f"$ C.{k}.perm(3) = 2",
            f"$ C.{k}.perm(1) = 3",
            f'$ C.{k}.name.1 = "i_{src}"',
            f'$ C.{k}.name.2 = "v_{src}"',
            f'$ C.{k}.name.3 = "i_component({k})"',
            f'$ C.{k}.name.4 = "v_component({k})"',
            f"$ C.{k}.B(0,0) = 1",
            f'$ C.{k}.source.1 = "{src}"',
            f"$ C.{k}.B(1,1) = 1",
            f"$ C.{k}.B(1,3) = 1",
            f"$ C.{k}.B(2,0) = 1",
            f"$ C.{k}.B(2,2) = -1",
            "",
        ]

    def_path.write_text("\n".join(lines))


def write_sif(
    case: "ElmerCaseInputs",
    sif_path: Path,
) -> dict[str, int]:
    """Write the case.sif for a 2D harmonic magnetodynamic solve.

    Uses MagnetoDynamics2DHarmonic with CircuitsAndDynamics to drive each
    turn as a MASSIVE conductor with real conductivity.  This captures skin
    effect, proximity effect, and fringing-field eddy currents from the core
    gap — all purely from FEM without any analytical model.

    Circuit approach: each turn body gets its own circuit (1 current source +
    1 massive component).  The signed amplitude stored in case.turn_J_peak is
    now interpreted as signed current [A], not current density [A/m²].
    """
    # --- Collect ordered list of turn roles ---
    turn_roles = sorted(
        [pname for pname in case.physical_to_body if pname.startswith("turn_")]
    )

    # Write companion circuit definitions file alongside the SIF
    def_path = sif_path.with_suffix(".definitions")
    _write_circuit_definitions(def_path, turn_roles, case.turn_J_peak)

    lines: list[str] = []
    a = lines.append

    a("! Auto-generated by fem_mas.elmer_writer (massive conductor / circuit)")
    a(f'INCLUDE "{def_path.name}"')
    a('INCLUDE "mesh/mesh.names"')
    a("")
    a("Header")
    a("  CHECK KEYWORDS Warn")
    a('  Mesh DB "." "mesh"')
    a('  Include Path ""')
    a('  Results Directory ""')
    a("End")
    a("")

    a("Simulation")
    a('  Max Output Level = 3')
    a(f'  Coordinate System = "{case.coordinate_system}"')
    a('  Coordinate Mapping(3) = 1 2 3')
    a('  Simulation Type = "Steady State"')
    a('  Steady State Max Iterations = 1')
    a(f'  Angular Frequency = {case.omega:.6e}')
    a("End")
    a("")

    a("Constants")
    a("  Permittivity Of Vacuum = 8.8541878128e-12")
    a("  Permeability Of Vacuum = 1.2566370614e-6")
    a("End")
    a("")

    # ---- Bodies / materials ----
    body_idx = 1
    material_idx = 1
    body_to_id: dict[str, int] = {}
    body_blocks: list[str] = []
    material_blocks: list[str] = []

    # Air material
    air_mat_id = material_idx
    material_blocks.append(
        f'Material {air_mat_id}\n'
        f'  Name = "Air"\n'
        f'  Relative Permeability = 1.0\n'
        f'  Electric Conductivity = 0.0\n'
        f'End\n'
    )
    material_idx += 1

    if "air" in case.physical_to_body:
        body_to_id["air"] = body_idx
        tags = case.physical_to_body["air"]
        body_blocks.append(
            f'Body {body_idx}\n'
            f'  Target Bodies({len(tags)}) = {" ".join(str(t) for t in tags)}\n'
            f'  Name = "air"\n'
            f'  Equation = 1\n'
            f'  Material = {air_mat_id}\n'
            f'End\n'
        )
        body_idx += 1

    # Core material (real σ → eddy losses computed by FEM)
    core_mat_id = material_idx
    material_blocks.append(
        f'Material {core_mat_id}\n'
        f'  Name = "{case.core_props.name}"\n'
        f'  Relative Permeability = {case.core_props.mu_r_initial:.4f}\n'
        f'  Electric Conductivity = {case.core_props.sigma:.6e}\n'
        f'End\n'
    )
    material_idx += 1

    for pname, tags in case.physical_to_body.items():
        if not pname.startswith("core_"):
            continue
        body_to_id[pname] = body_idx
        body_blocks.append(
            f'Body {body_idx}\n'
            f'  Target Bodies({len(tags)}) = {" ".join(str(t) for t in tags)}\n'
            f'  Name = "{pname}"\n'
            f'  Equation = 1\n'
            f'  Material = {core_mat_id}\n'
            f'End\n'
        )
        body_idx += 1

    # Wire material — real conductivity so skin/proximity are computed by FEM
    wire_mat_id = material_idx
    material_blocks.append(
        f'Material {wire_mat_id}\n'
        f'  Name = "{case.wire_props.name}"\n'
        f'  Relative Permeability = 1.0\n'
        f'  Electric Conductivity = {case.wire_props.sigma:.6e}\n'
        f'End\n'
    )
    material_idx += 1

    # Turn bodies: Equation 2 (includes the circuits solver — critical for massive conductors).
    # The circuits solver must run ONLY on conductor elements, not on air/core elements.
    for pname, tags in case.physical_to_body.items():
        if not pname.startswith("turn_"):
            continue
        body_to_id[pname] = body_idx
        body_blocks.append(
            f'Body {body_idx}\n'
            f'  Target Bodies({len(tags)}) = {" ".join(str(t) for t in tags)}\n'
            f'  Name = "{pname}"\n'
            f'  Equation = 2\n'
            f'  Material = {wire_mat_id}\n'
            f'End\n'
        )
        body_idx += 1

    a("\n".join(body_blocks))
    a("\n".join(material_blocks))

    # ---- Component blocks: one per turn body ----
    component_blocks: list[str] = []
    for k, pname in enumerate(turn_roles, start=1):
        body_id = body_to_id[pname]
        component_blocks.append(
            f'Component {k}\n'
            f'  Name = String "{pname}"\n'
            f'  Master Bodies(1) = {body_id}\n'
            f'  Coil Type = String Massive\n'
            f'End\n'
        )
    a("\n".join(component_blocks))

    # ---- Circuit body force: signed current [A] per turn source ----
    circuit_bf_lines = ['Body Force 1', '  Name = "Circuit"']
    for k, pname in enumerate(turn_roles, start=1):
        if pname not in case.turn_J_peak:
            raise KeyError(
                f"Turn role {pname!r} has no current assignment in turn_J_peak "
                f"(have: {sorted(case.turn_J_peak)}); refusing to drive it at 0 A.")
        I_val = case.turn_J_peak[pname]  # signed current [A]
        circuit_bf_lines.append(f'  src{k} Re = Real {I_val:.6e}')
        circuit_bf_lines.append(f'  src{k} Im = Real 0.0')
    circuit_bf_lines.append('End')
    a("\n".join(circuit_bf_lines))
    a("")

    # ---- Solvers ----
    a("""
! Solver 1: CircuitsAndDynamicsHarmonic — imposes total current through each
! massive conductor body via circuit equations.  No matrix assembly needed.
Solver 1
  Exec Solver = Always
  Equation = Circuits
  Variable = X
  No Matrix = Logical True
  Procedure = "CircuitsAndDynamics" "CircuitsAndDynamicsHarmonic"
End

! Solver 2: MagnetoDynamics2DHarmonic — main field solve.
! With real σ in conductors, eddy currents (skin + proximity) are computed.
Solver 2
  Equation = Mag
  Variable = A[A re:1 A im:1]
  Procedure = "MagnetoDynamics2D" "MagnetoDynamics2DHarmonic"
  Linear System Symmetric = True
  Export Lagrange Multiplier = Logical True
  Linear System Solver = Direct
  Linear System Direct Method = MUMPS
  Linear System Complex = Logical True
  Linear System Convergence Tolerance = 1.0e-8
  Linear System Max Iterations = 3000
  Linear System Residual Output = 50
  Linear System Abort Not Converged = False
  Nonlinear System Max Iterations = 1
  Nonlinear System Convergence Tolerance = 1.0e-6
End

! Solver 3: MagnetoDynamicsCalcFields — computes B, J, Joule heating from A.
Solver 3
  Equation = CalcFields
  Procedure = "MagnetoDynamics" "MagnetoDynamicsCalcFields"
  Calculate Joule Heating = Logical True
  Calculate Current Density = Logical True
  Calculate Magnetic Field Strength = Logical True
  Calculate Magnetic Flux Density = Logical True
  Linear System Solver = Iterative
  Linear System Iterative Method = BiCGStab
  Linear System Max Iterations = 500
  Linear System Convergence Tolerance = 1.0e-8
  Linear System Preconditioning = ILU0
End

! Solver 4: CircuitsOutput — prints circuit voltages/currents.
Solver 4
  Exec Solver = Always
  Equation = Circuits Output
  Procedure = "CircuitsAndDynamics" "CircuitsOutput"
End

! Solver 5: ResultOutput — writes VTU.
Solver 5
  Exec Solver = After Simulation
  Equation = ResultOutput
  Procedure = "ResultOutputSolve" "ResultOutputSolver"
  Output File Name = "case"
  Vtu Format = Logical True
  Save Geometry Ids = Logical True
End
""")

    # Equation 1: passive bodies (air, core) — no circuits solver
    a("Equation 1")
    a('  Name = "MagDyn_passive"')
    a('  Active Solvers(4) = 2 3 4 5')
    a("End")
    a("")
    # Equation 2: conductor bodies — includes circuits solver (must run ONLY on conductors)
    a("Equation 2")
    a('  Name = "MagDyn_conductor"')
    a('  Active Solvers(5) = 1 2 3 4 5')
    a("End")
    a("")

    # Boundary condition: A=0 on outer air boundary
    a("""Boundary Condition 1
  Target Boundaries(1) = 1
  Name = "OuterAir"
  A re = Real 0.0
  A im = Real 0.0
End
""")

    sif_path.write_text("\n".join(lines))
    return body_to_id


def write_sif_stranded_harmonic(
    case: "ElmerCaseInputs",
    sif_path: Path,
    turn_area_by_role: dict[str, float],
) -> dict[str, int]:
    """Write a stranded-harmonic SIF (no CircuitsAndDynamics).

    Each turn body gets a uniform Current Density body force.
    Wire material uses σ=0 so the solver treats the conductors as
    stranded — skin/proximity are NOT resolved, but the solve is
    robust in Cartesian mode where CircuitsAndDynamics fails with
    many circuits.
    """
    turn_roles = sorted(
        [pname for pname in case.physical_to_body if pname.startswith("turn_")]
    )

    lines: list[str] = []
    a = lines.append

    a("! Auto-generated by fem_mas.elmer_writer (stranded harmonic)")
    a('INCLUDE "mesh/mesh.names"')
    a("")
    a("Header")
    a("  CHECK KEYWORDS Warn")
    a('  Mesh DB "." "mesh"')
    a('  Include Path ""')
    a('  Results Directory ""')
    a("End")
    a("")

    a("Simulation")
    a('  Max Output Level = 3')
    a(f'  Coordinate System = "{case.coordinate_system}"')
    a('  Coordinate Mapping(3) = 1 2 3')
    a('  Simulation Type = "Steady State"')
    a('  Steady State Max Iterations = 1')
    a(f'  Angular Frequency = {case.omega:.6e}')
    a("End")
    a("")

    a("Constants")
    a("  Permittivity Of Vacuum = 8.8541878128e-12")
    a("  Permeability Of Vacuum = 1.2566370614e-6")
    a("End")
    a("")

    body_idx = 1
    material_idx = 1
    body_to_id: dict[str, int] = {}
    body_blocks: list[str] = []
    material_blocks: list[str] = []

    air_mat_id = material_idx
    material_blocks.append(
        f'Material {air_mat_id}\n'
        f'  Name = "Air"\n'
        f'  Relative Permeability = 1.0\n'
        f'  Electric Conductivity = 0.0\n'
        f'End\n'
    )
    material_idx += 1

    if "air" in case.physical_to_body:
        body_to_id["air"] = body_idx
        tags = case.physical_to_body["air"]
        body_blocks.append(
            f'Body {body_idx}\n'
            f'  Target Bodies({len(tags)}) = {" ".join(str(t) for t in tags)}\n'
            f'  Name = "air"\n'
            f'  Equation = 1\n'
            f'  Material = {air_mat_id}\n'
            f'End\n'
        )
        body_idx += 1

    core_mat_id = material_idx
    material_blocks.append(
        f'Material {core_mat_id}\n'
        f'  Name = "{case.core_props.name}"\n'
        f'  Relative Permeability = {case.core_props.mu_r_initial:.4f}\n'
        f'  Electric Conductivity = {case.core_props.sigma:.6e}\n'
        f'End\n'
    )
    material_idx += 1

    for pname, tags in case.physical_to_body.items():
        if not pname.startswith("core_"):
            continue
        body_to_id[pname] = body_idx
        body_blocks.append(
            f'Body {body_idx}\n'
            f'  Target Bodies({len(tags)}) = {" ".join(str(t) for t in tags)}\n'
            f'  Name = "{pname}"\n'
            f'  Equation = 1\n'
            f'  Material = {core_mat_id}\n'
            f'End\n'
        )
        body_idx += 1

    # Stranded wire material — σ=0, current is imposed by body force
    wire_mat_id = material_idx
    material_blocks.append(
        f'Material {wire_mat_id}\n'
        f'  Name = "{case.wire_props.name}_stranded"\n'
        f'  Relative Permeability = 1.0\n'
        f'  Electric Conductivity = 0.0\n'
        f'End\n'
    )
    material_idx += 1

    bodyforce_idx = 1
    bodyforce_blocks: list[str] = []
    for pname in turn_roles:
        tags = case.physical_to_body[pname]
        if pname not in turn_area_by_role:
            raise KeyError(
                f"Turn role {pname!r} missing from turn_area_by_role "
                f"(have: {sorted(turn_area_by_role)}); cannot compute J = I/A.")
        if pname not in case.turn_J_peak:
            raise KeyError(
                f"Turn role {pname!r} missing from turn_J_peak "
                f"(have: {sorted(case.turn_J_peak)}); cannot compute J = I/A.")
        area = turn_area_by_role[pname]
        I_val = case.turn_J_peak[pname]
        # Current density [A/m²] = I [A] / Area [m²]
        J_val = I_val / max(area, 1e-30)
        body_to_id[pname] = body_idx
        body_blocks.append(
            f'Body {body_idx}\n'
            f'  Target Bodies({len(tags)}) = {" ".join(str(t) for t in tags)}\n'
            f'  Name = "{pname}"\n'
            f'  Equation = 1\n'
            f'  Material = {wire_mat_id}\n'
            f'  Body Force = {bodyforce_idx}\n'
            f'End\n'
        )
        body_idx += 1
        bodyforce_blocks.append(
            f'Body Force {bodyforce_idx}\n'
            f'  Name = "{pname}_J"\n'
            f'  Current Density = Real {J_val:.6e}\n'
            f'End\n'
        )
        bodyforce_idx += 1

    a("\n".join(body_blocks))
    a("\n".join(material_blocks))
    a("\n".join(bodyforce_blocks))

    a("""
! Solver 1: MagnetoDynamics2DHarmonic — main field solve.
Solver 1
  Equation = Mag
  Variable = A[A re:1 A im:1]
  Procedure = "MagnetoDynamics2D" "MagnetoDynamics2DHarmonic"
  Linear System Symmetric = True
  Linear System Solver = Direct
  Linear System Direct Method = MUMPS
  Linear System Complex = Logical True
  Linear System Convergence Tolerance = 1.0e-8
  Linear System Max Iterations = 3000
  Linear System Residual Output = 50
  Linear System Abort Not Converged = False
  Nonlinear System Max Iterations = 1
  Nonlinear System Convergence Tolerance = 1.0e-6
End

! Solver 2: bSolver — computes B, J, Joule from A.
! Deprecated in favor of MagnetoDynamicsCalcFields but CalcFields returns
! zero B in Cartesian 2D even with correct A; bSolver still works.
Solver 2
  Equation = CompB
  Variable = -nooutput temp
  Exported Variable 1 = B[B re:2 B im:2]
  Target Variable = "A"
  Procedure = "MagnetoDynamics2D" "bSolver"
  Discontinuous Galerkin = Logical True
  Calculate Joule Heating = Logical True
  Calculate Current Density = Logical True
  Linear System Solver = Iterative
  Linear System Iterative Method = BiCGStab
  Linear System Max Iterations = 500
  Linear System Convergence Tolerance = 1.0e-8
  Linear System Preconditioning = ILU0
End

! Solver 3: ResultOutput — writes VTU.
Solver 3
  Exec Solver = After Simulation
  Equation = ResultOutput
  Procedure = "ResultOutputSolve" "ResultOutputSolver"
  Output File Name = "case"
  Vtu Format = Logical True
  Save Geometry Ids = Logical True
End
""")

    a("Equation 1")
    a('  Name = "MagDyn"')
    a('  Active Solvers(3) = 1 2 3')
    a("End")
    a("")

    a("""Boundary Condition 1
  Target Boundaries(1) = 1
  Name = "OuterAir"
  A re = Real 0.0
  A im = Real 0.0
End
""")

    sif_path.write_text("\n".join(lines))
    return body_to_id


@dataclass
class ElmerCaseInputs:
    omega: float
    physical_to_body: dict[str, list[int]]     # pname -> list of elmer body ids
    core_props: CoreProps
    wire_props: WireProps
    turn_J_peak: dict[str, float]              # pname -> signed I [A] per body (was J in A/m²)
    turn_tag_signs: dict[str, dict[int, int]]  # pname -> {elmer_body_id: +1/-1}
    turn_J_peak_im: dict[str, float] | None = None  # pname -> Im(I) [A] (unused in massive mode)
    coordinate_system: str = "Axi Symmetric"   # or "Cartesian" for toroids


def write_statelec_sif(
    sif_path: Path,
    physical_to_body: dict[str, list[int]],
    boundary_to_id: dict[str, int],
    core_rel_eps: float,
    active_winding: str | None = None,
    coordinate_system: str = "Axi Symmetric",
) -> list[str]:
    """Electrostatic SIF: drive one winding at +1 V, all others grounded.

    When `active_winding` is None the first winding (alphabetically) is driven.
    The resulting Electric Energy density is integrated in post-processing and
    used to build one column of a capacitance matrix (via energy difference
    between pair-wise combinations).
    """
    lines: list[str] = []
    a = lines.append
    a("! Auto-generated by fem_mas.elmer_writer (StatElec)")
    a("Header")
    a("  CHECK KEYWORDS Warn")
    a('  Mesh DB "." "mesh"')
    a("End")
    a("")
    a("Simulation")
    a('  Max Output Level = 4')
    a(f'  Coordinate System = "{coordinate_system}"')
    a('  Coordinate Mapping(3) = 1 2 3')
    a('  Simulation Type = "Steady State"')
    a('  Steady State Max Iterations = 1')
    a("End")
    a("")
    a("Constants")
    a("  Permittivity Of Vacuum = 8.8541878128e-12")
    a("End")
    a("")

    # Materials: air (ε=1), core (ε=core_rel_eps), turn (ε=1 but fixed potential)
    a("Material 1")
    a('  Name = "Air"')
    a("  Relative Permittivity = 1.0")
    a("End")
    a("")
    a("Material 2")
    a('  Name = "Core"')
    a(f"  Relative Permittivity = {core_rel_eps:.3f}")
    a("End")
    a("")
    a("Material 3")
    a('  Name = "Copper"')
    a("  Relative Permittivity = 1.0")
    a("End")
    a("")

    # Bodies: air + core + turns all get the solve (with per-material ε).
    # The conductors' Dirichlet BCs on their surface are enough for the
    # per-winding capacitance extraction via energy integral.
    body_id = 1
    for pname, tags in physical_to_body.items():
        if pname == "air":
            mat = 1
        elif pname.startswith("core_"):
            mat = 2
        elif pname.startswith("turn_"):
            mat = 3
        else:
            continue
        a(f"Body {body_id}")
        a(f'  Target Bodies({len(tags)}) = {" ".join(str(t) for t in tags)}')
        a(f'  Name = "{pname}"')
        a("  Equation = 1")
        a(f"  Material = {mat}")
        a("End")
        a("")
        body_id += 1

    a("""Solver 1
  Equation = "Stat Elec Solver"
  Variable = Potential
  Variable DOFs = 1
  Procedure = "StatElecSolve" "StatElecSolver"
  Calculate Electric Field = True
  Calculate Electric Energy = True
  Linear System Solver = Iterative
  Linear System Iterative Method = BiCGStab
  Linear System Max Iterations = 2000
  Linear System Convergence Tolerance = 1.0e-10
  Linear System Preconditioning = ILU1
  Nonlinear System Max Iterations = 1
End

Solver 2
  Exec Solver = "After Simulation"
  Equation = "ResultOutput"
  Procedure = "ResultOutputSolve" "ResultOutputSolver"
  Output File Name = "statelec"
  Vtu Format = Logical True
  Save Geometry Ids = Logical True
End

Equation 1
  Name = "StatElec"
  Active Solvers(2) = 1 2
  Calculate Electric Energy = True
End
""")

    # Boundary conditions.
    # Order: grounded BCs first, then constraint-mode electrodes (matches
    # Elmer's CapacitanceMatrix2 reference test).
    bc_idx = 1
    winding_order: list[str] = []
    winding_to_bids: dict[str, list[int]] = {}
    core_bids: list[int] = []
    for name, bid in boundary_to_id.items():
        if name.startswith("turn_") and name.endswith("_bnd"):
            parts = name.split("_")
            if len(parts) >= 4:
                wname = parts[1]
                winding_to_bids.setdefault(wname, []).append(bid)
        elif name.startswith("core_") and name.endswith("_bnd"):
            core_bids.append(bid)

    # 1) Far-field ground
    if "outer_air" in boundary_to_id:
        a(f"Boundary Condition {bc_idx}")
        a(f"  Target Boundaries(1) = {boundary_to_id['outer_air']}")
        a('  Name = "OuterAir"')
        a("  Potential = Real 0.0")
        a("End")
        a("")
        bc_idx += 1

    # 2) Cores grounded
    if core_bids:
        a(f"Boundary Condition {bc_idx}")
        a(f"  Target Boundaries({len(core_bids)}) = {' '.join(str(b) for b in core_bids)}")
        a('  Name = "CoreGround"')
        a("  Potential = Real 0.0")
        a("End")
        a("")
        bc_idx += 1

    # 3) Per-winding electrodes. Active winding gets +1 V; others grounded.
    if active_winding is None and winding_to_bids:
        active_winding = sorted(winding_to_bids)[0]
    for wname in sorted(winding_to_bids):
        bids = winding_to_bids[wname]
        winding_order.append(wname)
        pot = 1.0 if wname == active_winding else 0.0
        a(f"Boundary Condition {bc_idx}")
        a(f"  Target Boundaries({len(bids)}) = {' '.join(str(b) for b in bids)}")
        a(f'  Name = "winding_{wname}"')
        a(f"  Potential = Real {pot}")
        a("End")
        a("")
        bc_idx += 1

    sif_path.write_text("\n".join(lines))
    return winding_order


def _elmer_table_waveform(J_samples: list[float], period: float, n_periods: int) -> str:
    """Return an Elmer piecewise-linear table string for periodic J(t).

    Builds a table spanning n_periods * period by repeating J_samples.
    Each entry: "  time  J_value\n".  Returns the full table block
    (without surrounding 'Variable time\\n  Real\\n ... End').
    """
    N = len(J_samples)
    dt = period / N
    rows = []
    for rep in range(n_periods):
        for i, J in enumerate(J_samples):
            t = rep * period + i * dt
            rows.append(f"    {t:.10e}  {J:.6e}")
    # Final point at end of last period (wraps to J[0])
    rows.append(f"    {n_periods * period:.10e}  {J_samples[0]:.6e}")
    return "\n".join(rows)


def write_sif_transient(
    sif_path: Path,
    physical_to_body: dict[str, list[int]],
    core_props: "CoreProps",
    wire_props: "WireProps",
    frequency: float,
    turn_J_samples: dict[str, list[float]],
    n_periods: int = 2,
    n_steps_per_period: int = 100,
    _n_periods_total: int | None = None,  # internal: total periods for table
    coordinate_system: str = "Axi Symmetric",
) -> dict[str, int]:
    """Write a transient MagnetoDynamics2D case SIF.

    Args:
        turn_J_samples: pname -> list of J [A/m²] values at equally-spaced
            instants over ONE period (t = 0 … T*(N-1)/N).  The waveform is
            extended periodically for the full simulation.
        n_periods: total number of periods to run; only the *last* period is
            saved to VTU (Output Intervals trick).
        n_steps_per_period: time steps in each period.
    """
    T = 1.0 / frequency
    dt = T / n_steps_per_period
    n_total = _n_periods_total if _n_periods_total is not None else n_periods
    lines: list[str] = []
    a = lines.append

    a("! Auto-generated by fem_mas.elmer_writer (transient)")
    a("Header")
    a("  CHECK KEYWORDS Warn")
    a('  Mesh DB "." "mesh"')
    a('  Include Path ""')
    a('  Results Directory ""')
    a("End")
    a("")
    a("Simulation")
    a('  Max Output Level = 4')
    a(f'  Coordinate System = "{coordinate_system}"')
    a('  Coordinate Mapping(3) = 1 2 3')
    a('  Simulation Type = "Transient"')
    a('  Timestepping Method = BDF')
    a('  BDF Order = 2')
    # Two intervals: warm-up (n_periods-1) and production (1 period)
    warmup = max(1, n_periods - 1)
    # Output Intervals = N in Elmer means "save every Nth step".  Using a
    # very large number for the warmup interval effectively suppresses output.
    a(f'  Timestep Sizes({2 if warmup > 0 else 1}) = {dt:.10e} {dt:.10e}')
    a(f'  Timestep Intervals({2 if warmup > 0 else 1}) = {warmup * n_steps_per_period} {n_steps_per_period}')
    a(f'  Output Intervals({2 if warmup > 0 else 1}) = 999999999 1')
    a('  Steady State Max Iterations = 1')
    a("End")
    a("")
    a("Constants")
    a("  Permittivity Of Vacuum = 8.8541878128e-12")
    a("  Permeability Of Vacuum = 1.2566370614e-6")
    a("End")
    a("")

    body_idx = 1
    material_idx = 1
    bodyforce_idx = 1
    body_blocks: list[str] = []
    material_blocks: list[str] = []
    bodyforce_blocks: list[str] = []
    body_to_id: dict[str, int] = {}

    # Air material
    air_mat_id = material_idx
    material_blocks.append(
        f'Material {air_mat_id}\n'
        f'  Name = "Air"\n'
        f'  Relative Permeability = 1.0\n'
        f'  Electric Conductivity = 0.0\n'
        f'End\n'
    )
    material_idx += 1
    if "air" in physical_to_body:
        body_to_id["air"] = body_idx
        body_blocks.append(
            f'Body {body_idx}\n'
            f'  Target Bodies({len(physical_to_body["air"])}) = {" ".join(str(t) for t in physical_to_body["air"])}\n'
            f'  Name = "air"\n'
            f'  Equation = 1\n'
            f'  Material = {air_mat_id}\n'
            f'End\n'
        )
        body_idx += 1

    # Core material (with real conductivity — eddy currents captured)
    core_mat_id = material_idx
    material_blocks.append(
        f'Material {core_mat_id}\n'
        f'  Name = "{core_props.name}"\n'
        f'  Relative Permeability = {core_props.mu_r_initial:.4f}\n'
        f'  Electric Conductivity = {core_props.sigma:.6e}\n'
        f'End\n'
    )
    material_idx += 1
    for pname, elmer_tags in physical_to_body.items():
        if not pname.startswith("core_"):
            continue
        body_to_id[pname] = body_idx
        body_blocks.append(
            f'Body {body_idx}\n'
            f'  Target Bodies({len(elmer_tags)}) = {" ".join(str(t) for t in elmer_tags)}\n'
            f'  Name = "{pname}"\n'
            f'  Equation = 1\n'
            f'  Material = {core_mat_id}\n'
            f'End\n'
        )
        body_idx += 1

    # Wire material: stranded (σ=0) — same as harmonic, imposed Current Density
    wire_mat_id = material_idx
    material_blocks.append(
        f'Material {wire_mat_id}\n'
        f'  Name = "{wire_props.name}_stranded"\n'
        f'  Relative Permeability = 1.0\n'
        f'  Electric Conductivity = 0.0\n'
        f'End\n'
    )
    material_idx += 1

    for pname, elmer_tags in physical_to_body.items():
        if not pname.startswith("turn_"):
            continue
        J_samples = turn_J_samples.get(pname)
        if J_samples is None:
            # Zero drive for this role
            J_samples = [0.0]
        bf_id = bodyforce_idx
        if all(abs(v) < 1e-30 for v in J_samples):
            bf_str = f'  Current Density = Real 0.0\n'
        elif len(J_samples) == 1:
            bf_str = f'  Current Density = Real {J_samples[0]:.6e}\n'
        else:
            table_rows = _elmer_table_waveform(J_samples, T, n_total)
            bf_str = (
                f'  Current Density = Variable time\n'
                f'    Real\n'
                f'{table_rows}\n'
                f'    End\n'
            )
        bodyforce_blocks.append(
            f'Body Force {bf_id}\n'
            + bf_str +
            f'End\n'
        )
        bodyforce_idx += 1
        body_to_id[pname] = body_idx
        body_blocks.append(
            f'Body {body_idx}\n'
            f'  Target Bodies({len(elmer_tags)}) = {" ".join(str(t) for t in elmer_tags)}\n'
            f'  Name = "{pname}"\n'
            f'  Equation = 1\n'
            f'  Material = {wire_mat_id}\n'
            f'  Body Force = {bf_id}\n'
            f'End\n'
        )
        body_idx += 1

    a("\n".join(body_blocks))
    a("\n".join(material_blocks))
    a("\n".join(bodyforce_blocks))

    a("""
Solver 1
  Equation = MgDyn2D
  Variable = Az
  Variable DOFs = 1
  Procedure = "MagnetoDynamics2D" "MagnetoDynamics2D"
  Linear System Solver = Iterative
  Linear System Symmetric = True
  Linear System Iterative Method = BicgstabL
  Linear System Preconditioning = ILU
  Linear System ILUT Tolerance = 1.0e-8
  Linear System Convergence Tolerance = 1.0e-10
  Linear System Max Iterations = 2000
  Linear System Residual Output = 100
  Linear System Abort Not Converged = False
  Nonlinear System Max Iterations = 10
  Nonlinear System Convergence Tolerance = 1.0e-6
  Nonlinear System Relaxation Factor = 1
End

Solver 2
  Equation = CalcFields
  Procedure = "MagnetoDynamics" "MagnetoDynamicsCalcFields"
  Calculate Elemental Fields = Logical False
  Calculate Nodal Fields = Logical True
  Calculate Magnetic Flux Density = Logical True
  Calculate Joule Heating = Logical True
  Linear System Solver = Iterative
  Linear System Symmetric = True
  Linear System Iterative Method = BicgstabL
  Linear System Preconditioning = ILU
  Linear System ILUT Tolerance = 1.0e-8
  Linear System Convergence Tolerance = 1.0e-10
  Linear System Max Iterations = 2000
  Linear System Abort Not Converged = False
  Nonlinear System Max Iterations = 1
End

Solver 3
  Exec Solver = "After Timestep"
  Equation = "ResultOutput"
  Procedure = "ResultOutputSolve" "ResultOutputSolver"
  Output File Name = "case"
  Vtu Format = Logical True
  Save Geometry Ids = Logical True
End
""")

    a("Equation 1")
    a('  Name = "MgDyn2DTransient"')
    a('  Active Solvers(3) = 1 2 3')
    a("End")
    a("")

    a("""
Boundary Condition 1
  Target Boundaries(1) = 1
  Name = "OuterAir"
  Az = Real 0.0
End
""")

    sif_path.write_text("\n".join(lines))
    return body_to_id


def run_elmer(work_dir: Path, sif_name: str = "case.sif") -> str:
    (work_dir / "ELMERSOLVER_STARTINFO").write_text(sif_name + "\n")
    res = subprocess.run(
        [ELMERSOLVER, sif_name],
        cwd=work_dir,
        capture_output=True,
        text=True,
    )
    if res.returncode != 0:
        raise RuntimeError(
            f"ElmerSolver failed (rc={res.returncode}):\n"
            f"STDOUT (last 50 lines):\n{chr(10).join(res.stdout.splitlines()[-50:])}\n"
            f"STDERR (last 20 lines):\n{chr(10).join(res.stderr.splitlines()[-20:])}"
        )
    return res.stdout
