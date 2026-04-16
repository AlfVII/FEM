"""3D FEM pilot — 1-turn planar-ER using Elmer's CoilSolver + Whitney AV.

This is a proof-of-concept showing that Elmer's native 3D massive-coil
infrastructure (CoilSolver + WhitneyAVSolver + Coil Start/End BCs)
can be driven from MVB's 3D geometry.

Pipeline
--------
    1. Load MAS JSON, build 3D solids via MVB
    2. Cut each turn with a thin slab to expose two end-cap faces
    3. Build an air box, subtract all solids → pure air domain
    4. Import all bodies into gmsh, fragment, identify faces by bbox
       (coil_start / coil_end on the cut surfaces, outer_air on the box)
    5. Tag physical groups and write .msh
    6. Convert with ElmerGrid to Elmer mesh format
    7. Write a SIF using the steady Whitney-AV template
       (fem/tests/mgdyn_steady_wire is the reference)
    8. Run ElmerSolver and parse Joule heating

Status (2026-04-17)
-------------------
  DC (Simulation Type = Steady):
    WORKS. 1-turn ER at 500 A DC → Joule heating = 85.07 W vs analytic
    92.3 W (I²·R_DC) with 16k tets and 1e-4 linear tol. 39 s wall.

  AC (WhitneyAVHarmonicSolver + CircuitsAndDynamicsHarmonic):
    BLOCKED — ZMUMPS INFO(1)=-10 (singular matrix) with direct solver;
    iterative solver doesn't converge in 5000 iterations at 100 kHz.
    Likely needs gauge-fixing or a different preconditioner setup; the
    reference examples (circuits_harmonic_massive/1962.sif) use
    Linear System Preconditioning = Circuit which also diverged here.

Usage
-----
    # One-off: just re-run the DC pilot on the existing inputs
    python scripts/fem_3d_pilot.py
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SCRATCH = ROOT / "scratch" / "3d"
sys.path.insert(0, "/home/alf/OpenMagnetics/MVB/src")

import cadquery as cq  # noqa: E402
import gmsh  # noqa: E402
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut  # noqa: E402
from OpenMagneticsVirtualBuilder.builder import Builder  # noqa: E402


MAS_PATH = Path("/home/alf/OpenMagnetics/MKF/tests/testData/Test_Winding_Losses_One_Turn_Planar_Sinusoidal_No_Fringing.json")


def build_geometry() -> dict:
    """Return {name: cq.Shape} for core_0, core_1, turn (open), air."""
    mas = json.load(open(MAS_PATH))
    pieces = Builder().get_magnetic(
        mas["magnetic"], project_name="t", export_files=False,
        include_bobbin=False, include_residual_gaps=False,
    )
    cores = [pieces[0].val(), pieces[1].val()]
    turn_closed = pieces[2].val()

    # Cut turn with a 0.8 mm thick slab at +X to expose two flat end-caps
    cut_slab = (
        cq.Workplane("XY").box(0.020, 0.005, 0.0008)
        .translate((0.010, 0.0026, 0))
        .val()
    )
    op = BRepAlgoAPI_Cut(turn_closed.wrapped, cut_slab.wrapped)
    op.Build()
    turn_open = cq.Shape(op.Shape())

    # Air box: 3× largest dim margin
    all_bbs = [s.BoundingBox() for s in cores + [turn_open]]
    x_min = min(b.xmin for b in all_bbs); x_max = max(b.xmax for b in all_bbs)
    y_min = min(b.ymin for b in all_bbs); y_max = max(b.ymax for b in all_bbs)
    z_min = min(b.zmin for b in all_bbs); z_max = max(b.zmax for b in all_bbs)
    L = max(x_max - x_min, y_max - y_min, z_max - z_min)
    margin = 2 * L
    air = (
        cq.Workplane("XY")
        .box(x_max - x_min + 2 * margin, y_max - y_min + 2 * margin, z_max - z_min + 2 * margin)
        .translate(((x_min + x_max) / 2, (y_min + y_max) / 2, (z_min + z_max) / 2))
        .val()
    )
    for solid in cores + [turn_open]:
        op = BRepAlgoAPI_Cut(air.wrapped, solid.wrapped)
        op.Build()
        air = cq.Shape(op.Shape())

    return {"core_0": cores[0], "core_1": cores[1], "turn": turn_open, "air": air}


def mesh_3d(shapes: dict, out_dir: Path, base_name: str) -> None:
    """Write .msh for all shapes with physical groups for volumes + coil/outer surfaces."""
    out_dir.mkdir(parents=True, exist_ok=True)
    for name, shape in shapes.items():
        shape.exportStep(str(out_dir / f"{name}.step"))

    gmsh.initialize(["-nopopup"])
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add(base_name)

    body_tags = {}
    for name in shapes:
        imp = gmsh.model.occ.importShapes(str(out_dir / f"{name}.step"), highestDimOnly=True)
        body_tags[name] = [t for dim, t in imp if dim == 3]
    gmsh.model.occ.synchronize()
    all_dimtags = [(3, t) for tags in body_tags.values() for t in tags]
    gmsh.model.occ.fragment(all_dimtags, [])
    gmsh.model.occ.synchronize()

    # Volume-matching by volume alone breaks when two bodies have nearly
    # identical volumes (core_0 / core_1 differ by <0.1%). Use bbox centroid
    # as well: find the closest (volume, centroid) match. Assign greedily
    # and never re-use a volume.
    used = set()
    def _centroid(vol_tag):
        com = gmsh.model.occ.getCenterOfMass(3, vol_tag)
        return com
    def _target_centroid(shape):
        c = shape.Center()
        return (c.x, c.y, c.z)
    vol_targets = {}
    tag = 1
    all_vols = [t for dim, t in gmsh.model.getEntities(3)]
    for name, shape in shapes.items():
        target_V = shape.Volume()
        target_c = _target_centroid(shape)
        best_v, best_d = None, float("inf")
        for t in all_vols:
            if t in used:
                continue
            mass = gmsh.model.occ.getMass(3, t)
            if abs(mass - target_V) / max(target_V, 1e-12) > 0.02:
                continue
            c = _centroid(t)
            d = ((c[0] - target_c[0]) ** 2 + (c[1] - target_c[1]) ** 2 + (c[2] - target_c[2]) ** 2) ** 0.5
            if d < best_d:
                best_d = d; best_v = t
        vol_targets[name] = best_v
        if best_v is not None:
            used.add(best_v)
            pg = gmsh.model.addPhysicalGroup(3, [best_v], tag)
            gmsh.model.setPhysicalName(3, pg, name)
            tag += 1

    # Coil start/end = flat end-caps of the (cut) turn at z ≈ ±0.4 mm
    turn_tag = vol_targets.get("turn")
    if turn_tag:
        for dim, s in gmsh.model.getBoundary([(3, turn_tag)], oriented=False, recursive=False):
            b = gmsh.model.getBoundingBox(2, s)
            z_mean = 0.5 * (b[2] + b[5])
            z_span = b[5] - b[2]
            if z_span < 1e-5 and abs(abs(z_mean) - 0.4e-3) < 1e-4:
                name = "coil_start" if z_mean < 0 else "coil_end"
                pg = gmsh.model.addPhysicalGroup(2, [s], tag)
                gmsh.model.setPhysicalName(2, pg, name)
                tag += 1

    # Outer air boundary = 6 faces on the air box edges
    air_tag = vol_targets.get("air")
    air_bb = shapes["air"].BoundingBox()
    if air_tag:
        outer = []
        for dim, s in gmsh.model.getBoundary([(3, air_tag)], oriented=False, recursive=False):
            b = gmsh.model.getBoundingBox(2, s)
            if any(abs(b[i] - val) < 1e-5 for i, val in enumerate([air_bb.xmin, air_bb.ymin, air_bb.zmin, air_bb.xmax, air_bb.ymax, air_bb.zmax])):
                outer.append(s)
        if outer:
            pg = gmsh.model.addPhysicalGroup(2, outer, tag)
            gmsh.model.setPhysicalName(2, pg, "outer_air")
            tag += 1

    gmsh.option.setNumber("Mesh.MeshSizeMin", 0.0005)
    gmsh.option.setNumber("Mesh.MeshSizeMax", 0.010)
    gmsh.option.setNumber("Mesh.Algorithm3D", 1)  # Delaunay
    gmsh.model.mesh.generate(3)
    n_tets = len(gmsh.model.mesh.getElementsByType(4)[0])
    gmsh.write(str(out_dir / f"{base_name}.msh"))
    gmsh.finalize()
    print(f"  mesh: {n_tets} tets → {out_dir / f'{base_name}.msh'}")


def convert_to_elmer(out_dir: Path, base_name: str) -> None:
    subprocess.run(["ElmerGrid", "14", "2", f"{base_name}.msh", "-autoclean"],
                   cwd=str(out_dir), check=True, capture_output=True)


SIF_DC_TEMPLATE = """\
! 3D FEM pilot DC (steady) — 1-turn planar ER, CoilSolver + WhitneyAVSolver.
Check Keywords "Warn"

INCLUDE {base_name}/mesh.names

Header 1
   Mesh DB "." "{base_name}"
End

Simulation 1
   Max Output Level = 5
   Coordinate System = Cartesian
   Simulation Type = Steady
   Steady State Max Iterations = 1
   Output Intervals(1) = 1
End

Material 1
   Name = "core"
   Relative Permeability = {core_mu_r}
   Relative Permittivity = 1
   Electric Conductivity = 0
End
Material 2
   Name = "air"
   Relative Permeability = 1
   Relative Permittivity = 1
   Electric Conductivity = 0
End
Material 3
   Name = "copper"
   Relative Permeability = 1
   Relative Permittivity = 1
   Electric Conductivity = {wire_sigma}
End

Body 1
   Name = "core_0"
   Target Bodies(1) = $ core_0
   Equation = 1
   Material = 1
End
Body 2
   Name = "core_1"
   Target Bodies(1) = $ core_1
   Equation = 1
   Material = 1
End
Body 3
   Name = "turn"
   Target Bodies(1) = $ turn
   Equation = 2
   Material = 3
   Body Force = 1
End
Body 4
   Name = "air"
   Target Bodies(1) = $ air
   Equation = 1
   Material = 2
End

Equation 1
   Active Solvers(3) = 2 3 4
End
Equation 2
   Active Solvers(4) = 1 2 3 4
End

Solver 1
   Equation = "CoilSolver"
   Procedure = "CoilSolver" "CoilSolver"
   Linear System Solver = "Iterative"
   Linear System Preconditioning = ilu1
   Linear System Max Iterations = 500
   Linear System Convergence Tolerance = 1e-12
   Linear System Iterative Method = BiCGStabL
   Linear System Residual Output = 100
   Linear System Abort Not Converged = False
   Desired Coil Current = Real {coil_current}
   Nonlinear System Consistent Norm = True
End
Solver 2
   Equation = "MGDynamics"
   Variable = "AV"
   Procedure = "MagnetoDynamics" "WhitneyAVSolver"
   Linear System Symmetric = True
   Linear System Solver = "Iterative"
   Linear System Preconditioning = ilu2
   Edge Basis = True
   Linear System Residual Output = 500
   Linear System Max Iterations = 10000
   Linear System Iterative Method = GCR
   Linear System Convergence Tolerance = 1.0e-4
   Linear System Abort not Converged = False
   Use Magnetic Norm = Logical True
End
Solver 3
   Equation = "MGDynamicsCalc"
   Procedure = "MagnetoDynamics" "MagnetoDynamicsCalcFields"
   Linear System Symmetric = True
   Potential Variable = String "AV"
   Calculate Current Density = Logical True
   Calculate Electric Field = Logical True
   Calculate Magnetic Field Strength = Logical True
   Calculate Joule Heating = True
   Steady State Convergence Tolerance = 0
   Linear System Solver = "Iterative"
   Linear System Preconditioning = None
   Linear System Residual Output = 500
   Linear System Max Iterations = 5000
   Linear System Iterative Method = CG
   Linear System Convergence Tolerance = 1.0e-7
   Calculate Nodal Fields = Logical False
   Impose Body Force Potential = Logical True
   Impose Body Force Current = Logical True
   Discontinuous Bodies = True
End
Solver 4
   Exec Solver = after all
   Equation = "ResultOutput"
   Procedure = "ResultOutputSolve" "ResultOutputSolver"
   Output File Name = pilot_results
   Vtu format = Logical True
   Discontinuous Bodies = Logical True
End

Body Force 1
   Electric Potential = Equals "CoilPot"
End

Boundary Condition 1
   Name = "coil_start"
   Target Boundaries(1) = $ coil_start
   Coil Start = Logical True
   AV {{e}} 1 = Real 0.0
   AV {{e}} 2 = Real 0.0
   AV = Real 0.0
End
Boundary Condition 2
   Name = "coil_end"
   Target Boundaries(1) = $ coil_end
   Coil End = Logical True
   AV {{e}} 1 = Real 0.0
   AV {{e}} 2 = Real 0.0
   AV = Real 0.0
End
Boundary Condition 3
   Name = "outer_air"
   Target Boundaries(1) = $ outer_air
   AV {{e}} 1 = Real 0.0
   AV {{e}} 2 = Real 0.0
End
"""


def write_sif(out_dir: Path, base_name: str, coil_current: float = 500.0,
              core_mu_r: float = 3185.5, wire_sigma: float = 5.911697e7) -> None:
    content = SIF_DC_TEMPLATE.format(
        base_name=base_name, coil_current=coil_current,
        core_mu_r=core_mu_r, wire_sigma=wire_sigma,
    )
    (out_dir / "case.sif").write_text(content)


def run_elmer(out_dir: Path, timeout: int = 300) -> tuple[float | None, str]:
    (out_dir / "ELMERSOLVER_STARTINFO").write_text("case.sif\n")
    proc = subprocess.run(["ElmerSolver"], cwd=str(out_dir), capture_output=True,
                          text=True, timeout=timeout)
    log = proc.stdout + proc.stderr
    P_joule = None
    for line in log.splitlines():
        if "Eddy current power" in line:
            try: P_joule = float(line.split(":")[-1].strip())
            except: pass
    return P_joule, log


def main():
    shapes = build_geometry()
    base_name = "pilot_1T_ER"
    mesh_3d(shapes, SCRATCH, base_name)
    convert_to_elmer(SCRATCH, base_name)
    write_sif(SCRATCH, base_name)
    print("  running Elmer...")
    P, log = run_elmer(SCRATCH)
    if P is not None:
        import math
        R_DC_analytic = 1.71e-8 * 2 * math.pi * 8.6e-3 / (5e-3 * 0.5e-3)
        P_analytic_DC = 500.0 ** 2 * R_DC_analytic  # DC drive, not rms
        print(f"\n=== 3D pilot DC result ===")
        print(f"  Elmer Joule heating = {P:.3f} W")
        print(f"  Analytic I²·R_DC (500 A DC) = {P_analytic_DC:.3f} W")
        print(f"  ratio = {P/P_analytic_DC:.3f}")
    else:
        print("  FAILED — check scratch/3d/case.sif and log")
        print(log[-500:])


if __name__ == "__main__":
    main()
