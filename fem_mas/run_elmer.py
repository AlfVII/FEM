"""Glue: mesh -> ElmerGrid -> SIF writer -> ElmerSolver -> scalar parse."""
from __future__ import annotations
import math
import os
import re
import shutil
from dataclasses import dataclass
from pathlib import Path

import math
from types import SimpleNamespace


# Intermediate Elmer solver outputs (mesh files, VTU dumps, binary result files)
# eat GBs per run when sweeping many frequencies. By default they're deleted
# once build_and_run{,_transient} has finished post-processing (success or
# failure). Set FEM_KEEP_SCRATCH=1 in the environment to preserve them for
# debugging.
_KEEP_SCRATCH = os.environ.get("FEM_KEEP_SCRATCH") == "1"

# Files worth keeping in a case dir for post-mortem inspection — everything
# else (mesh subdir, VTU dumps, sub-solve dirs, binary result files) gets
# deleted by _cleanup_case.
_KEEP_PATTERNS: tuple[str, ...] = (
    "case.sif",
    "case.definitions",
    "ELMERSOLVER_STARTINFO",
    "scalars.dat",
    "last_run.log",
)


def _cleanup_case(case_dir: Path) -> None:
    """Delete intermediate Elmer outputs in case_dir, preserving only small
    text files (SIF, scalars, logs). Safe to call after the post-processor
    has already consumed the VTU/scalar data.

    Opt out with FEM_KEEP_SCRATCH=1.
    """
    if _KEEP_SCRATCH or not case_dir or not case_dir.exists():
        return
    try:
        for child in case_dir.iterdir():
            if child.is_dir():
                shutil.rmtree(child, ignore_errors=True)
            elif child.name not in _KEEP_PATTERNS:
                try: child.unlink()
                except Exception: pass
    except Exception:
        pass

from .elmer_writer import (
    ElmerCaseInputs,
    convert_gmsh_to_elmer,
    parse_elmer_mesh_bodies,
    run_elmer,
    write_sif,
    write_sif_stranded_harmonic,
    write_sif_transient,
    write_statelec_sif,
)
from .materials import CoreProps, WireProps
from .meshing import MeshDiagnostics


@dataclass
class ElmerResults:
    L_m: float | None
    L_leak: float | None
    P_cu: float | None
    P_core_iGSE: float | None
    P_core_eddy: float | None
    B_peak_core: float | None
    energy_method_L: float | None
    C_stray: float | None                          # legacy scalar (trace of matrix)
    C_matrix: dict[str, dict[str, float]] | None   # full Maxwell C matrix per winding
    raw_scalars_path: Path
    case_dir: Path
    vtu_path: Path


def _per_region_areas(mesh_diag: MeshDiagnostics, role_to_area: dict[str, float]) -> dict[str, float]:
    return role_to_area


def _compute_J_peak(I_peak: float, turn_area: float) -> float:
    return I_peak / turn_area


def build_and_run(
    mesh_diag: MeshDiagnostics,
    core_props: CoreProps,
    wire_props: WireProps,
    frequency: float,
    I_peak: float,
    turn_area_by_role: dict[str, float],
    component_depth: float,
    work_dir: Path,
    temperature: float = 25.0,
    turn_polarity_by_role: dict[str, float] | None = None,
    turn_n_parallels_by_role: dict[str, int] | None = None,
    V_primary_peak: float | None = None,
    Z_load: complex | float | None = None,
    topology: str | None = None,
    primary_winding: str | None = None,
    is_toroidal: bool = False,
    coordinate_system: str | None = None,
) -> ElmerResults:
    work_dir.mkdir(parents=True, exist_ok=True)
    try:
        return _build_and_run_body(
            mesh_diag=mesh_diag, core_props=core_props, wire_props=wire_props,
            frequency=frequency, I_peak=I_peak,
            turn_area_by_role=turn_area_by_role, component_depth=component_depth,
            work_dir=work_dir, temperature=temperature,
            turn_polarity_by_role=turn_polarity_by_role,
            turn_n_parallels_by_role=turn_n_parallels_by_role,
            V_primary_peak=V_primary_peak, Z_load=Z_load,
            topology=topology, primary_winding=primary_winding,
            is_toroidal=is_toroidal, coordinate_system=coordinate_system,
        )
    finally:
        _cleanup_case(work_dir)


def _build_and_run_body(
    mesh_diag: MeshDiagnostics,
    core_props: CoreProps,
    wire_props: WireProps,
    frequency: float,
    I_peak: float,
    turn_area_by_role: dict[str, float],
    component_depth: float,
    work_dir: Path,
    temperature: float = 25.0,
    turn_polarity_by_role: dict[str, float] | None = None,
    turn_n_parallels_by_role: dict[str, int] | None = None,
    V_primary_peak: float | None = None,
    Z_load: complex | float | None = None,
    topology: str | None = None,
    primary_winding: str | None = None,
    is_toroidal: bool = False,
    coordinate_system: str | None = None,
) -> ElmerResults:
    _coord_sys = coordinate_system if coordinate_system is not None else ("Cartesian" if is_toroidal else "Axi Symmetric")
    # 1) Convert gmsh mesh to Elmer
    mesh_dir = convert_gmsh_to_elmer(mesh_diag.msh_path, work_dir)

    # 2) Build physical→Elmer body map from mesh.names
    phys_to_body, phys_to_boundary = parse_elmer_mesh_bodies(mesh_dir)
    physical_to_body: dict[str, list[int]] = {
        name: [bid] for name, bid in phys_to_body.items()
    }

    # 3) Per-turn J_peak, with per-winding polarity applied.
    turn_polarity_by_role = turn_polarity_by_role or {}
    turn_n_parallels = turn_n_parallels_by_role or {}

    turn_windings = sorted({
        role.split("_")[1] for role in turn_area_by_role.keys()
    })
    is_flyback = (topology or "").lower() == "flyback"
    pri_winding = primary_winding or (turn_windings[0] if turn_windings else "")

    def _make_case(role_polarity_override: dict[str, float] | None, I_drive: float | None = None):
        # turn_J_peak now stores signed current [A] per body (not current density)
        turn_I: dict[str, float] = {}
        turn_tag_signs: dict[str, dict[int, int]] = {}
        I0 = I_drive if I_drive is not None else I_peak
        for role, area in turn_area_by_role.items():
            # Override is an already-signed polarity (selector × base polarity),
            # not a bare selector. Callers in run_elmer.py construct it that way.
            if role_polarity_override is not None:
                polarity = role_polarity_override.get(role, 0.0)
            else:
                polarity = turn_polarity_by_role.get(role, 1.0)
            # Flybacks are single-ended inductors in disguise: primary and
            # secondary currents never overlap in time, so the core flux is set
            # by the magnetizing current (primary only in this approximation).
            if is_flyback and len(turn_windings) >= 1:
                if role.split("_")[1] != pri_winding:
                    polarity = 0.0
            n_par = turn_n_parallels.get(role, 1)
            # Planar axisymmetric: _plus/_minus split about r=0 → +1/-1.
            # Toroidal XY annulus: _inner/_outer carry signed polarity already
            # set in solve_full.py, so the per-body sign here is +1 for both
            # halves — the direction comes from the polarity field.
            if role.endswith("_plus"):
                sign = +1.0
            elif role.endswith("_minus"):
                sign = -1.0
            else:
                sign = +1.0
            I_body = I0 / max(n_par, 1) * polarity * sign
            turn_I[role] = I_body
            turn_tag_signs[role] = {
                physical_to_body[role][0]: int(sign),
            } if role in physical_to_body else {}
        return ElmerCaseInputs(
            omega=2.0 * math.pi * frequency,
            physical_to_body=physical_to_body,
            core_props=core_props,
            wire_props=wire_props,
            turn_J_peak=turn_I,
            turn_tag_signs=turn_tag_signs,
            coordinate_system=_coord_sys,
        )

    # 4a) Main solve: OP-assignment excitation.
    case = _make_case(role_polarity_override=None)
    sif_path = work_dir / "case.sif"
    # Cartesian 2D runs (rectangular-post E/EFD/U/C families) must use the
    # stranded (σ=0) writer. CircuitsAndDynamics produces a rank-deficient
    # circuit matrix in Cartesian mode — ZMUMPS fails with INFO(1)=-10 even
    # for 1-turn cases. Axisymmetric (round-post ETD/PQ/RM/…) uses the
    # massive-conductor path, which correctly resolves skin+proximity losses.
    # FEM_FORCE_STRANDED=1 overrides to stranded for any geometry (escape hatch).
    import os as _os
    _force_stranded = _os.environ.get("FEM_FORCE_STRANDED") == "1"
    _use_stranded = _force_stranded or _coord_sys.lower().startswith("cartesian")
    if _use_stranded:
        sif_body_ids = write_sif_stranded_harmonic(case, sif_path, turn_area_by_role)
    else:
        sif_body_ids = write_sif(case, sif_path)
    run_elmer(work_dir)

    # 5a) Post-process main VTU for OP-based results.
    from .postprocess import compute_results, compute_c_stray
    # Elmer may write VTU to work_dir or mesh_dir depending on configuration.
    vtu_path = work_dir / "case_t0001.vtu"
    if not vtu_path.exists():
        vtu_path = mesh_dir / "case_t0001.vtu"
    # For flybacks the main solve already zeros secondary currents; when
    # computing L_m we must also zero their polarity so compute_results
    # doesn't subtract secondary flux linkage from the primary.
    main_turn_polarity = turn_polarity_by_role.copy()
    if is_flyback and len(turn_windings) >= 1:
        for role in list(main_turn_polarity):
            if role.split("_")[1] != pri_winding:
                main_turn_polarity[role] = 0.0
    results = compute_results(
        vtu_path=vtu_path,
        core_props=core_props,
        wire_props=wire_props,
        frequency=frequency,
        I_peak=I_peak,
        body_name_to_tag=phys_to_body,
        temperature=temperature,
        turn_polarity=main_turn_polarity,
        turn_n_parallels=turn_n_parallels,
        coordinate_system=_coord_sys,
        component_depth=component_depth,
    )
    # 4b) Multi-winding path: linear-superposition transformer solve.
    # Run one FEA per winding (all others open) to extract the full N×N
    # inductance matrix.  L_leak is the primary-referred short-circuit value
    # with all other windings shorted: L_leak = 1 / (L⁻¹)[0,0].
    L_leak = None
    L_m = results.L_m
    core_result = results
    cu_result = results
    if len(turn_windings) >= 2 and not is_flyback:
        L_leak = results.L_m  # balanced-OP run ≈ leakage

        def _run_case(override, subdir_name, I_drive: float | None = None):
            import shutil as _sh
            sub = work_dir / subdir_name
            sub.mkdir(exist_ok=True)
            sub_mesh = sub / "mesh"
            if sub_mesh.exists():
                _sh.rmtree(sub_mesh)
            _sh.copytree(mesh_dir, sub_mesh)
            case_x = _make_case(role_polarity_override=override, I_drive=I_drive)
            sif_x = sub / "case.sif"
            if _use_stranded:
                ids_x = write_sif_stranded_harmonic(case_x, sif_x, turn_area_by_role)
            else:
                ids_x = write_sif(case_x, sif_x)
            run_elmer(sub)
            return sub_mesh / "case_t0001.vtu", ids_x

        # Build overrides and run N single-winding solves.
        # Override encodes SIGNED polarity: winding selector (1 or 0) times
        # the pre-computed base polarity per body (handles +inner/-outer split
        # for toroids and +plus/-minus for planar). compute_results' flux
        # integral expects a signed polarity, not a selector.
        overrides: list[dict[str, float]] = []
        vtus: list[Path] = []
        for i, wname in enumerate(turn_windings):
            ov = {
                r: ((1.0 if r.split("_")[1] == wname else 0.0) *
                    turn_polarity_by_role.get(r, 1.0))
                for r in turn_area_by_role
            }
            overrides.append(ov)
            vtu, _ = _run_case(ov, f"w{i}_only")
            vtus.append(vtu)

        # Extract L-matrix: L[i][j] = flux linked by winding j when winding i is driven
        n_w = len(turn_windings)
        L_mat = [[0.0] * n_w for _ in range(n_w)]
        for i in range(n_w):
            for j in range(n_w):
                res_ij = compute_results(
                    vtu_path=vtus[i], core_props=core_props, wire_props=wire_props,
                    frequency=frequency, I_peak=I_peak,
                    body_name_to_tag=phys_to_body, temperature=temperature,
                    turn_polarity=overrides[j], turn_n_parallels=turn_n_parallels,
                    coordinate_system=_coord_sys,
                    component_depth=component_depth,
                )
                L_mat[i][j] = res_ij.L_m

        L_m = L_mat[0][0]
        import numpy as np
        L_arr = np.asarray(L_mat)
        try:
            L_inv = np.linalg.inv(L_arr)
        except np.linalg.LinAlgError as e:
            raise RuntimeError(
                f"Inductance matrix is singular; cannot extract leakage "
                f"inductance. This indicates a broken multi-winding solve. "
                f"L_mat={L_mat}") from e
        L_leak = float(1.0 / L_inv[0, 0])

        # Print matrix
        print("[xfmr] Inductance matrix [H]:")
        for i in range(n_w):
            row = "  " + " ".join(f"L[{i}][{j}]={L_mat[i][j]*1e9:10.2f}nH" for j in range(n_w))
            print(row)
        if L_leak is not None:
            print(f"[xfmr] L_leak (primary, all others shorted) = {L_leak*1e9:.2f} nH")

        # 2-winding load-coupled solve (kept for P_cu accuracy when we have Z_load)
        pri = pri_winding
        sec = turn_windings[1] if len(turn_windings) > 1 else ""
        omega = 2.0 * math.pi * frequency
        L11 = L_mat[0][0]
        L22 = L_mat[1][1]
        M = L_mat[0][1]
        if Z_load is None:
            I_p = I_peak
            I_s = 0.0 + 0.0j
        else:
            I_p = I_peak
            Z = complex(Z_load)
            I_s = -(1j * omega * M * I_p) / (Z + 1j * omega * L22)

        denom = (L11 * L22) ** 0.5
        if denom > 0 and L22 > 0:
            print(f"[xfmr] k_01 = {M/denom:.4f}, Z_load={Z_load}")
        print(f"[xfmr] I_p={I_p:.4f} A, I_sec = {I_s.real:+.4f} + {I_s.imag:+.4f}j A")

        pri_pol = {r: (+1.0 if r.split("_")[1] == pri else 0.0) for r in turn_area_by_role}
        final_case = _make_case(role_polarity_override=pri_pol)
        I_s_mag = abs(I_s)
        for role in list(final_case.turn_J_peak):
            wname = role.split("_")[1]
            if wname == sec:
                sign_body = -1.0 if role.endswith("_minus") else +1.0
                sec_pol = turn_polarity_by_role.get(role, -1.0)
                final_case.turn_J_peak[role] = I_s_mag / max(turn_n_parallels.get(role, 1), 1) * sec_pol * sign_body

        import shutil as _sh
        final_dir = work_dir / "load_coupled"
        final_dir.mkdir(exist_ok=True)
        final_mesh = final_dir / "mesh"
        if final_mesh.exists():
            _sh.rmtree(final_mesh)
        _sh.copytree(mesh_dir, final_mesh)
        sif_final = final_dir / "case.sif"
        if _use_stranded:
            ids_final = write_sif_stranded_harmonic(final_case, sif_final, turn_area_by_role)
        else:
            ids_final = write_sif(final_case, sif_final)
        run_elmer(final_dir)

        # The "effective polarity" for postprocess must record which roles
        # carried real and imag parts so compute_results can rebuild the correct
        # hypothetical J when computing flux linkage. For the core-loss extract
        # we really just want B² per element, which does not depend on this
        # override — pass polarity that matches the applied drives (primary=1
        # for flux integral makes sense since we're interested in B and core
        # loss, not L_m from that run).
        results_final = compute_results(
            vtu_path=final_dir / "mesh" / "case_t0001.vtu",
            core_props=core_props, wire_props=wire_props,
            frequency=frequency, I_peak=I_peak,
            body_name_to_tag=phys_to_body, temperature=temperature,
            turn_polarity=pri_pol, turn_n_parallels=turn_n_parallels,
            coordinate_system=_coord_sys,
            component_depth=component_depth,
        )
        # For P_cu use the load-coupled solve (both currents flowing). For
        # core losses use the primary-only solve instead — in the 2D XY-annulus
        # toroid mode the load-coupled B field develops 1/r singularities
        # at point-like wires that pollute max|B| and the iGSE volume integral.
        # Primary-only gives the physically correct core drive field.
        if is_toroidal:
            results_pri_only = compute_results(
                vtu_path=vtus[0],
                core_props=core_props, wire_props=wire_props,
                frequency=frequency, I_peak=I_peak,
                body_name_to_tag=phys_to_body, temperature=temperature,
                turn_polarity=overrides[0], turn_n_parallels=turn_n_parallels,
                coordinate_system=_coord_sys,
                component_depth=component_depth,
            )
            core_result = results_pri_only
        else:
            core_result = results_final
        cu_result = results_final

        # 4d) Magnetizing-current solve for voltage-fed transformers.
        # The load-coupled solve above uses the actual winding currents, which
        # largely cancel in the core for voltage-fed topologies (Forward, LLC,
        # Push-Pull, etc.).  The core flux is set by the magnetizing current
        # I_mag = V_pri / (jωL11).  Run an extra primary-only solve at I_mag
        # and use its B-field and core loss as the physically correct result.
        if V_primary_peak is not None and L11 > 0:
            omega = 2.0 * math.pi * frequency
            I_mag = V_primary_peak / (omega * L11)
            # Guard against inconsistent voltage data (e.g. CMCs or current
            # transformers where the provided V is incompatible with L_m).
            if 0.001 * I_peak <= I_mag <= 50.0 * I_peak:
                vtu_mag, _ = _run_case(pri_pol, "mag_only", I_drive=I_mag)
                results_mag = compute_results(
                    vtu_path=vtu_mag, core_props=core_props, wire_props=wire_props,
                    frequency=frequency, I_peak=I_mag,
                    body_name_to_tag=phys_to_body, temperature=temperature,
                    turn_polarity=pri_pol, turn_n_parallels=turn_n_parallels,
                    coordinate_system=_coord_sys,
                    component_depth=component_depth,
                )
                core_result = results_mag
                print(f"[xfmr] Magnetizing solve: I_mag={I_mag:.4f} A, "
                      f"B_peak={results_mag.B_peak_core*1e3:.2f} mT, "
                      f"P_core={results_mag.P_core_iGSE*1e6:.1f} µW")
            else:
                print(f"[xfmr] Skipping magnetizing solve: I_mag={I_mag:.3f} A is "
                      f"inconsistent with I_peak={I_peak:.3f} A")

    # 6) Electrostatic: one solve per winding, +1 V on the active winding,
    # all others grounded, cores and far-field grounded. From each solve,
    # integrate the electric energy W_i over the domain, which gives the
    # self-term C_ii = 2·W_i/V². Off-diagonals C_ij (i≠j) are obtained from
    # an additional "pair" solve (primary + secondary both at +1 V) via
    # C_ij = (W_sum - W_i - W_j)/V² — equivalent to the usual Maxwell
    # capacitance formula. For a 2-winding case this takes 3 solves.
    # Skippable via FEM_SKIP_STATELEC=1 for batch sweeps where capacitance
    # isn't needed — saves ~5–30 s per case.
    import os as _os
    if _os.environ.get("FEM_SKIP_STATELEC", "").lower() in ("1", "true", "yes"):
        print("[statelec] skipped (FEM_SKIP_STATELEC set)")
        return _build_elmer_results(
            L_m=L_m, L_leak=L_leak, cu_result=cu_result, core_result=core_result,
            C_matrix=None, C_stray=None, work_dir=work_dir, vtu_path=vtu_path,
        )
    import shutil as _sh
    from .postprocess import compute_c_stray
    statelec_root = work_dir / "statelec"
    statelec_root.mkdir(exist_ok=True)

    # Discover winding names by peeking at the boundary name list.
    all_windings = sorted({
        name.split("_")[1]
        for name in phys_to_boundary.keys()
        if name.startswith("turn_") and name.endswith("_bnd") and len(name.split("_")) >= 4
    })

    def _run_one(active_set: list[str], sub: str) -> float:
        subdir = statelec_root / sub
        subdir.mkdir(exist_ok=True)
        if not (subdir / "mesh").exists():
            _sh.copytree(mesh_dir, subdir / "mesh")
        se_sif = subdir / "statelec.sif"
        # Multi-winding active set: write by setting the first winding in
        # active_set as active; if more, post-process by manual SIF tweak.
        if len(active_set) <= 1:
            write_statelec_sif(
                sif_path=se_sif,
                physical_to_body=physical_to_body,
                boundary_to_id=phys_to_boundary,
                core_rel_eps=10.0,
                active_winding=active_set[0] if active_set else None,
                coordinate_system=_coord_sys,
            )
        else:
            # Multiple winnings at +1 V simultaneously — write once then
            # patch each "Potential = Real 0.0" on the active set.
            write_statelec_sif(
                sif_path=se_sif,
                physical_to_body=physical_to_body,
                boundary_to_id=phys_to_boundary,
                core_rel_eps=10.0,
                active_winding=active_set[0],
                coordinate_system=_coord_sys,
            )
            text = se_sif.read_text()
            for w in active_set[1:]:
                needle = f'Name = "winding_{w}"'
                pos = text.find(needle)
                if pos < 0:
                    continue
                # Replace the following "Potential = Real 0.0" line with 1.0
                end = text.find("End", pos)
                block = text[pos:end]
                new_block = block.replace(
                    "Potential = Real 0.0", "Potential = Real 1.0"
                )
                text = text[:pos] + new_block + text[end:]
            se_sif.write_text(text)
        run_elmer(subdir, sif_name="statelec.sif")
        return compute_c_stray(
            subdir / "mesh" / "statelec_t0001.vtu",
            coordinate_system=_coord_sys,
            component_depth=component_depth,
        )

    C_matrix: dict[str, dict[str, float]] | None = None
    C_stray: float | None = None
    try:
        # 2·W_i per winding  (== C_ii · V², V=1)
        W_self: dict[str, float] = {}
        for w in all_windings:
            W_self[w] = _run_one([w], f"self_{w}") / 2.0  # compute_c_stray returns 2·W, divide back
        # Off-diagonals from pair solves
        W_pair: dict[tuple[str, str], float] = {}
        for i, wi in enumerate(all_windings):
            for wj in all_windings[i + 1:]:
                W_pair[(wi, wj)] = _run_one([wi, wj], f"pair_{wi}_{wj}") / 2.0
        # Build matrix: C_ii = 2·W_i, C_ij = W_i + W_j − W_ij
        C_matrix = {w: {u: 0.0 for u in all_windings} for w in all_windings}
        for w in all_windings:
            C_matrix[w][w] = 2.0 * W_self[w]
        for (wi, wj), wp in W_pair.items():
            C_off = W_self[wi] + W_self[wj] - wp
            C_matrix[wi][wj] = C_off
            C_matrix[wj][wi] = C_off
        if C_matrix and all_windings:
            C_stray = C_matrix[all_windings[0]][all_windings[0]]
    except Exception as e:
        raise RuntimeError(
            f"Electrostatic (statelec) capacitance solve failed: {e}. "
            f"Set FEM_SKIP_STATELEC=1 to skip capacitance extraction.") from e

    return _build_elmer_results(
        L_m=L_m, L_leak=L_leak, cu_result=cu_result, core_result=core_result,
        C_matrix=C_matrix, C_stray=C_stray, work_dir=work_dir, vtu_path=vtu_path,
    )


def _build_elmer_results(
    L_m, L_leak, cu_result, core_result, C_matrix, C_stray, work_dir, vtu_path
) -> "ElmerResults":
    return ElmerResults(
        L_m=L_m,
        L_leak=L_leak,
        P_cu=cu_result.P_cu,
        P_core_iGSE=core_result.P_core_iGSE,
        P_core_eddy=core_result.P_core_eddy,
        B_peak_core=core_result.B_peak_core,
        energy_method_L=core_result.energy_method_L,
        C_stray=C_stray,
        C_matrix=C_matrix,
        raw_scalars_path=work_dir / "scalars.dat",
        case_dir=work_dir,
        vtu_path=vtu_path,
    )


def build_and_run_transient(
    mesh_diag: MeshDiagnostics,
    core_props: CoreProps,
    wire_props: WireProps,
    frequency: float,
    turn_area_by_role: dict[str, float],
    component_depth: float,
    work_dir: Path,
    temperature: float = 25.0,
    turn_polarity_by_role: dict[str, float] | None = None,
    turn_n_parallels_by_role: dict[str, int] | None = None,
    waveform_by_winding: dict[str, list[float]] | None = None,
    I_peak: float = 1.0,
    n_periods: int = 2,
    n_steps_per_period: int = 100,
    is_toroidal: bool = False,
    coordinate_system: str | None = None,
) -> ElmerResults:
    """Transient MagnetoDynamics2D solve with time-varying current drive.

    Args:
        waveform_by_winding: winding_name -> list of I [A] sampled uniformly
            over ONE period.  Length N determines time resolution within the
            period (dt = T/N).  If None, a sinusoidal I_peak*sin(ωt) is used.
        I_peak: peak current [A], used only when waveform_by_winding is None
            for a sinusoidal drive.
    """
    work_dir.mkdir(parents=True, exist_ok=True)
    try:
        return _build_and_run_transient_body(
            mesh_diag=mesh_diag, core_props=core_props, wire_props=wire_props,
            frequency=frequency, turn_area_by_role=turn_area_by_role,
            component_depth=component_depth, work_dir=work_dir,
            temperature=temperature,
            turn_polarity_by_role=turn_polarity_by_role,
            turn_n_parallels_by_role=turn_n_parallels_by_role,
            waveform_by_winding=waveform_by_winding, I_peak=I_peak,
            n_periods=n_periods, n_steps_per_period=n_steps_per_period,
            is_toroidal=is_toroidal, coordinate_system=coordinate_system,
        )
    finally:
        _cleanup_case(work_dir)


def _build_and_run_transient_body(
    mesh_diag: MeshDiagnostics,
    core_props: CoreProps,
    wire_props: WireProps,
    frequency: float,
    turn_area_by_role: dict[str, float],
    component_depth: float,
    work_dir: Path,
    temperature: float = 25.0,
    turn_polarity_by_role: dict[str, float] | None = None,
    turn_n_parallels_by_role: dict[str, int] | None = None,
    waveform_by_winding: dict[str, list[float]] | None = None,
    I_peak: float = 1.0,
    n_periods: int = 2,
    n_steps_per_period: int = 100,
    is_toroidal: bool = False,
    coordinate_system: str | None = None,
) -> ElmerResults:
    _coord_sys = coordinate_system if coordinate_system is not None else (
        "Cartesian" if is_toroidal else "Axi Symmetric"
    )
    mesh_dir = convert_gmsh_to_elmer(mesh_diag.msh_path, work_dir)
    phys_to_body, phys_to_boundary = parse_elmer_mesh_bodies(mesh_dir)
    physical_to_body: dict[str, list[int]] = {
        name: [bid] for name, bid in phys_to_body.items()
    }

    turn_polarity = turn_polarity_by_role or {}
    T = 1.0 / frequency
    omega = 2.0 * math.pi * frequency

    # Build time-varying J samples for each turn role
    def _I_samples_for_winding(wname: str) -> list[float]:
        if waveform_by_winding:
            # A waveform set was supplied: every winding must be in it. A partial
            # set is a wiring bug, not a cue to fabricate a sinusoid for the gap.
            if wname not in waveform_by_winding:
                raise KeyError(
                    f"Winding {wname!r} has no waveform in waveform_by_winding "
                    f"(have: {sorted(waveform_by_winding)}); refusing to fabricate "
                    f"a sinusoidal drive for a partially-specified set.")
            return waveform_by_winding[wname]
        # No waveforms supplied at all: documented single-winding sinusoidal default.
        N = n_steps_per_period
        return [I_peak * math.sin(omega * i * T / N) for i in range(N)]

    turn_J_samples: dict[str, list[float]] = {}
    for role, area in turn_area_by_role.items():
        parts = role.split("_")
        wname = parts[1] if len(parts) >= 2 else "w"
        I_samples = _I_samples_for_winding(wname)
        polarity = turn_polarity.get(role, 1.0)
        sign = -1.0 if role.endswith("_minus") else 1.0
        net_sign = polarity * sign
        n_par = (turn_n_parallels_by_role or {}).get(role, 1)
        # Each parallel strand carries I/n_par
        J_samples = [net_sign * I / max(n_par, 1) / max(area, 1e-30) for I in I_samples]
        turn_J_samples[role] = J_samples

    sif_path = work_dir / "case.sif"
    body_to_id = write_sif_transient(
        sif_path=sif_path,
        physical_to_body=physical_to_body,
        core_props=core_props,
        wire_props=wire_props,
        frequency=frequency,
        turn_J_samples=turn_J_samples,
        n_periods=n_periods,
        n_steps_per_period=n_steps_per_period,
        _n_periods_total=n_periods,
        coordinate_system=_coord_sys,
    )
    print(f"[transient] SIF written: {sif_path}")
    print(f"[transient] running {n_periods} periods × {n_steps_per_period} steps "
          f"at f={frequency:.0f} Hz (dt={T/n_steps_per_period*1e6:.2f} µs)")
    run_elmer(work_dir)

    # Collect saved VTU files (only last period due to Output Intervals).
    # Elmer writes VTUs to the working directory (where ELMERSOLVER_STARTINFO lives).
    vtu_files = sorted(work_dir.glob("case_t*.vtu"))
    if not vtu_files:
        vtu_files = sorted(mesh_dir.glob("case_t*.vtu"))
    # Keep only the last period's files
    if len(vtu_files) > n_steps_per_period:
        vtu_files = vtu_files[-n_steps_per_period:]
    print(f"[transient] {len(vtu_files)} VTU timesteps (last period)")

    # Reconstruct I(t) for the last (saved) period
    # The saved period corresponds to warm-up period(s) having already run.
    # Timestep 0 of the last period starts at t = (n_periods-1) * T.
    # The waveform is periodic so the same I_samples applies.
    winding0 = sorted({role.split("_")[1] for role in turn_area_by_role})[0]
    I_samples_pri = _I_samples_for_winding(winding0)
    # Tile to match n_steps_per_period (may differ from len(I_samples_pri))
    Ns = len(I_samples_pri)
    if Ns != n_steps_per_period:
        import numpy as _np
        I_of_t = _np.interp(
            _np.arange(n_steps_per_period) / n_steps_per_period,
            _np.arange(Ns) / Ns,
            I_samples_pri,
        ).tolist()
    else:
        I_of_t = I_samples_pri

    from .postprocess import compute_results_transient, compute_c_stray
    # Main transient (full waveform): used for P_cu and P_core.
    results = compute_results_transient(
        vtu_paths=vtu_files,
        core_props=core_props,
        wire_props=wire_props,
        frequency=frequency,
        I_peak=I_peak,
        body_name_to_tag=phys_to_body,
        turn_n_parallels=turn_n_parallels_by_role,
        temperature=temperature,
        turn_polarity=turn_polarity,
        I_of_t=I_of_t,
        coordinate_system=_coord_sys,
        component_depth=component_depth,
    )

    # L_m: run a short primary-only transient to get the open-circuit inductance.
    # The combined-drive transient gives A_z = sum of all winding contributions,
    # so extracting L_m from it would require knowing the mutual coupling terms.
    # A 2-period primary-only solve avoids this ambiguity.
    primary_winding = winding0
    all_windings_local = sorted({role.split("_")[1] for role in turn_area_by_role})
    if len(all_windings_local) >= 2:
        import shutil as _sh2
        lm_dir = work_dir / "lm_primary_only"
        lm_dir.mkdir(exist_ok=True)
        if not (lm_dir / "mesh").exists():
            _sh2.copytree(mesh_dir, lm_dir / "mesh")
        # J samples: primary gets sinusoidal I_peak, others get zero
        lm_J_samples: dict[str, list[float]] = {}
        for role, area in turn_area_by_role.items():
            wname = role.split("_")[1] if len(role.split("_")) >= 2 else primary_winding
            if wname == primary_winding:
                sign = -1.0 if role.endswith("_minus") else 1.0
                N = n_steps_per_period
                lm_J_samples[role] = [sign * I_peak * math.sin(omega * i * T / N) / area for i in range(N)]
            else:
                lm_J_samples[role] = [0.0]
        lm_sif = lm_dir / "case.sif"
        lm_ids = write_sif_transient(
            sif_path=lm_sif,
            physical_to_body=physical_to_body,
            core_props=core_props,
            wire_props=wire_props,
            frequency=frequency,
            turn_J_samples=lm_J_samples,
            n_periods=2,
            n_steps_per_period=n_steps_per_period,
            _n_periods_total=2,
            coordinate_system=_coord_sys,
        )
        print(f"[transient] L_m primary-only solve ...")
        run_elmer(lm_dir)
        lm_vtu_files = sorted(lm_dir.glob("case_t*.vtu"))
        if not lm_vtu_files:
            lm_vtu_files = sorted((lm_dir / "mesh").glob("case_t*.vtu"))
        if len(lm_vtu_files) > n_steps_per_period:
            lm_vtu_files = lm_vtu_files[-n_steps_per_period:]
        lm_pol = {role: (1.0 if role.split("_")[1] == primary_winding else 0.0)
                  for role in turn_area_by_role}
        lm_I_of_t = [I_peak * math.sin(omega * i * T / n_steps_per_period) for i in range(n_steps_per_period)]
        results_lm = compute_results_transient(
            vtu_paths=lm_vtu_files,
            core_props=core_props,
            wire_props=wire_props,
            frequency=frequency,
            I_peak=I_peak,
            body_name_to_tag=phys_to_body,
            temperature=temperature,
            turn_polarity=lm_pol,
            I_of_t=lm_I_of_t,
            lm_polarity=lm_pol,
            turn_n_parallels=turn_n_parallels_by_role,
            coordinate_system=_coord_sys,
            component_depth=component_depth,
        )
        L_m_value = results_lm.L_m
        print(f"[transient] L_m (primary-only) = {L_m_value*1e9:.2f} nH")
    else:
        # Single winding: main solve is already primary-only
        lm_pol = {role: 1.0 for role in turn_area_by_role}
        L_m_value = compute_results_transient(
            vtu_paths=vtu_files,
            core_props=core_props,
            wire_props=wire_props,
            frequency=frequency,
            I_peak=I_peak,
            body_name_to_tag=phys_to_body,
            temperature=temperature,
            turn_polarity=lm_pol,
            I_of_t=I_of_t,
            lm_polarity=lm_pol,
            turn_n_parallels=turn_n_parallels_by_role,
            coordinate_system=_coord_sys,
            component_depth=component_depth,
        ).L_m

    # Electrostatic capacitance (same as harmonic pipeline)
    import shutil as _sh
    statelec_root = work_dir / "statelec"
    statelec_root.mkdir(exist_ok=True)
    all_windings = sorted({
        name.split("_")[1]
        for name in phys_to_boundary.keys()
        if name.startswith("turn_") and name.endswith("_bnd") and len(name.split("_")) >= 4
    })

    def _run_one_elec(active_set: list[str], sub: str) -> float:
        subdir = statelec_root / sub
        subdir.mkdir(exist_ok=True)
        if not (subdir / "mesh").exists():
            _sh.copytree(mesh_dir, subdir / "mesh")
        se_sif = subdir / "statelec.sif"
        cs = _coord_sys
        if len(active_set) <= 1:
            write_statelec_sif(se_sif, physical_to_body, phys_to_boundary, 10.0,
                               active_winding=active_set[0] if active_set else None,
                               coordinate_system=cs)
        else:
            write_statelec_sif(se_sif, physical_to_body, phys_to_boundary, 10.0,
                               active_winding=active_set[0],
                               coordinate_system=cs)
            text = se_sif.read_text()
            for w in active_set[1:]:
                needle = f'Name = "winding_{w}"'
                pos = text.find(needle)
                if pos < 0:
                    continue
                end = text.find("End", pos)
                block = text[pos:end]
                new_block = block.replace("Potential = Real 0.0", "Potential = Real 1.0")
                text = text[:pos] + new_block + text[end:]
            se_sif.write_text(text)
        run_elmer(subdir, sif_name="statelec.sif")
        return compute_c_stray(
            subdir / "mesh" / "statelec_t0001.vtu",
            coordinate_system=_coord_sys,
            component_depth=component_depth,
        )

    C_matrix: dict[str, dict[str, float]] | None = None
    C_stray: float | None = None
    try:
        W_self: dict[str, float] = {}
        for w in all_windings:
            W_self[w] = _run_one_elec([w], f"self_{w}") / 2.0
        W_pair: dict[tuple[str, str], float] = {}
        for i, wi in enumerate(all_windings):
            for wj in all_windings[i + 1:]:
                W_pair[(wi, wj)] = _run_one_elec([wi, wj], f"pair_{wi}_{wj}") / 2.0
        C_matrix = {w: {u: 0.0 for u in all_windings} for w in all_windings}
        for w in all_windings:
            C_matrix[w][w] = 2.0 * W_self[w]
        for (wi, wj), wp in W_pair.items():
            C_off = W_self[wi] + W_self[wj] - wp
            C_matrix[wi][wj] = C_off
            C_matrix[wj][wi] = C_off
        if C_matrix and all_windings:
            C_stray = C_matrix[all_windings[0]][all_windings[0]]
    except Exception as e:
        raise RuntimeError(
            f"Electrostatic (statelec) capacitance solve failed: {e}. "
            f"Set FEM_SKIP_STATELEC=1 to skip capacitance extraction.") from e

    L_leak = None  # transient does not yet separate leakage

    return _build_elmer_results(
        L_m=L_m_value, L_leak=L_leak, cu_result=results, core_result=results,
        C_matrix=C_matrix, C_stray=C_stray,
        work_dir=work_dir, vtu_path=vtu_files[-1] if vtu_files else work_dir / "case_t0001.vtu",
    )
