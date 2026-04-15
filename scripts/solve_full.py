"""End-to-end driver: MAS -> mesh -> Elmer harmonic solve -> print 5 params."""
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, "/home/alf/OpenMagnetics/MVB/src")

from PyOpenMagnetics import PyOpenMagnetics as PyOM
from fem_mas.mas_loader import load_mas, load_core_material, load_wire_material, is_planar
from fem_mas.geometry import build_tagged_solids
from fem_mas.section2d import section_solids_xy
from fem_mas.meshing import build_mesh
from fem_mas.materials import resolve_core, resolve_wire
from fem_mas.run_elmer import build_and_run, build_and_run_transient


def main() -> None:
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("mas", nargs="?", default=str(ROOT / "tests" / "data" / "test_inductor.mas.json"))
    parser.add_argument("--transient", action="store_true",
                        help="Run transient MagnetoDynamics2D instead of harmonic")
    parser.add_argument("--periods", type=int, default=2,
                        help="Number of periods to simulate (last saved); default 2")
    parser.add_argument("--steps", type=int, default=100,
                        help="Timesteps per period; default 100")
    args = parser.parse_args()
    mas_path = Path(args.mas)
    print(f"[solve] MAS = {mas_path}")

    # Read topology from raw MAS; PyOM.process_inputs may reclassify it.
    with open(mas_path) as f:
        raw_mas = json.load(f)
    topology = raw_mas.get("inputs", {}).get("designRequirements", {}).get("topology", "")

    # Check whether voltage signals are real (present in raw MAS) or synthesized
    # by PyOM.process_inputs.  Synthetic voltages must not be used for the
    # magnetizing-current calculation because they are inconsistent with L_m.
    raw_excs = raw_mas.get("inputs", {}).get("operatingPoints", [{}])[0].get("excitationsPerWinding", [])
    has_raw_voltage = bool(raw_excs and "voltage" in raw_excs[0])

    mas = load_mas(mas_path)

    if is_planar(mas):
        print("[solve] WARNING: Planar (printed) winding detected — 2D axisymmetric FEA "
              "may not accurately model PCB spiral windings. Proceeding anyway.")

    op = mas["inputs"]["operatingPoints"][0]
    exc = op["excitationsPerWinding"][0]
    frequency = float(exc["frequency"])
    temperature = float(op["conditions"]["ambientTemperature"])

    # Peak current from the MAS processed waveform (if available), else from
    # peakToPeak/2 of the triangular label.
    def _ac_dc_from_waveform(signal):
        """Return (I_AC_peak, I_DC) — separate DC bias from AC amplitude.

        For core-loss and harmonic FEA we drive the solver with I_AC_peak; the
        DC bias enters only through its I²R contribution to the winding loss
        and through the core bias point (not captured in a linear harmonic
        solve — OK for the first cut).
        """
        wf = signal.get("waveform")
        if wf and "data" in wf:
            data = list(wf["data"])
            I_DC = sum(data) / len(data)
            I_AC_peak = max(abs(v - I_DC) for v in data)
            return I_AC_peak, I_DC
        proc = signal.get("processed", {})
        I_DC = float(proc.get("offset", 0.0))
        pk = proc.get("peak")
        if pk is not None:
            # "peak" is the peak of the AC+DC waveform, so AC = peak - offset
            I_AC_peak = abs(float(pk) - I_DC)
        else:
            I_AC_peak = abs(float(proc.get("peakToPeak", 0.0))) / 2.0
        return I_AC_peak, I_DC

    I_AC_peak, I_DC = _ac_dc_from_waveform(exc["current"])
    I_peak = I_AC_peak  # FEA harmonic drive uses AC amplitude only
    V_primary_peak = None
    V_DC = 0.0
    if "voltage" in exc:
        V_AC, V_DC = _ac_dc_from_waveform(exc["voltage"])
        V_primary_peak = V_AC
    print(f"[mas] I_AC_peak={I_AC_peak:.4f} A  I_DC={I_DC:.4f} A")
    if V_primary_peak is not None:
        print(f"[mas] V_AC_peak={V_primary_peak:.4f} V  V_DC={V_DC:.4f} V")

    # Secondary-side load impedance (AC only)
    Z_load = None
    excs = op["excitationsPerWinding"]
    if len(excs) >= 2 and "voltage" in excs[1] and "current" in excs[1]:
        Vs_ac, _ = _ac_dc_from_waveform(excs[1]["voltage"])
        Is_ac, _ = _ac_dc_from_waveform(excs[1]["current"])
        if Is_ac > 0:
            Z_load = Vs_ac / Is_ac

    # Resolve materials
    core_name = mas["magnetic"]["core"]["functionalDescription"]["material"]
    core_mat = core_name if isinstance(core_name, dict) else load_core_material(core_name)
    core_props = resolve_core(core_mat, temperature, frequency)

    # ---- Residual-gap correction ----
    # MVB does not model very small (<~50 µm) residual gaps in the geometry, so
    # the FEM core is treated as solid ungapped ferrite.  This overestimates L_m
    # by the missing gap reluctance.  We correct μ_r_initial by the ratio of
    # PyOM's gapped vs. ungapped inductance for the same core/coil/operating
    # point, which is a physically sound first-order approximation.
    _gaps = mas["magnetic"]["core"]["functionalDescription"].get("gapping", [])
    if _gaps:
        import copy as _copy
        _mag_gapped = mas["magnetic"]
        _mag_ungapped = _copy.deepcopy(_mag_gapped)
        _mag_ungapped["core"]["functionalDescription"]["gapping"] = []
        try:
            _L_gapped = float(
                PyOM.calculate_inductance_from_number_turns_and_gapping(
                    _mag_gapped["core"], _mag_gapped["coil"], op, {}
                )
            )
            _L_ungapped = float(
                PyOM.calculate_inductance_from_number_turns_and_gapping(
                    _mag_ungapped["core"], _mag_ungapped["coil"], op, {}
                )
            )
            if _L_ungapped > 0:
                _gap_factor = _L_gapped / _L_ungapped
                if 0.01 < _gap_factor < 1.0:
                    core_props.mu_r_initial *= _gap_factor
                    print(f"[core] Applied residual-gap correction: mu_r scaled by {_gap_factor:.4f} -> {core_props.mu_r_initial:.1f}")
        except Exception as _e:
            print(f"[core] Residual-gap correction skipped: {_e}")

    wire_field = mas["magnetic"]["coil"]["functionalDescription"][0]["wire"]
    wire_mat_name = None
    if isinstance(wire_field, dict):
        wire_mat_name = wire_field.get("material")
        # For litz / stranded wires the top-level material may be None; use strand material
        if not isinstance(wire_mat_name, str):
            strand = wire_field.get("strand") or {}
            wire_mat_name = strand.get("material") if isinstance(strand, dict) else None
    wire_mat = load_wire_material(wire_mat_name) if isinstance(wire_mat_name, str) else None
    if wire_mat is None:
        raise RuntimeError(f"Cannot resolve wire material: wire_field={wire_field!r:.200}")
    wire_props = resolve_wire(wire_mat, temperature)

    print(
        f"[mas] f={frequency:.0f} Hz, T={temperature:.1f} C, "
        f"I_peak={I_peak:.3f} A, V_pri_peak={V_primary_peak}"
    )
    print(f"[core] {core_props.name}: mu_r={core_props.mu_r_initial:.1f}, "
          f"sigma={core_props.sigma:.3e}, Steinmetz k={core_props.steinmetz_k:.3e} "
          f"alpha={core_props.steinmetz_alpha:.3f} beta={core_props.steinmetz_beta:.3f}")
    print(f"[wire] {wire_props.name}: sigma={wire_props.sigma:.3e}")

    # Build 3D + section + mesh
    tagged = build_tagged_solids(mas, include_bobbin=False)
    core_type = mas["magnetic"]["core"]["functionalDescription"].get("type", "").lower()
    is_toroidal = core_type == "toroidal"
    if is_toroidal:
        raise NotImplementedError(
            "TODO: 2D planar/axisymmetric solve does not support toroidal cores. "
            "A true 3D model (in progress) is required for accurate toroid simulation."
        )
    faces = section_solids_xy(tagged, axisymmetric=not is_toroidal)

    # Extract air-gap coordinates for local mesh refinement (fringing fields)
    gap_refinements: list[tuple[float, float, float]] = []
    core_fd = mas["magnetic"]["core"]["functionalDescription"]
    for gap in core_fd.get("gapping", []):
        coords = gap.get("coordinates")
        g_len = gap.get("length")
        if coords is not None and g_len is not None:
            # 2D axisymmetric section at z=0: use (r=abs(x), z=y)
            r = abs(float(coords[0]))
            z = float(coords[1])
            gap_refinements.append((r, z, float(g_len)))

    mesh_diag = build_mesh(
        tagged_faces=faces,
        frequency=frequency,
        wire_sigma=wire_props.sigma,
        output_dir=ROOT / "scratch",
        base_name="solve",
        gap_refinements=gap_refinements,
        axisymmetric=not is_toroidal,
    )
    print(f"[mesh] {mesh_diag.msh_path}  cond_elems={mesh_diag.conductor_elem_counts}")
    print(f"[mesh] roles -> tags: {list(mesh_diag.role_to_gmsh_tags)}")

    # Compute per-turn cross-section areas (sum each tag's face area).
    # Each tag is a gmsh surface whose area we can query after import.
    import gmsh
    # We don't want to rerun meshing; instead, compute areas from the original
    # TaggedFace list by role (split into plus/minus half each equal).
    # mesh_diag.role_to_gmsh_tags already has the _plus/_minus keys.
    # Per-winding polarity: first winding +1, others -1 (for a 1:1 transformer,
    # secondary carries the reflected current in the opposite direction).
    winding_names = [w["name"] for w in mas["magnetic"]["coil"]["functionalDescription"]]
    # Detect CMC: no topology and two windings on toroidal core -> same polarity
    core_type = mas["magnetic"]["core"]["functionalDescription"].get("type", "").lower()
    is_cmc = (len(winding_names) == 2 and core_type == "toroidal" and not topology)
    if is_cmc:
        winding_polarity = {name: 1.0 for name in winding_names}
    else:
        winding_polarity = {name: (+1.0 if i == 0 else -1.0) for i, name in enumerate(winding_names)}
    # Number of parallel strands per winding — each strand carries I/n_parallels.
    n_parallels_by_winding = {
        w["name"]: int(w.get("numberParallels", 1))
        for w in mas["magnetic"]["coil"]["functionalDescription"]
    }
    print(f"[coil] parallels per winding: {n_parallels_by_winding}")

    turn_area_by_role: dict[str, float] = {}
    turn_polarity_by_role: dict[str, float] = {}
    turn_n_parallels_by_role: dict[str, int] = {}
    # For toroids: compute threshold from the sectioned core face inner/outer radii.
    toroid_r_threshold = None
    if is_toroidal:
        core_faces = [f for f in faces if f.role == "core"]
        if core_faces:
            cf = core_faces[0].face
            bb = cf.BoundingBox()
            r_outer = max(abs(bb.xmin), abs(bb.xmax), abs(bb.ymin), abs(bb.ymax))
            inner_wires = list(cf.innerWires())
            if inner_wires:
                iw = inner_wires[0]
                iw_pts = []
                for edge in iw.Edges():
                    for t in [0.0, 0.5, 1.0]:
                        p = edge.positionAt(t)
                        iw_pts.append((p.x, p.y))
                r_inner = max((x**2 + y**2)**0.5 for x, y in iw_pts)
            else:
                r_inner = min(abs(bb.xmin), abs(bb.xmax), abs(bb.ymin), abs(bb.ymax))
            toroid_r_threshold = 0.5 * (r_inner + r_outer)
            print(f"[toroid] r_inner={r_inner*1000:.3f} mm, r_outer={r_outer*1000:.3f} mm, threshold={toroid_r_threshold*1000:.3f} mm")

    for tf in faces:
        if tf.role != "turn":
            continue
        base = f"turn_{tf.winding or 'w'}_{tf.index}"
        if is_toroidal:
            # In planar 2D a toroidal turn is represented by two z-directed
            # conductors: one at the inner radius, one at the outer radius.
            # They must carry opposite currents to form a closed loop (see
            # FEMM planar toroid tutorial: inner +I, outer -I).
            bb = tf.face.BoundingBox()
            cx = 0.5 * (bb.xmin + bb.xmax)
            cy = 0.5 * (bb.ymin + bb.ymax)
            r = math.hypot(cx, cy)
            key = base + ("_inner" if r < toroid_r_threshold else "_outer")
            pol = winding_polarity.get(tf.winding or "", 1.0)
            # outer conductor gets opposite current to inner conductor
            if key.endswith("_outer"):
                pol = -pol
        else:
            bb = tf.face.BoundingBox()
            cx = 0.5 * (bb.xmin + bb.xmax)
            key = base + ("_plus" if cx >= 0 else "_minus")
            pol = winding_polarity.get(tf.winding or "", 1.0)
        turn_area_by_role[key] = turn_area_by_role.get(key, 0.0) + tf.face.Area()
        turn_polarity_by_role[key] = pol
        turn_n_parallels_by_role[key] = n_parallels_by_winding.get(tf.winding or "", 1)

    # Effective 3D depth of the section (the extent normal to the cut plane).
    # We section on z=0 so depth is the z-span of the core; take from the 3D
    # bbox of the largest core piece.
    core_bbox_z_span = 0.0
    for ts in tagged:
        if ts.role != "core":
            continue
        b = ts.workplane.val().BoundingBox()
        core_bbox_z_span = max(core_bbox_z_span, b.zmax - b.zmin)
    print(f"[depth] core z-span = {core_bbox_z_span*1000:.2f} mm")

    # Decode the MAS waveform into time samples for the transient solver
    def _waveform_samples(signal: dict, n_samples: int) -> list[float]:
        """Return `n_samples` evenly-spaced I values over one period."""
        wf = signal.get("waveform")
        if wf and "data" in wf:
            raw = list(wf["data"])
            if len(raw) == n_samples:
                return raw
            # Resample with linear interpolation
            import numpy as _np
            x_in = _np.linspace(0, 1, len(raw), endpoint=False)
            x_out = _np.linspace(0, 1, n_samples, endpoint=False)
            return _np.interp(x_out, x_in, raw).tolist()
        # Processed: reconstruct sinusoidal
        proc = signal.get("processed", {})
        I_DC = float(proc.get("offset", 0.0))
        pk = proc.get("peak")
        if pk is not None:
            I_AC = abs(float(pk) - I_DC)
        else:
            I_AC = abs(float(proc.get("peakToPeak", 0.0))) / 2.0
        import math as _math
        return [I_DC + I_AC * _math.sin(2 * _math.pi * i / n_samples) for i in range(n_samples)]

    # Run Elmer
    work_dir = ROOT / "scratch" / "elmer"

    if args.transient:
        # Build per-winding waveform samples
        waveform_by_winding: dict[str, list[float]] = {}
        for exc_i, exc_item in enumerate(op["excitationsPerWinding"]):
            wname = winding_names[exc_i] if exc_i < len(winding_names) else f"w{exc_i}"
            waveform_by_winding[wname] = _waveform_samples(exc_item["current"], args.steps)
        # Reconstruct I_peak from first winding for reference
        I_wf = waveform_by_winding[winding_names[0]] if winding_names else [I_peak]
        I_peak_transient = max(abs(v) for v in I_wf)
        print(f"[transient] waveform I_peak={I_peak_transient:.4f} A over {len(I_wf)} samples")
        results = build_and_run_transient(
            mesh_diag=mesh_diag,
            core_props=core_props,
            wire_props=wire_props,
            frequency=frequency,
            turn_area_by_role=turn_area_by_role,
            turn_polarity_by_role=turn_polarity_by_role,
            turn_n_parallels_by_role=turn_n_parallels_by_role,
            component_depth=core_bbox_z_span,
            work_dir=work_dir,
            temperature=temperature,
            waveform_by_winding=waveform_by_winding,
            I_peak=I_peak_transient,
            n_periods=args.periods,
            n_steps_per_period=args.steps,
            is_toroidal=is_toroidal,
        )
        # Simple R_DC contribution (same as harmonic path)
        # For N parallel strands R_total = R_single / N; each TaggedSolid is
        # one strand, so divide by n_parallels for its winding.
        R_DC_total = 0.0
        for tf in faces:
            if tf.role != "turn":
                continue
            bb = tf.face.BoundingBox()
            r_avg = 0.5 * (bb.xmin + bb.xmax)
            length = 2.0 * 3.141592653589793 * r_avg
            A_wire = tf.face.Area()
            n_par = n_parallels_by_winding.get(tf.winding or "", 1)
            R_DC_total += (1.0 / wire_props.sigma) * length / A_wire / max(n_par, 1)
        import numpy as _np
        I_wf_arr = _np.asarray(I_wf)
        I_rms = float(_np.sqrt(_np.mean(I_wf_arr ** 2)))
        P_cu_total = results.P_cu  # already time-averaged from waveform
        print(f"[pcu transient] R_DC_total = {R_DC_total*1e3:.3f} mΩ, I_rms = {I_rms:.4f} A")
        print(f"[pcu transient] P_cu (time-avg, incl DC bias) = {P_cu_total*1e6:.1f} µW")
    else:
        results = build_and_run(
            mesh_diag=mesh_diag,
            core_props=core_props,
            wire_props=wire_props,
            frequency=frequency,
            I_peak=I_peak,
            turn_area_by_role=turn_area_by_role,
            turn_polarity_by_role=turn_polarity_by_role,
            turn_n_parallels_by_role=turn_n_parallels_by_role,
            component_depth=core_bbox_z_span,
            work_dir=work_dir,
            temperature=temperature,
            V_primary_peak=V_primary_peak if has_raw_voltage else None,
            Z_load=Z_load,
            topology=topology,
            primary_winding=winding_names[0],
            is_toroidal=is_toroidal,
        )
        # Compose total P_cu: FEA result (AC-only) + I_DC² × R_DC
        # For N parallel strands R_total = R_single / N.
        R_DC_total = 0.0
        for tf in faces:
            if tf.role != "turn":
                continue
            bb = tf.face.BoundingBox()
            r_avg = 0.5 * (bb.xmin + bb.xmax)
            length = 2.0 * 3.141592653589793 * r_avg
            A_wire = tf.face.Area()
            n_par = n_parallels_by_winding.get(tf.winding or "", 1)
            R_DC_total += (1.0 / wire_props.sigma) * length / A_wire / max(n_par, 1)
        P_cu_dc_bias = I_DC * I_DC * R_DC_total
        # For toroids we use stranded conductors in the FEM (σ=0) because
        # CircuitsAndDynamics is unstable in Cartesian mode with many circuits.
        # The AC loss must therefore be added analytically.
        if is_toroidal:
            P_cu_ac = 0.5 * I_peak * I_peak * R_DC_total
        else:
            P_cu_ac = results.P_cu
        P_cu_total = P_cu_ac + P_cu_dc_bias
        print(f"[pcu] R_DC_total = {R_DC_total*1e3:.3f} mΩ, I_DC = {I_DC:.3f} A")
        print(f"[pcu] P_cu(AC, FEA) = {P_cu_ac*1e6:.1f} µW, "
              f"P_cu(DC bias) = {P_cu_dc_bias*1e6:.1f} µW")

    print(f"[elmer] case_dir = {results.case_dir}")
    print(f"[elmer] vtu      = {results.vtu_path}")
    print("")
    print("========== FEM results ==========")
    print(f"  L_m (flux-linkage)  = {results.L_m*1e9:.3f} nH")
    if results.L_leak is None:
        print(f"  L_leak               = (undefined for single-winding)")
    else:
        print(f"  L_leak               = {results.L_leak*1e9:.3f} nH")
    print(f"  P_cu (winding)       = {P_cu_total*1e6:.3f} µW")
    print(f"  P_core (iGSE)        = {results.P_core_iGSE*1e6:.3f} µW")
    print(f"  P_core (eddy)        = {results.P_core_eddy*1e6:.3f} µW")
    print(f"  B_peak (core max)    = {results.B_peak_core*1e3:.3f} mT")
    if results.C_matrix:
        print(f"  C matrix [pF]:")
        names = list(results.C_matrix.keys())
        hdr = "            " + "".join(f"{n:>12s}" for n in names)
        print(hdr)
        for i in names:
            row = "    " + f"{i:>8s}  " + "".join(
                f"{results.C_matrix[i][j]*1e12:>12.4f}" for j in names
            )
            print(row)
    elif results.C_stray is not None:
        print(f"  C_stray              = {results.C_stray*1e12:.3f} pF")
    else:
        print(f"  C matrix             = (solve failed)")
    print("=================================")


if __name__ == "__main__":
    main()
