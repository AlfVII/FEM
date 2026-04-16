"""End-to-end driver: MAS -> mesh -> Elmer harmonic solve -> print 5 params."""
import json
import math
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, "/home/alf/OpenMagnetics/MVB/src")

from PyOpenMagnetics import PyOpenMagnetics as PyOM
from fem_mas.mas_loader import (
    load_mas, load_core_material, load_wire_material, is_planar,
    has_rectangular_central_column, central_column_depth,
)
from fem_mas.geometry import build_tagged_solids
from fem_mas.section2d import section_solids_xy, section_solids_rz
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
    parser.add_argument("--work-dir", type=str, default=None,
                        help="Elmer working directory (default: scratch/elmer)")
    parser.add_argument("--base-name", type=str, default="solve",
                        help="Base name for mesh files (default: solve)")
    args = parser.parse_args()
    mas_path = Path(args.mas)
    print(f"[solve] MAS = {mas_path}")

    # Read topology from raw MAS; PyOM.process_inputs may reclassify it.
    try:
        with open(mas_path) as f:
            raw_mas = json.load(f)
    except UnicodeDecodeError:
        with open(mas_path, encoding="latin-1") as f:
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
    # the FEM core is treated as solid ungapped ferrite. This overestimates L_m
    # by the missing gap reluctance. We correct μ_r by L_gapped/L_ungapped where
    # the ratio is computed from a magnetic-circuit reluctance model using the
    # MAS gapping list + processedDescription.columns (previously we tried
    # PyOM.calculate_inductance_from_number_turns_and_gapping but it reads
    # processedDescription, not the gapping list, and returns the same value
    # whether or not gapping is cleared — so the correction was a no-op).
    _core_fd = mas["magnetic"]["core"]["functionalDescription"]
    # Only residual gaps are unmodelled by MVB (build_tagged_solids is called
    # with include_residual_gaps=False). Non-residual gaps ("subtractive",
    # "additive") already appear in the 3D geometry, so correcting for them
    # here would double-count the reluctance.
    _gaps = [g for g in _core_fd.get("gapping", [])
             if (g.get("type") or "residual").lower() == "residual"]
    _pd = mas["magnetic"]["core"].get("processedDescription", {})
    _ep = _pd.get("effectiveParameters", {})
    _columns = _pd.get("columns", [])
    if _gaps and _columns and _ep.get("effectiveLength") and _ep.get("effectiveArea"):
        _l_e = float(_ep["effectiveLength"])
        _A_e = float(_ep["effectiveArea"])
        _mu_r = core_props.mu_r_initial
        # Group gap reluctances (l/A, μ₀ drops out in the ratio) by column.
        # Match gap → column by nearest x-coordinate; gaps on the same column
        # are in series (sum l/A). Central column is in series with the rest;
        # lateral columns are in parallel (reluctance = 1/Σ(1/R_i)).
        def _col_idx(gap_coords):
            gx = float(gap_coords[0]) if gap_coords else 0.0
            best_i, best_d = 0, float("inf")
            for i, col in enumerate(_columns):
                cx = float((col.get("coordinates") or [0.0])[0])
                d = abs(cx - gx)
                if d < best_d:
                    best_d, best_i = d, i
            return best_i
        _per_col: dict[int, float] = {}
        for g in _gaps:
            g_len = g.get("length")
            g_area = g.get("area")
            if g_len is None or not g_area or g_area <= 0:
                continue
            ci = _col_idx(g.get("coordinates"))
            _per_col[ci] = _per_col.get(ci, 0.0) + float(g_len) / float(g_area)
        # Combine per column: central = series, laterals = parallel.
        _R_gap_central = 0.0
        _R_gap_lateral_inv = 0.0
        for ci, r in _per_col.items():
            if ci < len(_columns) and _columns[ci].get("type") == "central":
                _R_gap_central += r
            elif r > 0:
                _R_gap_lateral_inv += 1.0 / r
        _R_gap_lateral = 1.0 / _R_gap_lateral_inv if _R_gap_lateral_inv > 0 else 0.0
        _R_core = _l_e / (_mu_r * _A_e)
        _R_total = _R_core + _R_gap_central + _R_gap_lateral
        if _R_total > 0:
            _gap_factor = _R_core / _R_total
            if 0.001 < _gap_factor < 1.0:
                core_props.mu_r_initial *= _gap_factor
                print(f"[core] Residual-gap correction: μ_r × {_gap_factor:.4f} "
                      f"→ {core_props.mu_r_initial:.1f} "
                      f"(R_core={_R_core:.3e}, R_gap_c={_R_gap_central:.3e}, "
                      f"R_gap_lat={_R_gap_lateral:.3e})")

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
    # Phase 2 WIP: RZ axisymmetric path is implemented end-to-end but the
    # physics is wrong — Elmer's A_φ axisymmetric solver treats the sectioned
    # turn faces as poloidal ring conductors (J_φ). A real toroid winding
    # carries axial current (J_z) up the inner leg and down the outer leg,
    # producing a toroidal B_φ field. Correct modelling needs a different
    # Elmer formulation (e.g. axisymmetric-toroidal / H_φ scalar). For now
    # the default stays on the legacy XY-annulus. Set FEM_TOROID_MODE=rz to
    # force the (currently non-physical) RZ path for experimentation.
    toroid_mode = os.environ.get("FEM_TOROID_MODE", "xy").lower()
    use_rz_toroid = is_toroidal and toroid_mode == "rz"
    # For all downstream code (meshing split, Elmer writer, stack multiplier,
    # R_DC computation) the RZ toroid behaves like a planar axisymmetric case:
    # massive-conductor SIF writer, proper 2πr integration, stacked cores
    # captured geometrically in the y=0 slice. Only the legacy XY path still
    # sets is_toroidal_xy = True.
    is_toroidal_xy = is_toroidal and not use_rz_toroid
    if is_toroidal:
        print(f"[toroid] mode = {'RZ axisymmetric' if use_rz_toroid else 'XY annulus (legacy)'}")
    # Rectangular-post cores (E/EQ/EL/EFD/U/C) must use Cartesian 2D — the
    # axisymmetric revolution misrepresents the center-post cross-section area.
    # Round-post families (ER/ETD/EC/PQ/RM/P) continue to use axisymmetric.
    # Planar (PCB-spiral) windings are handled by benchmark_planar_fem.py which
    # uses avg_turn_length as the extrusion depth — don't route them here,
    # because the _plus/_minus split assumes round-wire turns wrapping the post.
    use_cartesian_rect = (
        (not is_toroidal)
        and has_rectangular_central_column(mas)
        and not is_planar(mas)
    )
    cart_depth = central_column_depth(mas) if use_cartesian_rect else None
    if use_cartesian_rect:
        print(f"[core] rectangular central column detected → Cartesian 2D "
              f"(depth = {cart_depth*1000:.2f} mm)" if cart_depth else
              "[core] rectangular central column detected → Cartesian 2D")
    # Shrink turn faces only for XY toroids (where tight multilayer windings
    # have near-touching wires that OCC fragment merges). RZ builds ring
    # primitives directly from MAS coords — no fragment risk.
    if use_rz_toroid:
        faces = section_solids_rz(tagged, mas)
    else:
        # Axisymmetric clip only when we'll actually solve axisymmetrically:
        # round-post non-toroidal cores. Cartesian paths (toroid XY, rect-post
        # E-core, planar) keep the full XY section.
        _use_axi = (not is_toroidal_xy) and (not use_cartesian_rect)
        faces = section_solids_xy(
            tagged,
            axisymmetric=_use_axi,
            turn_shrink=0.98 if (is_toroidal_xy or use_cartesian_rect) else 1.0,
        )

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
        base_name=args.base_name,
        gap_refinements=gap_refinements,
        axisymmetric=(not is_toroidal_xy) and (not use_cartesian_rect),
        toroid_rz_mode=use_rz_toroid,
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
    # For XY toroids: compute threshold from sectioned core face inner/outer radii.
    # RZ path doesn't need this — ring-conductor sub-face identity is already
    # encoded in TaggedFace.sub at section-emission time.
    toroid_r_threshold = None
    if is_toroidal_xy:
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

    if use_rz_toroid:
        # RZ path: each turn TaggedFace is already labelled sub=0 (inner) or
        # sub=1 (outer) by section_solids_rz, with multiplicity = number of
        # physical MAS turns collapsed into that ring. Polarity encodes the
        # mult so drive (I_body = I·pol) and flux integration (linkage = Σ pol·Φ)
        # together produce the N²·L_1turn series inductance automatically.
        for tf in faces:
            if tf.role != "turn":
                continue
            wname = tf.winding or "w"
            base = f"turn_{wname}_{tf.index}"
            suffix = "_inner" if tf.sub == 0 else "_outer"
            key = base + suffix
            pol_w = winding_polarity.get(wname, 1.0)
            leg_sign = +1.0 if tf.sub == 0 else -1.0
            turn_area_by_role[key] = tf.face.Area()
            turn_polarity_by_role[key] = pol_w * leg_sign * tf.multiplicity
            turn_n_parallels_by_role[key] = n_parallels_by_winding.get(wname, 1)
    elif is_toroidal_xy:
        # Pair each turn's sub-faces as inner/outer PER TURN, not by a global
        # radial threshold. For multilayer windings a global threshold
        # misclassifies wires from the middle layer, breaking the closed-loop
        # topology. Each turn typically has 2 sub-faces: the one with smaller
        # radius becomes _inner, the larger becomes _outer, carrying +I/-I.
        from collections import defaultdict
        groups: dict[tuple[str, int], list] = defaultdict(list)
        for tf in faces:
            if tf.role != "turn":
                continue
            groups[(tf.winding or "w", tf.index)].append(tf)
        for (wname, idx), subfaces in groups.items():
            base = f"turn_{wname}_{idx}"
            # Compute radius (from origin) of each sub-face centroid.
            rs = []
            for tf in subfaces:
                bb = tf.face.BoundingBox()
                cx = 0.5 * (bb.xmin + bb.xmax)
                cy = 0.5 * (bb.ymin + bb.ymax)
                rs.append((math.hypot(cx, cy), tf))
            rs.sort(key=lambda x: x[0])
            pol_w = winding_polarity.get(wname, 1.0)
            # With 2 sub-faces: smaller r = inner (+pol_w), larger = outer (−pol_w).
            # With 1 sub-face (degenerate): single body carries +pol_w.
            # With >2: split at the median.
            if len(rs) == 1:
                key = base + "_inner"
                turn_area_by_role[key] = rs[0][1].face.Area()
                turn_polarity_by_role[key] = pol_w
                turn_n_parallels_by_role[key] = n_parallels_by_winding.get(wname, 1)
            else:
                half = len(rs) // 2
                for r_val, tf in rs[:half]:
                    key = base + "_inner"
                    turn_area_by_role[key] = turn_area_by_role.get(key, 0.0) + tf.face.Area()
                    turn_polarity_by_role[key] = pol_w
                    turn_n_parallels_by_role[key] = n_parallels_by_winding.get(wname, 1)
                for r_val, tf in rs[half:]:
                    key = base + "_outer"
                    turn_area_by_role[key] = turn_area_by_role.get(key, 0.0) + tf.face.Area()
                    turn_polarity_by_role[key] = -pol_w
                    turn_n_parallels_by_role[key] = n_parallels_by_winding.get(wname, 1)
    else:
        for tf in faces:
            if tf.role != "turn":
                continue
            base = f"turn_{tf.winding or 'w'}_{tf.index}"
            bb = tf.face.BoundingBox()
            cx = 0.5 * (bb.xmin + bb.xmax)
            is_plus = cx >= 0
            key = base + ("_plus" if is_plus else "_minus")
            pol = winding_polarity.get(tf.winding or "", 1.0)
            # For Cartesian 2D rect-post E-cores, each turn wraps the center
            # post and appears as two sub-faces: +I on one side, -I on the other.
            # Encode the sign in turn_polarity so the flux-linkage integrator
            # treats the two halves as one loop. In axisymmetric mode, clipping
            # to x≥0 guarantees is_plus is always True, so this is a no-op.
            turn_area_by_role[key] = turn_area_by_role.get(key, 0.0) + tf.face.Area()
            turn_polarity_by_role[key] = pol
            turn_n_parallels_by_role[key] = n_parallels_by_winding.get(tf.winding or "", 1)

    # Effective 3D depth of the section (the extent normal to the cut plane).
    # We section on z=0 so depth is the TOTAL z-span across all core pieces:
    # stacked cores (e.g. two toroids at z=±h/2) count as one combined column
    # of height 2h, not max(h)=h. Using max() here gave a factor-of-2 L error
    # on cases like `toroidal_inductor_round_wire_multilayer.json`.
    core_z_lo = math.inf
    core_z_hi = -math.inf
    for ts in tagged:
        if ts.role != "core":
            continue
        b = ts.workplane.val().BoundingBox()
        core_z_lo = min(core_z_lo, b.zmin)
        core_z_hi = max(core_z_hi, b.zmax)
    core_bbox_z_span = (core_z_hi - core_z_lo) if core_z_hi > core_z_lo else 0.0
    # RZ axisymmetric handles the 2πr integration in Elmer — no axial depth
    # scaling needed. Only the legacy XY annulus (infinite-cylinder approx)
    # multiplies by z-span.
    if use_rz_toroid:
        core_bbox_z_span = 1.0
    print(f"[depth] core z-span = {core_bbox_z_span*1000:.2f} mm")

    # For stacked E-core arrangements (axisymmetric mode), the z=0 section
    # only captures whichever single E-core happens to sit on the cut plane.
    # The other stacked cores carry flux in parallel but are geometrically
    # invisible to the 2D slice. We count distinct z-centers of half-set
    # cores to get a parallel-stack multiplier that scales L, M, P_core.
    # Toroidal cores don't need this — their XY-annulus slice captures the
    # whole structure.
    _core_geom = mas["magnetic"]["core"].get("geometricalDescription", [])
    _half_set_zs = sorted({
        round(float(g.get("coordinates", [0, 0, 0])[2]), 6)
        for g in _core_geom
        if g.get("type") == "half set"
    })
    core_stack_multiplier = float(max(len(_half_set_zs), 1))
    # Cartesian 2D with component_depth = total z-span already integrates over
    # all stacked cores (each stack is just more depth in x-y plane). Multiplying
    # again by stack count would double-count.
    if use_cartesian_rect:
        core_stack_multiplier = 1.0
    if core_stack_multiplier > 1:
        print(f"[stack] {len(_half_set_zs)} stacked E-core pairs at z="
              f"{[round(z*1e3,1) for z in _half_set_zs]} mm "
              f"→ L/P_core multiplier = {core_stack_multiplier}")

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
    work_dir = Path(args.work_dir) if args.work_dir else ROOT / "scratch" / "elmer"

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
            is_toroidal=is_toroidal_xy,
            coordinate_system=("Cartesian" if use_cartesian_rect else None),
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
            is_toroidal=is_toroidal_xy,
            coordinate_system=("Cartesian" if use_cartesian_rect else None),
        )
        # Compose total P_cu: FEA result (AC-only) + I_DC² × R_DC
        # For N parallel strands R_total = R_single / N.
        R_DC_total = 0.0
        if is_toroidal or use_cartesian_rect:
            # Planar r_avg = 0.5*(xmin+xmax) sums to zero across an annulus
            # because bodies are symmetric about x=0. Use the MAS per-turn
            # length directly — it's the real spiral length around the core.
            turns_desc = mas["magnetic"]["coil"].get("turnsDescription", [])
            for t in turns_desc:
                w = t.get("winding", "")
                length = float(t.get("length", 0.0))
                A_wire = 0.0
                for tf in faces:
                    if tf.role == "turn" and tf.winding == w:
                        A_wire = tf.face.Area()
                        break
                if length <= 0 or A_wire <= 0:
                    continue
                n_par = n_parallels_by_winding.get(w, 1)
                R_DC_total += (1.0 / wire_props.sigma) * length / A_wire / max(n_par, 1)
        else:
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
        # For the legacy XY toroid path the FEM eddy fallback overestimates
        # wildly because point-like XY-annulus wires pick up huge ΔA from the
        # core field. Use the analytical I_rms²·R_DC there. For RZ (and planar)
        # the FEM P_cu is trustworthy.
        if is_toroidal_xy:
            import numpy as _np
            wf_data = op["excitationsPerWinding"][0]["current"].get("waveform", {}).get("data")
            if wf_data:
                I_rms_ac = float(_np.sqrt(_np.mean(_np.asarray(wf_data) ** 2)) - I_DC)
                I_rms_sq = max(I_rms_ac * I_rms_ac, 0.0)
            else:
                I_rms_sq = 0.5 * I_peak * I_peak
            P_cu_ac = I_rms_sq * R_DC_total
        else:
            P_cu_ac = results.P_cu
        P_cu_total = P_cu_ac + P_cu_dc_bias
        print(f"[pcu] R_DC_total = {R_DC_total*1e3:.3f} mΩ, I_DC = {I_DC:.3f} A")
        print(f"[pcu] P_cu(AC, FEA) = {P_cu_ac*1e6:.1f} µW, "
              f"P_cu(DC bias) = {P_cu_dc_bias*1e6:.1f} µW")

    print(f"[elmer] case_dir = {results.case_dir}")
    print(f"[elmer] vtu      = {results.vtu_path}")
    print("")
    # Stack multiplier — scale results by the count of parallel E-core stacks
    # along z when the 2D slice captured only one of them. Applies to L, M,
    # P_core and DOES NOT apply to P_cu (winding loss is already computed
    # from total wire lengths across the whole stack via the MAS turnsDescription).
    _stk = core_stack_multiplier
    L_m_out = results.L_m * _stk
    L_leak_out = results.L_leak * _stk if results.L_leak is not None else None
    P_core_iGSE_out = results.P_core_iGSE * _stk
    P_core_eddy_out = results.P_core_eddy * _stk
    print("========== FEM results ==========")
    print(f"  L_m (flux-linkage)  = {L_m_out*1e9:.3f} nH")
    if L_leak_out is None:
        print(f"  L_leak               = (undefined for single-winding)")
    else:
        print(f"  L_leak               = {L_leak_out*1e9:.3f} nH")
    print(f"  P_cu (winding)       = {P_cu_total*1e6:.3f} µW")
    print(f"  P_core (iGSE)        = {P_core_iGSE_out*1e6:.3f} µW")
    print(f"  P_core (eddy)        = {P_core_eddy_out*1e6:.3f} µW")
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
