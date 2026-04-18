"""Compare FEM (Elmer) vs PyOM across the 5 headline magnetics parameters:

    1. L_m       magnetizing inductance  [H]
    2. L_leak    leakage inductance      [H]
    3. P_cu      winding (copper) losses [W]
    4. P_core    core losses             [W]
    5. C_stray   stray capacitance       [F]  (trace of Maxwell matrix)

Usage:
    python scripts/compare_5_params.py [mas_file ...]

If no args: runs on the first 5 files (alphabetical) in
MKF/tests/testData that look like valid MAS. Output is a single
markdown table per file + a summary row.
"""
from __future__ import annotations

import copy
import json
import math
import os
import sys
import tempfile
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, "/home/alf/OpenMagnetics/MVB/src")

from PyOpenMagnetics import PyOpenMagnetics as PyOM  # noqa: E402
from fem_mas.mas_loader import load_mas, load_core_material, load_wire_material  # noqa: E402
from fem_mas.geometry import build_tagged_solids  # noqa: E402
from fem_mas.section2d import section_solids_xy  # noqa: E402
from fem_mas.meshing import build_mesh  # noqa: E402
from fem_mas.materials import resolve_core, resolve_wire  # noqa: E402
from fem_mas.run_elmer import build_and_run  # noqa: E402

DATA_DIR = Path("/home/alf/OpenMagnetics/MKF/tests/testData")


def _first_n_valid(n: int) -> list[Path]:
    out = []
    for p in sorted(DATA_DIR.iterdir()):
        if p.suffix.lower() != ".json":
            continue
        try:
            j = json.load(open(p))
        except Exception:
            continue
        if not isinstance(j, dict):
            continue
        mag = j.get("magnetic"); inp = j.get("inputs")
        if not mag or not inp:
            continue
        ops = inp.get("operatingPoints") or []
        if not ops or not ops[0].get("excitationsPerWinding"):
            continue
        if not ops[0]["excitationsPerWinding"][0].get("current"):
            continue
        coil_fd = (mag.get("coil") or {}).get("functionalDescription") or []
        core_fd = (mag.get("core") or {}).get("functionalDescription")
        if not core_fd or not coil_fd:
            continue
        out.append(p)
        if len(out) >= n:
            break
    return out


def _detect_axi(mas: dict) -> bool:
    cols = (mas["magnetic"]["core"].get("processedDescription") or {}).get("columns") or []
    center = next((c for c in cols if c.get("type") == "central"), None)
    return (center or {}).get("shape", "").lower() == "round"


def _autocomplete_mas(raw: dict) -> dict:
    """Fill in every piece MAS needs before FEM / PyOM can run:
       - resolve shape (str → dict), material (str → dict)
       - calculate_core_data populates processedDescription + geometricalDescription
       - build minimal bobbin from the core's central column geometry
         (PyOM's create_basic_bobbin has a "Unknown bobbin family" bug
         that blocks every ETD/PQ/EP/EFD example in MAS/examples/)
       - process_inputs populates peak, rms, waveform, harmonics on every op
    """
    mag = raw.setdefault("magnetic", {})
    core = mag.get("core", {})
    fd = core.setdefault("functionalDescription", {})
    if isinstance(fd.get("shape"), str):
        try: fd["shape"] = PyOM.find_core_shape_by_name(fd["shape"])
        except Exception: pass
    if isinstance(fd.get("material"), str):
        try: fd["material"] = PyOM.find_core_material_by_name(fd["material"])
        except Exception: pass
    try:
        mag["core"] = PyOM.calculate_core_data(core, True)
    except Exception:
        pass

    # Sanitize core windingWindows: strip cross-schema null fields so oneOf
    # validation passes in PyOM 1.3.7+. calculate_core_data returns winding
    # windows with fields from BOTH radial and rectangular schemas set to null.
    _core_pd = (mag.get("core") or {}).get("processedDescription") or {}
    for _ww in (_core_pd.get("windingWindows") or []):
        if _ww.get("angle") is not None:  # radialWindingWindow
            for _k in ("height", "width", "sectionsAlignment"):
                _ww.pop(_k, None)
        else:  # rectangularWindingWindow
            for _k in ("angle", "radialHeight"):
                _ww.pop(_k, None)

    # Minimal bobbin from central column (enough for PyOM L_m / losses paths).
    # Include functionalDescription.family/shape/dimensions so MKF's C++
    # factory (Bobbin.cpp:191 BobbinDataProcessor::factory) can dispatch
    # to the right BobbinXXDataProcessor. Without this, PyOM trips on
    # "Unknown bobbin family" even though our processedDescription is valid.
    pd = mag.get("core", {}).get("processedDescription") or {}
    cols = pd.get("columns") or []
    center = next((c for c in cols if c.get("type") == "central"), cols[0] if cols else None)
    ww_list = pd.get("windingWindows") or []
    coil = mag.setdefault("coil", {})
    if center and ww_list and not isinstance(coil.get("bobbin"), dict):
        shape_obj = mag["core"]["functionalDescription"].get("shape") or {}
        if not isinstance(shape_obj, dict):
            shape_obj = {}
        # Strip cross-schema null fields so windingWindows passes oneOf validation
        # in PyOM 1.3.7+. JSON Schema `required` checks presence not non-null value,
        # so a dict with both angle=null and height=null would match BOTH radial and
        # rectangular schemas, causing oneOf to fail.
        ww = dict(ww_list[0])
        if ww.get("angle") is not None:  # radialWindingWindow
            for k in ("height", "width", "sectionsAlignment"):
                ww.pop(k, None)
        else:  # rectangularWindingWindow
            for k in ("angle", "radialHeight"):
                ww.pop(k, None)
        coil["bobbin"] = {
            "functionalDescription": {
                "family": shape_obj.get("family", "e"),
                "shape": shape_obj.get("name", ""),
                "dimensions": shape_obj.get("dimensions", {}),
                "type": "standard",
            },
            "processedDescription": {
                "columnShape": center.get("shape"),
                "columnWidth": center.get("width"),
                "columnDepth": center.get("depth"),
                "columnThickness": 0,
                "coordinates": [0, 0, 0],
                "wallThickness": 0,
                "windingWindows": [ww],
            }
        }

    # Resolve wire strings → dicts
    for w in coil.get("functionalDescription", []) or []:
        if isinstance(w.get("wire"), str):
            try: w["wire"] = PyOM.find_wire_by_name(w["wire"])
            except Exception: pass

    # Wind the coil so PyOM's L_leak, P_cu, C_stray paths have
    # layersDescription / turnsDescription available. Skip when the coil
    # is already wound (mas files from MKF/testData have it pre-populated).
    # Guard: only accept the wound result if turnsDescription is populated,
    # else PyOM's mas_autocomplete will trip on a half-constructed coil.
    if not coil.get("turnsDescription"):
        try:
            n_win = max(len(coil.get("functionalDescription") or []), 1)
            wound = PyOM.wind(
                coil, 1,
                [1.0 / n_win] * n_win,
                list(range(n_win)),
                [[0.0, 0.0]] * n_win,
            )
            if (isinstance(wound, dict)
                    and wound.get("turnsDescription")
                    and wound.get("functionalDescription")):
                mag["coil"] = wound
                coil = wound
        except Exception:
            pass

    # PyOM 1.3.7 rejects certain bobbin family strings (eq, planar er,
    # planar e, t, c, lp) in calculate_* calls. Remap AFTER winding so
    # PyOM.wind() still runs with the correct family (it accepts all families).
    _BOBBIN_FAMILY_MAP = {
        "eq": "e", "planar er": "er", "planar e": "e",
        "t": "e", "c": "e", "lp": "e",
    }
    _coil_bobbin = (mag.get("coil") or {}).get("bobbin")
    if isinstance(_coil_bobbin, dict):
        _fd = _coil_bobbin.get("functionalDescription") or {}
        _fam = (_fd.get("family") or "").lower()
        if _fam in _BOBBIN_FAMILY_MAP:
            _fd["family"] = _BOBBIN_FAMILY_MAP[_fam]

    # process_inputs fills rms / waveform / harmonics on every op (and
    # sometimes peak, though not for triangular shapes — we patch that below)
    try:
        raw["inputs"] = PyOM.process_inputs(raw["inputs"])
    except Exception:
        pass

    # Peak fallback: fill from |waveform.data| when process_inputs left it
    # as None (it skips this for triangular / PWM waveforms).
    for op in raw["inputs"].get("operatingPoints", []) or []:
        for exc in op.get("excitationsPerWinding", []) or []:
            cur = exc.get("current") or {}
            proc = cur.setdefault("processed", {})
            if proc.get("peak") is None:
                data = (cur.get("waveform") or {}).get("data") or []
                if data:
                    proc["peak"] = max(abs(v) for v in data)

    return raw


def _pyom_5(raw: dict, temp: float) -> dict:
    """Return all 5 PyOM parameters (best-effort; individual failures set None)."""
    out = dict(L_m=None, L_leak=None, P_cu=None, P_core=None, C_stray=None)
    mag = raw["magnetic"]
    op = raw["inputs"]["operatingPoints"][0]

    # Toroids: swap the synthetic dict bobbin for "Dummy" before calling
    # inductance/losses. Our dict bobbin uses family="e" (remapped from "t",
    # because PyOM 1.3.7 rejects family="t" with a schema error), but the
    # BobbinE processor then hits `bad optional access` on the toroid's radial
    # winding window (which has angle/radialHeight, not width/height).
    # The reluctance path doesn't need the bobbin, so "Dummy" is safe.
    core_type = (mag.get("core", {}).get("functionalDescription") or {}).get("type")
    if core_type == "toroidal" and isinstance(mag.get("coil", {}).get("bobbin"), dict):
        mag = copy.deepcopy(mag)
        mag["coil"]["bobbin"] = "Dummy"

    # L_m
    try:
        r = PyOM.calculate_inductance_from_number_turns_and_gapping(
            mag["core"], mag["coil"], op, {}
        )
        out["L_m"] = float(r.get("magnetizingInductance", {}).get("nominal", r) if isinstance(r, dict) else r)
    except Exception as e:
        out["L_m_err"] = f"{type(e).__name__}: {str(e)[:80]}"

    # L_leak (transformers only — needs 2+ windings). Signature:
    #   calculate_leakage_inductance(magnetic_json, frequency, source_index)
    # Returns leakage from source to every winding (self-leakage = 0).
    # We report the leakage to winding index 1 (primary → secondary).
    if len(mag["coil"]["functionalDescription"]) >= 2:
        try:
            freq = float(op["excitationsPerWinding"][0].get("frequency") or 100000.0)
            r = PyOM.calculate_leakage_inductance(mag, freq, 0)
            if isinstance(r, dict):
                vals = r.get("leakageInductancePerWinding") or []
                # Skip self (index 0) — take the first non-zero, which is usually idx 1
                for v in vals[1:]:
                    vnom = v.get("nominal") if isinstance(v, dict) else v
                    if vnom is not None:
                        out["L_leak"] = float(vnom)
                        break
        except Exception as e:
            out["L_leak_err"] = f"{type(e).__name__}: {str(e)[:120]}"

    # P_cu
    try:
        r = PyOM.calculate_winding_losses(mag, op, temp)
        out["P_cu"] = float(r.get("windingLosses"))
    except Exception as e:
        out["P_cu_err"] = f"{type(e).__name__}: {str(e)[:120]}"

    # P_core — signature: (core_data, coil_data, inputs_data, models_data)
    try:
        inputs = raw["inputs"]
        models = {"coreLosses": "STEINMETZ"}
        r = PyOM.calculate_core_losses(mag["core"], mag["coil"], inputs, models)
        if isinstance(r, dict):
            out["P_core"] = float(r.get("coreLosses") or r.get("magneticLosses") or 0) or None
    except Exception as e:
        out["P_core_err"] = f"{type(e).__name__}: {str(e)[:120]}"

    # C_stray — calculate_stray_capacitance already computes the Maxwell
    # capacitance matrix internally; we just use its 'capacitanceAmongWindings'
    # field. C_stray = trace (diagonal) = self-capacitance sum per winding.
    try:
        models = {"capacitance": "ALBACH"}
        r = PyOM.calculate_stray_capacitance(mag["coil"], op, models)
        if isinstance(r, dict):
            cw = r.get("capacitanceAmongWindings") or {}
            winding_names = list(cw.keys())
            if winding_names:
                out["C_stray"] = float(sum(cw[w].get(w, 0.0) for w in winding_names))
    except Exception as e:
        out["C_stray_err"] = f"{type(e).__name__}: {str(e)[:120]}"

    return out


def _fem_5(raw: dict, temp: float, freq: float, base_name: str) -> dict:
    """Run FEM axi/Cartesian and extract all 5 parameters."""
    out = dict(L_m=None, L_leak=None, P_cu=None, P_core=None, C_stray=None)
    # PyOM 1.3.7 fails schema validation on dict bobbins built by _autocomplete_mas
    # but accepts string sentinels ("Basic", "Dummy"). Swap to the original string
    # just for the temp file so mas_autocomplete in load_mas passes — FEM geometry
    # uses include_bobbin=False so the bobbin value never affects the FEM result.
    fem_raw = copy.deepcopy(raw)
    _ob = fem_raw.get("magnetic", {}).get("coil", {}).get("bobbin")
    if isinstance(_ob, dict):
        fem_raw["magnetic"]["coil"]["bobbin"] = "Dummy"
    with tempfile.NamedTemporaryFile(mode="w", suffix=".json", delete=False) as tf:
        json.dump(fem_raw, tf); tmp = Path(tf.name)

    # raw is assumed already autocompleted by _autocomplete_mas
    loaded = load_mas(tmp)
    mat = loaded["magnetic"]["core"]["functionalDescription"]["material"]
    core_mat = mat if isinstance(mat, dict) else load_core_material(mat)
    core_props = resolve_core(core_mat, temp, freq)

    wf = loaded["magnetic"]["coil"]["functionalDescription"][0]["wire"]
    wname = wf.get("material") if isinstance(wf.get("material"), str) else (wf.get("strand") or {}).get("material")
    wire_mat = load_wire_material(wname) if isinstance(wname, str) else wname
    wire_props = resolve_wire(wire_mat, temp)

    tagged = build_tagged_solids(loaded, include_bobbin=False)
    axi = _detect_axi(loaded)
    if axi:
        component_depth = 1.0
    else:
        z_lo, z_hi = float("inf"), float("-inf")
        for ts in tagged:
            if ts.role != "turn":
                continue
            bb = ts.workplane.val().BoundingBox()
            z_lo = min(z_lo, bb.zmin); z_hi = max(z_hi, bb.zmax)
        component_depth = (z_hi - z_lo) if z_hi > z_lo else 0.0
        if component_depth <= 0:
            turns = loaded["magnetic"]["coil"].get("turnsDescription", [])
            Lm = sum(t.get("length", 0) for t in turns) / max(len(turns), 1)
            component_depth = 0.5 * Lm

    faces = section_solids_xy(tagged, axisymmetric=axi)
    winding_names = [w["name"] for w in loaded["magnetic"]["coil"]["functionalDescription"]]
    n_par = {w["name"]: int(w.get("numberParallels", 1)) for w in loaded["magnetic"]["coil"]["functionalDescription"]}
    polarity = {name: (+1.0 if i == 0 else -1.0) for i, name in enumerate(winding_names)}
    turn_area = {}; turn_pol = {}; turn_npar = {}
    for tf in faces:
        if tf.role != "turn":
            continue
        if axi:
            key = f"turn_{tf.winding or 'w'}_{tf.index}_plus"
        else:
            bb = tf.face.BoundingBox(); cx = 0.5 * (bb.xmin + bb.xmax)
            key = f"turn_{tf.winding or 'w'}_{tf.index}_{'plus' if cx >= 0 else 'minus'}"
        turn_area[key] = turn_area.get(key, 0) + tf.face.Area()
        turn_pol[key] = polarity.get(tf.winding or "", 1.0)
        turn_npar[key] = n_par.get(tf.winding or "", 1)

    gap_refs = []
    for g in loaded["magnetic"]["core"]["functionalDescription"].get("gapping", []):
        c = g.get("coordinates"); L = g.get("length")
        if c is not None and L is not None:
            gap_refs.append((abs(float(c[0])), float(c[1]), float(L)))

    mesh_diag = build_mesh(
        tagged_faces=faces, frequency=freq, wire_sigma=wire_props.sigma,
        output_dir=ROOT / "scratch", base_name=base_name,
        gap_refinements=gap_refs, axisymmetric=axi,
    )
    work_dir = ROOT / "scratch" / "elmer" / base_name
    I_peak = float(loaded["inputs"]["operatingPoints"][0]["excitationsPerWinding"][0]["current"]["processed"]["peak"])
    elmer = build_and_run(
        mesh_diag=mesh_diag, core_props=core_props, wire_props=wire_props,
        frequency=freq, I_peak=I_peak,
        turn_area_by_role=turn_area, turn_polarity_by_role=turn_pol,
        turn_n_parallels_by_role=turn_npar, component_depth=component_depth,
        work_dir=work_dir, temperature=temp,
        coordinate_system="Axi Symmetric" if axi else "Cartesian", is_toroidal=False,
    )
    out["L_m"]     = float(elmer.L_m)      if elmer.L_m     is not None else None
    out["L_leak"]  = float(elmer.L_leak)   if elmer.L_leak  is not None else None
    out["P_cu"]    = float(elmer.P_cu)     if elmer.P_cu    is not None else None
    P_core = None
    if elmer.P_core_iGSE is not None:      P_core = float(elmer.P_core_iGSE)
    elif elmer.P_core_eddy is not None:    P_core = float(elmer.P_core_eddy)
    out["P_core"]  = P_core
    out["C_stray"] = float(elmer.C_stray)  if elmer.C_stray is not None else None
    return out


def _fmt(x, unit: str = "") -> str:
    if x is None: return "—"
    ax = abs(x)
    if ax == 0: return "0"
    if ax < 1e-9:  return f"{x*1e12:.3g} p{unit}"
    if ax < 1e-6:  return f"{x*1e9:.3g} n{unit}"
    if ax < 1e-3:  return f"{x*1e6:.3g} µ{unit}"
    if ax < 1:     return f"{x*1e3:.3g} m{unit}"
    if ax < 1e3:   return f"{x:.4g} {unit}".strip()
    if ax < 1e6:   return f"{x/1e3:.3g} k{unit}"
    return f"{x:.3g} {unit}".strip()


def _ratio(fem, pyom) -> str:
    if fem is None or pyom is None or pyom == 0: return "—"
    return f"{fem/pyom:.3f}×"


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="*", help="MAS JSON paths (default: first 5 valid in testData)")
    ap.add_argument("--n", type=int, default=5)
    args = ap.parse_args()

    files = [Path(f) for f in args.files] if args.files else _first_n_valid(args.n)
    print(f"Comparing {len(files)} files:\n")
    for p in files:
        print(f"  {p.name}")
    print()

    all_rows = []
    for i, path in enumerate(files, start=1):
        raw = json.load(open(path))
        raw = _autocomplete_mas(raw)   # expand stub MAS → full processed MAS

        op0 = raw["inputs"]["operatingPoints"][0]
        temp = float((op0.get("conditions") or {}).get("ambientTemperature") or 22.0)
        exc = op0["excitationsPerWinding"][0]
        freq = float(exc.get("frequency") or 100000.0)

        print(f"\n## [{i}/{len(files)}] {path.name}")
        print(f"   core: {(raw['magnetic']['core']['functionalDescription'].get('shape') or {}).get('name', '?')}, "
              f"windings: {len(raw['magnetic']['coil']['functionalDescription'])}, "
              f"freq: {freq:.0f} Hz, temp: {temp}°C")

        # PyOM
        py = None
        try:
            py = _pyom_5(raw, temp)
        except Exception as e:
            print(f"   PyOM: FAILED: {type(e).__name__}: {str(e)[:200]}")

        # FEM
        fem = None
        try:
            base = f"cmp5_{path.stem}"
            fem = _fem_5(raw, temp, freq, base)
        except Exception as e:
            print(f"   FEM: FAILED: {type(e).__name__}: {str(e)[:200]}")
            traceback.print_exc(limit=2)

        # Format row
        def g(d, k): return d.get(k) if d else None
        row = (path.name, py, fem)
        all_rows.append(row)
        header = ["param", "PyOM", "FEM", "FEM / PyOM"]
        def cell(name, unit):
            return [name, _fmt(g(py, name), unit), _fmt(g(fem, name), unit), _ratio(g(fem, name), g(py, name))]
        table = [cell("L_m", "H"), cell("L_leak", "H"), cell("P_cu", "W"),
                 cell("P_core", "W"), cell("C_stray", "F")]
        widths = [max(len(r[c]) for r in [header]+table) for c in range(4)]
        def row_fmt(r): return "  ".join(str(c).ljust(widths[i]) for i, c in enumerate(r))
        print("   " + row_fmt(header))
        print("   " + row_fmt(["-" * w for w in widths]))
        for r in table:
            print("   " + row_fmt(r))
        if py:
            errs = {k.replace("_err", ""): v for k, v in py.items() if k.endswith("_err")}
            if errs:
                for k, v in errs.items(): print(f"   PyOM {k} err: {v}")

    # Markdown file for archiving
    out_md = ROOT / "scratch" / "compare_5_params.md"
    out_md.parent.mkdir(parents=True, exist_ok=True)
    with open(out_md, "w") as f:
        f.write("# FEM vs PyOM — 5 parameters × first 5 MAS examples\n\n")
        for fname, py, fem in all_rows:
            f.write(f"## {fname}\n\n")
            f.write("| param | PyOM | FEM | FEM/PyOM |\n|---|---|---|---|\n")
            for k, unit in [("L_m", "H"), ("L_leak", "H"), ("P_cu", "W"), ("P_core", "W"), ("C_stray", "F")]:
                pv = py.get(k) if py else None
                fv = fem.get(k) if fem else None
                f.write(f"| {k} | {_fmt(pv, unit)} | {_fmt(fv, unit)} | {_ratio(fv, pv)} |\n")
            f.write("\n")
    print(f"\n\nSaved: {out_md}")


if __name__ == "__main__":
    main()
