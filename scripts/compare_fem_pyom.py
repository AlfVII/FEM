"""Run PyOM and FEM on the same MAS JSON and print a side-by-side comparison.

Usage
-----
    # basic single-freq compare (default: 100 kHz, I_peak from the MAS file)
    python scripts/compare_fem_pyom.py path/to/mas.json

    # sweep a frequency list, override I_peak
    python scripts/compare_fem_pyom.py mas.json --freqs 1,10000,100000,1000000 --i-peak 100

    # compare PyOM model combinations against FEM on the same geometry
    python scripts/compare_fem_pyom.py mas.json --sweep-pyom-models --top 10

The script auto-picks Cartesian vs axisymmetric like benchmark_planar_fem.py
(round center column → axi, otherwise Cartesian).
"""
from __future__ import annotations

import argparse
import copy
import json
import math
import sys
import tempfile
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


def _reshape_at_freq(mas: dict, freq: float, i_peak: float | None) -> dict:
    """Return a deepcopy of mas with its first operating point rewritten for
    a sinusoidal excitation at (freq, i_peak)."""
    d = copy.deepcopy(mas)
    op = d["inputs"]["operatingPoints"][0]
    exc = op["excitationsPerWinding"][0]
    exc["frequency"] = float(freq)
    if i_peak is None:
        i_peak = float(exc["current"]["processed"]["peak"])
    n = 128
    exc["current"]["waveform"] = {
        "data": [i_peak * math.sin(2 * math.pi * i / n) for i in range(n)],
        "time": [i / (freq * n) for i in range(n)],
        "ancillaryLabel": "Sinusoidal",
    }
    exc["current"]["processed"]["peak"] = i_peak
    exc["current"]["processed"]["effectiveFrequency"] = freq
    exc["current"]["processed"]["acEffectiveFrequency"] = freq
    exc["current"]["harmonics"] = {"amplitudes": [0, i_peak], "frequencies": [0, freq]}
    return d


def _pyom_loss(mas: dict, temp: float) -> float:
    op = mas["inputs"]["operatingPoints"][0]
    r = PyOM.calculate_winding_losses(mas["magnetic"], op, temp)
    return float(r.get("windingLosses"))


def _detect_axi(mas: dict) -> bool:
    cols = (mas["magnetic"]["core"].get("processedDescription") or {}).get("columns") or []
    center = next((c for c in cols if c.get("type") == "central"), None)
    return (center or {}).get("shape", "").lower() == "round"


def _fem_loss(mas: dict, temp: float, freq: float, base_name: str) -> tuple[float, float]:
    """Run FEM on mas @ freq. Returns (P_cu_W, L_m_uH)."""
    with tempfile.NamedTemporaryFile(mode="w", suffix=".json", delete=False) as tf:
        json.dump(mas, tf)
        tmp = Path(tf.name)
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
            z_lo = min(z_lo, bb.zmin)
            z_hi = max(z_hi, bb.zmax)
        component_depth = (z_hi - z_lo) if z_hi > z_lo else 0.0
        if component_depth <= 0:
            turns = loaded["magnetic"]["coil"].get("turnsDescription", [])
            L_mean = sum(t.get("length", 0) for t in turns) / max(len(turns), 1)
            component_depth = 0.5 * L_mean

    faces = section_solids_xy(tagged, axisymmetric=axi)

    winding_names = [w["name"] for w in loaded["magnetic"]["coil"]["functionalDescription"]]
    n_par = {w["name"]: int(w.get("numberParallels", 1)) for w in loaded["magnetic"]["coil"]["functionalDescription"]}
    polarity = {name: (+1.0 if i == 0 else -1.0) for i, name in enumerate(winding_names)}

    turn_area = {}
    turn_pol = {}
    turn_npar = {}
    for tf in faces:
        if tf.role != "turn":
            continue
        if axi:
            key = f"turn_{tf.winding or 'w'}_{tf.index}_plus"
        else:
            bb = tf.face.BoundingBox()
            cx = 0.5 * (bb.xmin + bb.xmax)
            key = f"turn_{tf.winding or 'w'}_{tf.index}_{'plus' if cx >= 0 else 'minus'}"
        turn_area[key] = turn_area.get(key, 0) + tf.face.Area()
        turn_pol[key] = polarity.get(tf.winding or "", 1.0)
        turn_npar[key] = n_par.get(tf.winding or "", 1)

    gap_refs = []
    for g in loaded["magnetic"]["core"]["functionalDescription"].get("gapping", []):
        c = g.get("coordinates")
        L = g.get("length")
        if c is not None and L is not None:
            gap_refs.append((abs(float(c[0])), float(c[1]), float(L)))

    mesh_diag = build_mesh(
        tagged_faces=faces, frequency=freq, wire_sigma=wire_props.sigma,
        output_dir=ROOT / "scratch", base_name=base_name,
        gap_refinements=gap_refs, axisymmetric=axi,
    )
    work_dir = ROOT / "scratch" / "elmer" / base_name
    elmer = build_and_run(
        mesh_diag=mesh_diag, core_props=core_props, wire_props=wire_props,
        frequency=freq, I_peak=float(loaded["inputs"]["operatingPoints"][0]["excitationsPerWinding"][0]["current"]["processed"]["peak"]),
        turn_area_by_role=turn_area, turn_polarity_by_role=turn_pol,
        turn_n_parallels_by_role=turn_npar, component_depth=component_depth,
        work_dir=work_dir, temperature=temp,
        coordinate_system="Axi Symmetric" if axi else "Cartesian", is_toroidal=False,
    )
    return float(elmer.P_cu), float(elmer.L_m * 1e6)


# ------------------------------ PyOM sweeps ------------------------------

SKIN_MODELS = ["Dowell", "Albach", "Payne", "Kutkut", "Wang", "Ferreira", "Wojda",
               "Lotfi", "Perry", "XiNan", "Kazimierczuk", "Dimitrakakis",
               "Muehlethaler", "Holguin"]
PROX_MODELS = ["Rossmanith", "Wang", "Ferreira", "Albach", "Lammeraner", "Dowell",
               "XiNan", "Wojda", "Sullivan", "Bartoli", "Vandelac"]
FIELD_MODELS = ["BinnsLawrenson", "Lammeraner", "Wang", "Albach"]
FRING_MODELS = ["Albach", "Roshen", "Sullivan"]


def pyom_sweep(mas_by_freq: dict[float, dict], temp: float) -> dict:
    """Run every (skin × prox × field × fringing) combination against the
    pre-reshaped {freq: mas} dict. Returns {(skin, prox, field, fring): {freq: P}}.
    """
    PyOM.reset_settings()
    s = PyOM.get_settings()
    s["coilEnableUserWindingLossesModels"] = True
    PyOM.set_settings(s)
    out = {}
    for skin in SKIN_MODELS:
        for prox in PROX_MODELS:
            for fld in FIELD_MODELS:
                for fr in FRING_MODELS:
                    s = PyOM.get_settings()
                    s["windingSkinEffectLossesModel"] = skin
                    s["windingProximityEffectLossesModel"] = prox
                    s["magneticFieldStrengthModel"] = fld
                    s["magneticFieldStrengthFringingEffectModel"] = fr
                    try:
                        PyOM.set_settings(s)
                    except Exception:
                        continue
                    row = {}
                    ok = True
                    for f, m in mas_by_freq.items():
                        try:
                            v = _pyom_loss(m, temp)
                        except Exception:
                            ok = False
                            break
                        if v is None or v <= 0:
                            ok = False
                            break
                        row[f] = v
                    if ok:
                        out[(skin, prox, fld, fr)] = row
    return out


# ------------------------------ CLI ------------------------------

def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mas_json", type=Path, help="Path to MAS JSON file")
    ap.add_argument("--freqs", default="1,10000,100000,1000000",
                    help="Comma-separated frequency list in Hz (default: 1,10000,100000,1000000)")
    ap.add_argument("--i-peak", type=float, default=None,
                    help="Override excitation peak current [A] (default: from MAS)")
    ap.add_argument("--temp", type=float, default=22.0, help="Temperature [°C] (default: 22)")
    ap.add_argument("--sweep-pyom-models", action="store_true",
                    help="Sweep all PyOM skin×prox×field×fringing combos and rank by match to FEM")
    ap.add_argument("--top", type=int, default=15, help="With --sweep-pyom-models: show top N combos")
    ap.add_argument("--no-fem", action="store_true", help="Skip FEM (PyOM-only)")
    args = ap.parse_args()

    freqs = [float(x) for x in args.freqs.split(",") if x.strip()]
    with open(args.mas_json) as f:
        mas_raw = json.load(f)

    # Inject core processed/geometrical description if missing (some MAS files
    # need it reprocessed — easier to do it up-front than per-freq)
    core_fd = mas_raw["magnetic"]["core"].get("functionalDescription")
    if core_fd and not mas_raw["magnetic"]["core"].get("processedDescription"):
        mas_raw["magnetic"]["core"] = PyOM.calculate_core_data(mas_raw["magnetic"]["core"], True)

    # Reshape once per freq
    mas_by_freq = {f: _reshape_at_freq(mas_raw, f, args.i_peak) for f in freqs}

    print(f"\n=== {args.mas_json.name} ===")
    shape = mas_raw["magnetic"]["core"]["functionalDescription"]["shape"]
    shape_name = shape.get("name") if isinstance(shape, dict) else str(shape)
    print(f"  core shape: {shape_name}")
    print(f"  turns: {len(mas_raw['magnetic']['coil'].get('turnsDescription', []))}")
    print(f"  I_peak: {mas_by_freq[freqs[0]]['inputs']['operatingPoints'][0]['excitationsPerWinding'][0]['current']['processed']['peak']:.2f} A")
    print(f"  temp: {args.temp}°C   freqs: {freqs}")
    print()

    # Default PyOM (factory settings)
    PyOM.reset_settings()
    pyom_default = {f: _pyom_loss(m, args.temp) for f, m in mas_by_freq.items()}

    # FEM
    fem = {}
    fem_Lm = {}
    if not args.no_fem:
        stem = args.mas_json.stem
        for f, m in mas_by_freq.items():
            try:
                Pcu, Lm = _fem_loss(m, args.temp, f, f"cmp_{stem}_{int(f)}")
                fem[f] = Pcu
                fem_Lm[f] = Lm
            except Exception as e:
                print(f"  FEM @ {f:.0f} Hz FAILED: {type(e).__name__}: {str(e)[:200]}")
                fem[f] = None
                fem_Lm[f] = None

    # Side-by-side
    print(f"{'f [Hz]':>10}  {'PyOM default':>14}  {'FEM P_cu':>10}  {'FEM/PyOM':>10}  {'FEM L_m [µH]':>14}")
    for f in freqs:
        ferr = "—" if fem.get(f) is None else f"{fem[f]:.3f}"
        ratio = "—" if fem.get(f) is None else f"{fem[f] / pyom_default[f]:.2f}"
        lm = "—" if fem_Lm.get(f) is None else f"{fem_Lm[f]:.3f}"
        print(f"{f:>10.0f}  {pyom_default[f]:>14.3f}  {ferr:>10}  {ratio:>10}  {lm:>14}")

    # Optional model sweep
    if args.sweep_pyom_models and not args.no_fem and all(fem.get(f) is not None for f in freqs):
        print(f"\n=== Sweeping {len(SKIN_MODELS)}×{len(PROX_MODELS)}×{len(FIELD_MODELS)}×{len(FRING_MODELS)} PyOM model combos ===")
        all_results = pyom_sweep(mas_by_freq, args.temp)
        print(f"{len(all_results)} valid combinations")

        def score(row):
            return sum(abs(math.log(row[f] / fem[f])) for f in freqs)
        ranked = sorted(all_results.keys(), key=lambda k: score(all_results[k]))
        print(f"\nTop {args.top} combinations (log-ratio vs FEM):")
        header = f"{'rank':>4}  {'skin':<14}{'prox':<13}{'field':<16}{'fring':<10} {'score':>6}  " + "  ".join(f"{int(f):>8}" for f in freqs)
        print(header)
        print("-" * len(header))
        for i, k in enumerate(ranked[: args.top]):
            row = all_results[k]
            vals = "  ".join(f"{row[f]:>8.1f}" for f in freqs)
            print(f"{i+1:>4}  {k[0]:<14}{k[1]:<13}{k[2]:<16}{k[3]:<10} {score(row):>6.2f}  {vals}")
        print("-" * len(header))
        fem_vals = "  ".join(f"{fem[f]:>8.1f}" for f in freqs)
        print(f"{'FEM':>4}  {'—':<14}{'—':<13}{'—':<16}{'—':<10} {'—':>6}  {fem_vals}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
