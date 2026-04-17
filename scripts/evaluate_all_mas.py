"""Auto-discover every valid MAS JSON in MKF/tests/testData (those with a
complete magnetic + inputs + operating points + current excitation),
and run a PyOM model sweep (skin × prox × H-field × fringing) on each.

FEM evaluation is attempted opportunistically per case — many of the
testData files are built for other purposes (capacitance tests, coil
adviser fixtures, etc.) and won't have a geometry MVB can build, so
the script catches per-case exceptions and moves on.

Outputs:
    scratch/all_mas_pyom_sweep.tsv   — PyOM sweep
    scratch/all_mas_fem.tsv          — FEM (where the pipeline works)
    scratch/all_mas_skipped.txt      — why files were excluded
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

DATA_DIR = Path("/home/alf/OpenMagnetics/MKF/tests/testData")
OUT_PYOM = ROOT / "scratch" / "all_mas_pyom_sweep.tsv"
OUT_FEM = ROOT / "scratch" / "all_mas_fem.tsv"
OUT_SKIP = ROOT / "scratch" / "all_mas_skipped.txt"

# Model set — same as planar sweep
SKIN_MODELS = ["Dowell", "Albach", "Payne", "Kutkut", "Wang", "Ferreira", "Wojda",
               "Lotfi", "Perry", "XiNan", "Kazimierczuk", "Dimitrakakis",
               "Muehlethaler", "Holguin"]
PROX_MODELS = ["Rossmanith", "Wang", "Ferreira", "Albach", "Lammeraner", "Dowell",
               "XiNan", "Wojda", "Sullivan", "Bartoli", "Vandelac"]
FIELD_MODELS = ["BinnsLawrenson", "Lammeraner", "Wang", "Albach"]
FRING_MODELS = ["Albach", "Roshen", "Sullivan"]

# Key frequencies. Files with their own operating-point frequency get that
# added in as well so the user gets FREQ-at-design data.
FREQS_KEY = [1, 10000, 100000, 1000000]


def _valid_candidates() -> list[Path]:
    skipped: dict[str, str] = {}
    out = []
    for p in sorted(DATA_DIR.iterdir()):
        if p.suffix.lower() != ".json":
            continue
        try:
            j = json.load(open(p))
        except Exception as e:
            skipped[p.name] = f"parse err: {type(e).__name__}"
            continue
        if not isinstance(j, dict):
            skipped[p.name] = "not a dict"
            continue
        mag = j.get("magnetic"); inp = j.get("inputs")
        if not mag or not inp:
            skipped[p.name] = "no magnetic or inputs"; continue
        ops = inp.get("operatingPoints") or []
        if not ops:
            skipped[p.name] = "no operating points"; continue
        op0 = ops[0]
        ewp = op0.get("excitationsPerWinding") or []
        if not ewp:
            skipped[p.name] = "no excitations"; continue
        if not ewp[0].get("current"):
            skipped[p.name] = "no current"; continue
        core_fd = (mag.get("core") or {}).get("functionalDescription")
        coil_fd = (mag.get("coil") or {}).get("functionalDescription") or []
        if not core_fd or not coil_fd:
            skipped[p.name] = "no core/coil fd"; continue
        out.append(p)
    OUT_SKIP.parent.mkdir(parents=True, exist_ok=True)
    OUT_SKIP.write_text("\n".join(f"{name}\t{reason}" for name, reason in sorted(skipped.items())))
    return out


def _reshape_at_freq(mas: dict, freq: float) -> dict:
    d = copy.deepcopy(mas)
    op = d["inputs"]["operatingPoints"][0]
    exc = op["excitationsPerWinding"][0]
    exc["frequency"] = float(freq)
    I_peak = float(exc["current"]["processed"]["peak"])
    n = 128
    exc["current"]["waveform"] = {
        "data": [I_peak * math.sin(2 * math.pi * i / n) for i in range(n)],
        "time": [i / (freq * n) for i in range(n)],
        "ancillaryLabel": "Sinusoidal",
    }
    exc["current"]["processed"]["effectiveFrequency"] = freq
    exc["current"]["processed"]["acEffectiveFrequency"] = freq
    exc["current"]["harmonics"] = {"amplitudes": [0, I_peak], "frequencies": [0, freq]}
    return d


def _pyom_sweep(mas: dict, freqs: list[float], temp: float) -> list[tuple]:
    """Return list of (freq, skin, prox, field, fring, P) for all combos."""
    out = []
    PyOM.reset_settings()
    s = PyOM.get_settings()
    s["coilEnableUserWindingLossesModels"] = True
    PyOM.set_settings(s)
    for freq in freqs:
        m = _reshape_at_freq(mas, freq)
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
                            r = PyOM.calculate_winding_losses(
                                m["magnetic"], m["inputs"]["operatingPoints"][0], temp
                            )
                            P = r.get("windingLosses")
                            if P is None or not math.isfinite(P) or P <= 0:
                                continue
                            out.append((freq, skin, prox, fld, fr, P))
                        except Exception:
                            continue
    return out


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=None, help="Only process first N files")
    ap.add_argument("--skip-pyom", action="store_true")
    ap.add_argument("--resume", action="store_true",
                    help="Append to existing TSV and skip files already recorded")
    args = ap.parse_args()

    OUT_PYOM.parent.mkdir(parents=True, exist_ok=True)
    candidates = _valid_candidates()
    if args.limit:
        candidates = candidates[: args.limit]
    print(f"Found {len(candidates)} candidate MAS files")
    print(f"Skipped list: {OUT_SKIP}")

    if not args.skip_pyom:
        # Resume support: skip files already in the TSV
        done = set()
        mode = "w"
        if args.resume and OUT_PYOM.exists():
            for ln in OUT_PYOM.read_text().splitlines()[1:]:
                done.add(ln.split("\t", 1)[0])
            mode = "a"
            print(f"Resuming; already done: {len(done)} files")
        with open(OUT_PYOM, mode, buffering=1) as f:
            if mode == "w":
                f.write("mas_file\ttest_freq_hz\tskin\tprox\tfield\tfringing\tP_cu_W\n")
            for i, p in enumerate(candidates, start=1):
                if p.name in done:
                    print(f"[{i}/{len(candidates)}] skip {p.name} (already done)")
                    continue
                try:
                    raw = json.load(open(p))
                except Exception:
                    continue
                op0 = raw["inputs"]["operatingPoints"][0]
                temp = float((op0.get("conditions") or {}).get("ambientTemperature") or 22.0)
                print(f"[{i}/{len(candidates)}] {p.name} (temp={temp}°C)", flush=True)
                # Mark file as attempted BEFORE running — so if PyOM segfaults
                # (uncatchable from Python), a resume run skips this file.
                f.write(f"{p.name}\t-1\tATTEMPTED\t-\t-\t-\t0\n")
                f.flush()
                try:
                    rows = _pyom_sweep(raw, FREQS_KEY, temp)
                    for freq, skin, prox, fld, fr, P in rows:
                        f.write(f"{p.name}\t{freq}\t{skin}\t{prox}\t{fld}\t{fr}\t{P:.6f}\n")
                    f.flush()
                    print(f"  → {len(rows)} rows", flush=True)
                except Exception as e:
                    print(f"  ERROR: {type(e).__name__}: {str(e)[:200]}", flush=True)
        print(f"\nPyOM sweep written to {OUT_PYOM}")


if __name__ == "__main__":
    main()
