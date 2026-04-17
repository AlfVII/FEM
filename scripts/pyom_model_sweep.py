"""Sweep every PyOM (skin × proximity × H-field × fringing) combination
against each planar benchmark test case, at a fixed frequency list,
and write a TSV.

For the 6 planar tests × 4 freqs × 1848 model combos, this is ~44k
PyOM calls; PyOM is fast (~100 ms each) so the whole thing runs in
~60-90 minutes.

Output columns (tab-separated):
    test_name, frequency_hz, skin, prox, field, fringing, P_cu_W
"""
from __future__ import annotations

import copy
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from PyOpenMagnetics import PyOpenMagnetics as PyOM  # noqa: E402
from scripts.benchmark_planar_fem import TEST_CASES  # noqa: E402

DATA_DIR = Path("/home/alf/OpenMagnetics/MKF/tests/testData")
OUT_TSV = ROOT / "scratch" / "pyom_model_sweep.tsv"

SKIN_MODELS = ["Dowell", "Albach", "Payne", "Kutkut", "Wang", "Ferreira", "Wojda",
               "Lotfi", "Perry", "XiNan", "Kazimierczuk", "Dimitrakakis",
               "Muehlethaler", "Holguin"]
PROX_MODELS = ["Rossmanith", "Wang", "Ferreira", "Albach", "Lammeraner", "Dowell",
               "XiNan", "Wojda", "Sullivan", "Bartoli", "Vandelac"]
FIELD_MODELS = ["BinnsLawrenson", "Lammeraner", "Wang", "Albach"]
FRING_MODELS = ["Albach", "Roshen", "Sullivan"]

# Subset of freqs per test case. Full 20-freq sweep × 1848 combos × 6 tests is
# ~20-hour runtime; cut to 4 frequencies (DC, 10k, 100k, 1M) covers the
# important regime.
FREQS_KEY = [1, 10000, 100000, 1000000]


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


def main():
    OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    total_combos = len(SKIN_MODELS) * len(PROX_MODELS) * len(FIELD_MODELS) * len(FRING_MODELS)
    print(f"sweeping {len(TEST_CASES)} tests × {len(FREQS_KEY)} freqs × {total_combos} model combos")

    PyOM.reset_settings()
    s = PyOM.get_settings()
    s["coilEnableUserWindingLossesModels"] = True
    PyOM.set_settings(s)

    with open(OUT_TSV, "w") as out:
        out.write("test_name\tfrequency_hz\tskin\tprox\tfield\tfringing\tP_cu_W\n")
        out.flush()
        for test in TEST_CASES:
            mas_path = DATA_DIR / test["file"]
            if not mas_path.exists():
                print(f"  SKIP {test['name']}: {mas_path} not found")
                continue
            with open(mas_path) as f:
                raw = json.load(f)
            print(f"\n======== {test['name']} ========")
            n_written = 0
            n_errors = 0
            for freq in FREQS_KEY:
                mas_f = _reshape_at_freq(raw, freq)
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
                                    n_errors += 1
                                    continue
                                try:
                                    r = PyOM.calculate_winding_losses(
                                        mas_f["magnetic"],
                                        mas_f["inputs"]["operatingPoints"][0],
                                        float(test["temp"]),
                                    )
                                    P = r.get("windingLosses")
                                    if P is None or P <= 0 or not math.isfinite(P):
                                        n_errors += 1
                                        continue
                                    out.write(f"{test['name']}\t{freq}\t{skin}\t{prox}\t{fld}\t{fr}\t{P:.6f}\n")
                                    n_written += 1
                                except Exception:
                                    n_errors += 1
                print(f"  freq={freq:>10} Hz  written so far: {n_written}, errors: {n_errors}")
                out.flush()
            print(f"  {test['name']}: {n_written} rows, {n_errors} errors")

    print(f"\nDone. Results written to {OUT_TSV}")


if __name__ == "__main__":
    main()
