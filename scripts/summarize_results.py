"""Combine FEM (benchmark_planar_fem.py) and PyOM (pyom_model_sweep.py)
TSV outputs into a single summary report comparing each PyOM model combo
to the FEM reference at matching (test, frequency) points.

Produces:
    scratch/evaluation_summary.md   — markdown report
    scratch/best_per_test.tsv       — best-matching combos for each test
"""
from __future__ import annotations

import math
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FEM_TSV = ROOT / "scratch" / "planar_fem_results.tsv"
PYOM_TSV = ROOT / "scratch" / "pyom_model_sweep.tsv"
SUMMARY_MD = ROOT / "scratch" / "evaluation_summary.md"
BEST_TSV = ROOT / "scratch" / "best_per_test.tsv"


def _load_tsv(path: Path) -> list[dict]:
    lines = path.read_text().splitlines()
    header = lines[0].split("\t")
    rows = []
    for ln in lines[1:]:
        if not ln.strip() or ln.lstrip().startswith("#"):
            continue
        parts = ln.split("\t")
        if len(parts) != len(header):
            continue
        rows.append(dict(zip(header, parts)))
    return rows


def main():
    fem = _load_tsv(FEM_TSV)
    pyom = _load_tsv(PYOM_TSV)

    fem_by_key = {}
    for row in fem:
        key = (row["test_name"], int(float(row["frequency_hz"])))
        fem_by_key[key] = float(row["P_cu_W"])

    # Group PyOM rows by (test, combo). Collect P per freq and score vs FEM.
    combos = defaultdict(dict)   # (test, skin, prox, field, fring) -> {freq: P}
    freqs_seen = defaultdict(set)
    for row in pyom:
        test = row["test_name"]
        freq = int(float(row["frequency_hz"]))
        combo = (test, row["skin"], row["prox"], row["field"], row["fringing"])
        combos[combo][freq] = float(row["P_cu_W"])
        freqs_seen[test].add(freq)

    # Rank combos per test by sum of |log-ratio| to FEM over matched freqs
    ranked_per_test = defaultdict(list)
    for combo, per_freq in combos.items():
        test = combo[0]
        score = 0.0
        n_matched = 0
        for freq, P in per_freq.items():
            fem_val = fem_by_key.get((test, freq))
            if fem_val is None or fem_val <= 0 or P <= 0:
                continue
            score += abs(math.log(P / fem_val))
            n_matched += 1
        if n_matched > 0:
            ranked_per_test[test].append((score / n_matched, combo, per_freq, n_matched))

    # Also: PyOM default (Dowell skin + Ferreira prox + Albach field + Roshen fringing)
    default_combo_key = ("Dowell", "Ferreira", "Albach", "Roshen")

    SUMMARY_MD.parent.mkdir(parents=True, exist_ok=True)
    with open(SUMMARY_MD, "w") as f:
        f.write("# Planar-FEM vs PyOM Evaluation Summary\n\n")
        f.write(f"- FEM rows: {len(fem)}\n")
        f.write(f"- PyOM rows: {len(pyom)}\n")
        f.write(f"- Tests: {sorted({r['test_name'] for r in fem})}\n\n")
        for test in sorted(ranked_per_test):
            ranked = sorted(ranked_per_test[test], key=lambda x: x[0])
            fem_freqs = sorted(freqs_seen[test])
            f.write(f"## {test}\n\n")
            f.write(f"FEM reference at freqs: {fem_freqs}\n\n")
            f.write("| freq [Hz] | FEM [W] |\n|---|---|\n")
            for freq in fem_freqs:
                fv = fem_by_key.get((test, freq), None)
                f.write(f"| {freq} | {fv:.3f} |\n" if fv is not None else f"| {freq} | — |\n")
            f.write("\n**Top 10 PyOM combinations (by mean |log-ratio| vs FEM):**\n\n")
            f.write("| rank | skin | prox | field | fringing | score | ")
            f.write(" | ".join(f"P@{freq} [W]" for freq in fem_freqs) + " |\n")
            f.write("|---|---|---|---|---|---|")
            f.write("|".join(["---"] * len(fem_freqs)) + "|\n")
            for rank_i, (score, combo, per_freq, n_match) in enumerate(ranked[:10], start=1):
                vals = " | ".join(
                    f"{per_freq.get(freq, 0):.2f}" for freq in fem_freqs
                )
                f.write(f"| {rank_i} | {combo[1]} | {combo[2]} | {combo[3]} | {combo[4]} | {score:.3f} | {vals} |\n")
            # Show default + mkf setting for comparison
            default_match = next(
                ((s, c, p, n) for s, c, p, n in ranked
                 if c[1:] == default_combo_key), None)
            if default_match:
                _s, _c, _p, _ = default_match
                vals = " | ".join(f"{_p.get(freq, 0):.2f}" for freq in fem_freqs)
                f.write(f"\n**PyOM default** (`{_c[1]}/{_c[2]}/{_c[3]}/{_c[4]}`): score={_s:.3f}  — " + vals + "\n")
            f.write("\n")

    # Best per test TSV
    with open(BEST_TSV, "w") as f:
        f.write("test_name\tbest_skin\tbest_prox\tbest_field\tbest_fringing\tscore\tn_matched\n")
        for test in sorted(ranked_per_test):
            ranked = sorted(ranked_per_test[test], key=lambda x: x[0])
            if ranked:
                score, combo, per_freq, n_match = ranked[0]
                f.write(f"{test}\t{combo[1]}\t{combo[2]}\t{combo[3]}\t{combo[4]}\t{score:.4f}\t{n_match}\n")

    print(f"Wrote {SUMMARY_MD}")
    print(f"Wrote {BEST_TSV}")


if __name__ == "__main__":
    main()
