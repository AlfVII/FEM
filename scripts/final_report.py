"""Generate the final evaluation report combining all FEM + PyOM data.

Produces `scratch/FINAL_REPORT.md` with:
  1. Planar section — FEM vs PyOM-default vs best-PyOM-combo side-by-side,
     for every completed planar test at every matching frequency.
  2. All-MAS section — per-file loss distribution across all PyOM combos
     (min/max/median) at each frequency, highlighting which files have
     the widest model-to-model spread (proxy for uncertainty).
  3. Aggregate skin/proximity/field/fringing rankings — which combo
     most often lands in the top-10 for FEM match (planar only).
"""
from __future__ import annotations

import math
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FEM_TSV = ROOT / "scratch" / "planar_fem_results.tsv"
PYOM_PLANAR_TSV = ROOT / "scratch" / "pyom_model_sweep.tsv"
PYOM_ALL_TSV = ROOT / "scratch" / "all_mas_pyom_sweep.tsv"
OUT_MD = ROOT / "scratch" / "FINAL_REPORT.md"


def _load_tsv(path: Path) -> list[dict]:
    if not path.exists():
        return []
    lines = path.read_text().splitlines()
    if not lines:
        return []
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


def _agg_stats(values: list[float]) -> dict:
    if not values:
        return {"n": 0}
    sv = sorted(values)
    n = len(sv)
    return {
        "n": n,
        "min": sv[0],
        "p25": sv[n // 4],
        "median": sv[n // 2],
        "p75": sv[(3 * n) // 4],
        "max": sv[-1],
    }


def main():
    fem = _load_tsv(FEM_TSV)
    pyom_planar = _load_tsv(PYOM_PLANAR_TSV)
    pyom_all = _load_tsv(PYOM_ALL_TSV)

    # --- Planar comparison ---
    fem_by = {(r["test_name"], int(float(r["frequency_hz"]))): float(r["P_cu_W"]) for r in fem}
    planar_by = defaultdict(dict)  # (test, freq) -> {(skin,prox,field,fring): P}
    for r in pyom_planar:
        test = r["test_name"]; freq = int(float(r["frequency_hz"]))
        combo = (r["skin"], r["prox"], r["field"], r["fringing"])
        planar_by[(test, freq)][combo] = float(r["P_cu_W"])

    # Rank combos per test by mean |log-ratio| vs FEM across matched freqs
    combo_freq_scores = defaultdict(dict)  # (test, combo) -> {freq: log_ratio}
    for (test, freq), combos in planar_by.items():
        fv = fem_by.get((test, freq))
        if fv is None or fv <= 0:
            continue
        for combo, P in combos.items():
            if P > 0:
                combo_freq_scores[(test, combo)][freq] = math.log(P / fv)
    ranked_per_test = defaultdict(list)
    for (test, combo), per_freq in combo_freq_scores.items():
        if not per_freq:
            continue
        score = sum(abs(v) for v in per_freq.values()) / len(per_freq)
        ranked_per_test[test].append((score, combo, per_freq))
    for test in ranked_per_test:
        ranked_per_test[test].sort(key=lambda x: x[0])

    # --- All-MAS distribution stats ---
    all_by_file_freq = defaultdict(list)
    for r in pyom_all:
        key = (r["mas_file"], int(float(r["test_freq_hz"])))
        all_by_file_freq[key].append(float(r["P_cu_W"]))

    # --- Write markdown report ---
    OUT_MD.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_MD, "w") as f:
        f.write("# Final Evaluation Report — Planar FEM + All-MAS PyOM\n\n")
        f.write(f"- FEM TSV rows: {len(fem)}\n")
        f.write(f"- Planar PyOM sweep rows: {len(pyom_planar)}\n")
        f.write(f"- All-MAS PyOM sweep rows: {len(pyom_all)}\n\n")

        # 1. Planar section
        f.write("## 1. Planar FEM vs PyOM (6 tests × up to 20 freqs × 1848 model combos)\n\n")
        for test in sorted(ranked_per_test):
            ranked = ranked_per_test[test]
            fem_freqs = sorted({freq for (t, freq) in fem_by if t == test})
            f.write(f"### {test}\n\n")
            f.write("| freq [Hz] | FEM [W] | PyOM default [W] | best PyOM [W] |\n")
            f.write("|---|---|---|---|\n")
            default_key = ("Dowell", "Ferreira", "Albach", "Roshen")
            best_combo = ranked[0][1] if ranked else None
            for freq in fem_freqs:
                fv = fem_by.get((test, freq))
                combos = planar_by.get((test, freq), {})
                defp = combos.get(default_key)
                bestp = combos.get(best_combo) if best_combo else None
                ds = f"{defp:.2f}" if defp is not None else "—"
                bs = f"{bestp:.2f}" if bestp is not None else "—"
                f.write(f"| {freq} | {fv:.2f} | {ds} | {bs} |\n")
            if ranked:
                top = ranked[0]
                f.write(f"\n**Best-matching combo**: `skin={top[1][0]} prox={top[1][1]} field={top[1][2]} fringing={top[1][3]}` "
                        f"(score {top[0]:.3f} over {len(top[2])} freqs)\n\n")
            f.write("\n")

        # 2. Cross-test "winner" counts (how often each component shows up in top-5)
        f.write("## 2. Top-model aggregate (frequency in top-5 across planar tests)\n\n")
        skin_cnt = Counter(); prox_cnt = Counter(); fld_cnt = Counter(); fr_cnt = Counter()
        for test, ranked in ranked_per_test.items():
            for score, combo, per_freq in ranked[:5]:
                skin_cnt[combo[0]] += 1
                prox_cnt[combo[1]] += 1
                fld_cnt[combo[2]] += 1
                fr_cnt[combo[3]] += 1
        for name, cnt in [("skin", skin_cnt), ("prox", prox_cnt), ("field", fld_cnt), ("fringing", fr_cnt)]:
            f.write(f"**{name}** top-5 appearances: {', '.join(f'{k}:{v}' for k, v in cnt.most_common(5))}\n\n")

        # 3. All-MAS distribution
        f.write("## 3. All-MAS PyOM model spread (no FEM reference)\n\n")
        files_seen = sorted({key[0] for key in all_by_file_freq})
        freqs_seen = sorted({key[1] for key in all_by_file_freq})
        f.write(f"Processed {len(files_seen)} MAS files at frequencies {freqs_seen}.\n\n")
        f.write("**Widest model-spread (max/min ratio at 1 MHz):**\n\n")
        spreads = []
        for fn in files_seen:
            vals = all_by_file_freq.get((fn, 1_000_000), [])
            stats = _agg_stats(vals)
            if stats["n"] > 10 and stats["min"] > 0:
                spreads.append((stats["max"] / stats["min"], fn, stats))
        spreads.sort(reverse=True)
        f.write("| file | max/min | median [W] | min [W] | max [W] |\n|---|---|---|---|---|\n")
        for ratio, fn, s in spreads[:20]:
            f.write(f"| {fn} | {ratio:.2f} | {s['median']:.3g} | {s['min']:.3g} | {s['max']:.3g} |\n")

        f.write("\n**Narrowest spread (models agree):**\n\n")
        f.write("| file | max/min | median [W] |\n|---|---|---|\n")
        for ratio, fn, s in sorted(spreads)[:10]:
            f.write(f"| {fn} | {ratio:.2f} | {s['median']:.3g} |\n")

    print(f"Wrote {OUT_MD}")


if __name__ == "__main__":
    main()
