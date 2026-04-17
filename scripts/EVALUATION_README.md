# Full evaluation outputs

This run produces FEM and PyOM loss data for every planar benchmark
plus every valid MAS example, and combines them into a comparison
report. All outputs land in `scratch/`:

## Raw data

| file | contents |
|---|---|
| `planar_fem_results.tsv` | FEM (Elmer axi) loss at 20 freqs × 6 planar tests |
| `pyom_model_sweep.tsv`   | PyOM: 14 × 11 × 4 × 3 = 1848 combos × 6 planar × 4 freqs |
| `all_mas_pyom_sweep.tsv` | Same PyOM sweep × 94 valid MAS files × 4 freqs |
| `all_mas_skipped.txt`    | Files excluded from `evaluate_all_mas.py` + reason |

## Summaries

| file | how to regenerate |
|---|---|
| `evaluation_summary.md` | `python scripts/summarize_results.py` |
| `best_per_test.tsv`     | same script (best PyOM combo per planar test) |
| `FINAL_REPORT.md`       | `python scripts/final_report.py` |

## Runner scripts

| script | purpose |
|---|---|
| `benchmark_planar_fem.py`  | Runs Elmer axi on the 6 planar TEST_CASES |
| `pyom_model_sweep.py`      | Sweeps PyOM model combos on the same 6 tests |
| `evaluate_all_mas.py`      | Auto-discovers valid MAS files + sweeps them |
| `compare_fem_pyom.py`      | One-off comparison on a single MAS JSON |
| `fem_3d_pilot.py`          | 3D Elmer pilot for 1-turn planar ER |
| `summarize_results.py`     | Combines FEM + planar-PyOM sweep into a report |
| `final_report.py`          | Above + all-MAS spread statistics |

## Expected runtime

- `benchmark_planar_fem.py`: ~3 min per 1-turn test, 10-30 min per
  16-turn test → total ~60-90 min.
- `pyom_model_sweep.py`: ~4 min on 6 planars × 4 freqs (finished in
  this run).
- `evaluate_all_mas.py`: ~50 s per MAS file × 94 files ≈ 80 min.

Runs are embarrassingly parallel across cases but PyOM uses global
settings so don't run two PyOM sweeps concurrently.
