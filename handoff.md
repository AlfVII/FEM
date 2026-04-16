# Handoff: Planar Winding Loss FEM Benchmark

## Task
Run the 6 planar winding-loss test cases from `../MKF/tests/TestWindingLosses.cpp` through the OpenMagnetics FEM pipeline and update the C++ test file with FEM-computed `P_cu` expected values.

## Current Status
- **Pipeline modifications are complete** (`--work-dir`/`--base-name` CLI args, `coordinate_system` override, `_coord_sys` bugfix in transient).
- **Benchmark automation script is written** (`scripts/run_planar_benchmarks.py`).
- **Last attempt**: started running the full benchmark but was aborted (121 harmonic solves take ~1–3 hours).
- **Next step**: re-run `python3 scripts/run_planar_benchmarks.py` and verify the C++ update.

## Architecture & Flow

### 1. Input MAS files (read-only)
Located in `/home/alf/OpenMagnetics/MKF/tests/testData/`:
1. `Test_Winding_Losses_One_Turn_Planar_Sinusoidal_No_Fringing.json`
2. `Test_Winding_Losses_One_Turn_Planar_Sinusoidal_Fringing.json`
3. `Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_No_Fringing.json`
4. `Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_Fringing_Close.json`
5. `Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_Fringing_Far.json`
6. `Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_No_Fringing_Interleaving.json`

### 2. Scaling correction for planar windings
Axisymmetric FEM treats the z=0 slice as a cylindrical shell at radius `r`. The real planar turn is a spiral with longer path length. `P_cu` from FEM must be scaled by:
```
scale = turn_length / (2πr)
```
For these test cases `r ≈ 15.3 mm` and `turn_length ≈ 186 mm`, giving `scale ≈ 1.9368`. This is implemented in `run_planar_benchmarks.py::_scale_factor_from_mas()`.

### 3. Key code changes already made
- **`scripts/solve_full.py`**: added `--work-dir` and `--base-name` arguments so parallel solves don't clash.
- **`fem_mas/run_elmer.py`**: added optional `coordinate_system` parameter to `build_and_run()`, and fixed missing `_coord_sys` initialization in `build_and_run_transient()` (line ~467).
- **`scripts/run_planar_benchmarks.py`**: new script. It:
  1. Reads each MAS + frequency list.
  2. Generates a temporary MAS per frequency with the waveform updated.
  3. Spawns `solve_full.py` in a subprocess with a unique work dir / base name.
  4. Parses `P_cu (winding) = X µW` from stdout.
  5. Scales by path-length ratio.
  6. Writes `scratch/planar_fem_results.tsv`.
  7. Regex-replaces the expected-value arrays inside `../MKF/tests/TestWindingLosses.cpp`.

### 4. Running the benchmark
```bash
cd /home/alf/OpenMagnetics/FEM
python3 scripts/run_planar_benchmarks.py
```
This uses a `multiprocessing.Pool` with 8 workers. Each solve takes 15–90 seconds depending on mesh density and frequency. Total runtime is roughly 1–3 hours for all 121 frequency points.

### 5. Verifying the C++ update
After the script finishes, inspect:
- `/home/alf/OpenMagnetics/FEM/scratch/planar_fem_results.tsv` — should have 121 rows, no `NaN`.
- `/home/alf/OpenMagnetics/MKF/tests/TestWindingLosses.cpp` — the 6 `TEST_CASE` blocks should contain the new `{freq, P_cu}` arrays.

The regex in `update_cpp()` handles two patterns:
- Most tests: `runJsonBasedWindingLossesTest("...", temp, {{...}})` → replaced with single-brace `{freq, val}` list.
- Interleaving test: `expectedWindingLosses({...})` → same replacement.

### 6. Known issues / resolved
- **1 Hz ElmerGrid bug**: was historically failing when `gmsh` state leaked between meshing and ElmerGrid in the same process. This was fixed by running each solve as a separate subprocess (already done in `run_planar_benchmarks.py`). A quick parallel smoke-test with 3 workers at 1 Hz, 10 kHz, 20 kHz succeeded.
- **Cartesian 2D**: Elmer's `MagnetoDynamicsCalcFields` gives incorrect/negative Joule heating in Cartesian 2D, so the pipeline uses **axisymmetric mode** for planar windings with the length scaling correction described above.

## Next Steps
1. Run `python3 scripts/run_planar_benchmarks.py` to completion.
2. Check `scratch/planar_fem_results.tsv` for any `NaN` entries; if any, re-run those specific frequencies individually to debug.
3. Open `../MKF/tests/TestWindingLosses.cpp` and confirm the arrays were updated correctly.
4. (Optional) Compile MKF tests to ensure the C++ syntax is valid.
