# AGENTS.md — OpenMagnetics FEM

Compact guide for agents working in this repo.

## What this repo is

Pure-Python 2D axisymmetric FEM pipeline for magnetic components (inductors / transformers).
Flow: **MAS JSON → PyOpenMagnetics autocomplete → MVB 3D CAD → z=0 section → gmsh mesh → ElmerFEM solve → VTU post-process**.

## External dependencies (sibling repos)

These must exist at the absolute paths hard-coded in source:

- `/home/alf/OpenMagnetics/MVB/src` — `OpenMagneticsVirtualBuilder` (geometry generation). Added to `sys.path` at runtime in many files.
- `/home/alf/OpenMagnetics/MAS/data` — material databases (`core_materials.ndjson`, `wire_materials.ndjson`, …).
- `/home/alf/OpenMagnetics/MAS/examples` — example MAS files (e.g. `09_planar_xfmr_er2510_3c94.json`).

## Key commands

| Command | Purpose |
|---------|---------|
| `python3 scripts/solve_full.py /path/to/file.mas.json` | End-to-end harmonic solve. Prints L_m, L_leak, P_cu, P_core, B_peak. |
| `python3 scripts/solve_full.py --transient --periods 2 --steps 100 <mas>` | Transient MagnetoDynamics2D solve (slower, more accurate for core loss). |
| `python3 scripts/smoke_pipeline.py` | Quick smoke test (loads MAS, runs MVB, lists solids). No FEA. |
| `python3 scripts/benchmark_all.py` | Runs transient solve + PyMKF comparison for all 24 MAS examples. Writes `benchmark_results.tsv`. |

**Benchmark shell version:** `bash scripts/run_benchmark.sh` (same logic, uses `timeout`).

## Python environment

- System `python3` is 3.12; the repo `.venv` points to `python3.11`.
- Some scripts call `python3.11` explicitly (e.g. `benchmark_all.py` for PyMKF compatibility).
- `pytest` is installed but there are **no pytest test files** currently — only `scripts/smoke_pipeline.py` and `tests/data/test_inductor.mas.json`.

## Architecture & entry points

| Module | Role |
|--------|------|
| `fem_mas/mas_loader.py` | `load_mas(path)` → runs `PyOM.mas_autocomplete()`; `is_planar(mas)` detects PCB-spiral windings. |
| `fem_mas/geometry.py` | `build_tagged_solids(mas)` → calls MVB `Builder().get_magnetic()`; returns `list[TaggedSolid]`. |
| `fem_mas/section2d.py` | `section_solids_xy(tagged_solids)` → XY plane cut at z=0; clips to `x ≥ 0` for axisymmetry. |
| `fem_mas/meshing.py` | `build_mesh(tagged_faces, ...)` → gmsh OCC fragment, skin-depth refinement, writes `.msh` + `.png`. |
| `fem_mas/run_elmer.py` | `build_and_run()` / `build_and_run_transient()` → ElmerGrid, SIF writer, solver launch. |
| `fem_mas/postprocess.py` | `compute_results()` / `compute_results_transient()` → reads VTU, returns L_m, P_cu, P_core, B_peak. |
| `fem_mas/elmer_writer.py` | SIF generation and Elmer mesh parsing. |
| `fem_mas/materials.py` | Resolves core (μ_r, σ, Steinmetz) and wire (σ) props from MAS material dicts. |

## Hard-won quirks

### 1. Mesh classification: area-order priority + `out_map` tracking in `meshing.py`
After `gmsh.model.occ.fragment()`, a turn face inside a core window appears in **both** the core's and the turn's `out_map` entries. The code assigns tags by processing imported surfaces in **descending face-area order** (cores first, turns last) so small specific faces overwrite large enclosing ones. Reverting this order causes massive misclassification (e.g. 4427 triangles tagged as a single turn).

The old polygon-based centroid lookup was removed because it failed when outer wires had unexpected winding order (CW vs CCW). The current implementation relies entirely on `out_map` from `gmsh.model.occ.fragment()`.

### 2. Post-process reads body IDs from `mesh.elements`, not the VTU
### 3. Parallel strands (`n_par`) must divide flux linkage
### 4. Transient winding loss is computed analytically, not from VTU Joule heating
### 5. Scratch workspace
- `scratch/` — gmsh `.msh`, `.png`, STEP exports, debug scripts output.
- `scratch/elmer/` — ElmerGrid output, SIFs, VTUs, `mesh.elements`.
- Both are `.gitignore`d. It is safe (and sometimes necessary) to `rm -rf scratch/elmer/` between runs.

## Toroidal cores — TODO (awaiting 3D)

Toroidal inductors / CMCs **cannot be solved accurately in 2D** with this pipeline. The `z=0` slice produces disconnected current dots, and neither planar 2D nor axisymmetric `(r,z)` can represent closed toroidal current loops. Any 2D result for toroids is physically meaningless (inductance off by 1–3 orders of magnitude).

`solve_full.py` now raises `NotImplementedError` with a clear TODO message when it encounters a toroidal core. Benchmark / comparison scripts skip these examples gracefully. A true 3D solver (Elmer `WhitneyAVSolver`) is required and is in progress.

## Gotchas when editing

- **Do not trust `gmsh.model.occ.getCenterOfMass()` alone** for face classification after fragment — it fails when outer wires had unexpected winding order (CW vs CCW). The current code uses `out_map` tracking instead.
- **CadQuery `Shape` vs `Solid/Compound`**: MVB sometimes returns a generic `cq.Shape`. `section2d.py` unwraps it via `val.Solids()` before sectioning.
- **Polarity & sign conventions**: `_plus` / `_minus` bodies are split by centroid x-sign (`x ≥ 0` vs `x < 0`). Current in `_minus` is implicitly negative. Primary winding polarity is `+1`, secondary is `-1` in `solve_full.py`.
- **SIF body numbers ≠ gmsh physical group numbers**: `elmer_writer.py::write_sif()` remaps them. Always use the returned `body_name_to_tag` dict when matching post-process masks.
- **VTU `GeometryIds` are SIF body numbers, not physical groups**: If you write diagnostic scripts that match VTU cell tags against `parse_elmer_mesh_bodies()` output, you will get nonsense — that function returns physical group numbers from `mesh.names`, while `GeometryIds` use the remapped SIF body IDs.
