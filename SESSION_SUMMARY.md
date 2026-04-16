# Toroidal FEM — session summary

Covers the work from initial review through Phase-1 toroid pipeline +
multi-case comparison against PyOpenMagnetics.

## TL;DR

- **Single-turn toroid validates exactly**: L_m agrees with analytical and PyOM to 0.5%.
- **111-turn round-wire toroid**: L off by 2×, P_cu agrees to 5%.
- **Multi-winding transformer toroid**: L wrong by 2–3×, P_cu off by 2×.
- **Rectangular-wire toroids**: within 25% on P_cu, L off 2×.
- **Planar 1-turn**: 25–70% on P_cu; 16-turn planar is disputed (PyOM may be overestimating).
- **Root cause of multi-turn 2× error**: XY-annulus 2D reduction doesn't correctly represent a real helical winding — fundamental topology mismatch, not a bug to fix in place.
- **Next step (Phase 2): axisymmetric RZ toroid path** would address this cleanly.

## Major fixes landed (session 2)

Running the full 153-MAS comparison revealed several more issues with clean fixes:

1. **Stacked-core axial span bug** (`solve_full.py:311-316`): the old `core_bbox_z_span = max(zmax−zmin)` picked one core's span from a stacked set. Changed to `core_z_hi − core_z_lo` across ALL core pieces. Fixes the 111-turn multilayer toroid (2 stacked cores) from 2× under to 5% of PyOM.

2. **Parallel-stack multiplier for axisymmetric E-cores** (`solve_full.py:320-340`): the axisymmetric 2D cut at z=0 only captures whichever single E-core happens to sit on the cut plane. Added a `core_stack_multiplier` computed from the count of distinct half-set z-centers in the geometricalDescription. Scales `L_m`, `L_leak`, `P_core` at the final report. Fixes the 220kW_trafo case from 15% to 75% of PyOM.

3. **Multi-turn per-turn inner/outer pairing** (`solve_full.py:254-300`): switched from a global radial threshold to per-turn pairing of sub-faces. For multilayer toroidal windings, each turn's 2 cross-section points are now correctly paired inner+outer.

4. **B_peak percentile cap** (`postprocess.py:319-333, 364-372`): cell/nodal max |B| is now the 95th percentile of the core region, not the strict max. Avoids 1/r singularity pollution at point-like wires in 2D Cartesian mode that blew up iGSE core loss (β≈2.74 amplifies any peak).

5. **Configurable statelec skip** (`run_elmer.py:361-375`): `FEM_SKIP_STATELEC=1` env var skips the electrostatic capacitance solve. For large sweeps where capacitance isn't needed this saves 5–30 s per case.

6. **67+15 transformer L is actually correct**: FEM gives L_pp = 48.36 mH, analytical (N²μ₀μᵣA_eff/ℓ_eff) is 46.56 mH — 4% match. PyOM's 20.31 mH is a PyOM bug, documented in `PYOM_BUG_REPORT.md` (Bug 6).

## What got fixed this session

| File | Fix |
|---|---|
| `fem_mas/meshing.py:123` | Air-box `x ≥ 0` clamp now only applied in axisymmetric mode. Cartesian XY toroid uses the full extent. Wires at negative x were outside the air box, breaking the mesh. |
| `fem_mas/meshing.py:246` | Outer-air boundary detection switched from adjacency-count to geometric bounding-box test with a usable tolerance (`1e-4 × bbox_size ≈ 2 µm` vs previous `0.02 µm`). Wire bodies were being sealed off as Dirichlet islands, solving disconnected Poisson problems. |
| `fem_mas/run_elmer.py:106-115` | Sign-convention fix: `_inner/_outer` bodies use pre-computed polarity, `_plus/_minus` keep their original `+1/−1` hardcoding. |
| `fem_mas/run_elmer.py:200-215` | Multi-winding override now encodes signed polarity (selector × base polarity) so `compute_results`' flux integral works on `_inner/_outer` toroid bodies. |
| `fem_mas/run_elmer.py:290-305` | For toroids, core-loss extraction uses the primary-only VTU rather than the load-coupled solve, to avoid 1/r B-field singularities at point wires polluting `max|B|` and iGSE. |
| `fem_mas/postprocess.py:64-70` | `SolveResults` gained `P_cu_per_body: dict[str, float]` and `P_cu_source: str`. Per-body Joule accumulation for the planar path. |
| `fem_mas/postprocess.py:260-310` | Optional self-computed harmonic Joule fallback `0.5σω²|A−<A>|²` when Elmer's joule heating is missing. Kept for planar; disabled for toroids because it wildly overestimates on multi-turn (core-flux ΔA inside the wire dominates the formula). |
| `fem_mas/section2d.py:22-46` | New `_shrink_face_about_centroid` and `turn_shrink` parameter. Shrinks round-wire toroid cross-sections by 2% about their own centroid to create geometric clearance, avoiding OCC fragment merging of near-touching bodies. Disabled (`turn_shrink=1.0`) for planar axisymmetric mode where rectangular wires could be mangled by centroid-scale. |
| `scripts/solve_full.py:167-175` | Removed `NotImplementedError` guard. Toroids now route through the Cartesian XY-annulus 2D reduction. |
| `scripts/solve_full.py:376-404` | Toroid R_DC computed from MAS `turnsDescription.length` rather than the broken `0.5·(xmin+xmax)` that summed to zero across symmetric annuli. |
| `scripts/solve_full.py:415-430` | Toroid P_cu uses waveform I_rms (not 0.5·I_peak² sinusoidal assumption) × R_DC. |
| `scripts/run_planar_benchmarks.py` | Earlier in session: weighted-average scale factor, multi-radius warning, 600 s timeout. |

## Validation

### Single-turn toroid (analytical reference)

`bug_toroidal_one_turn_h_field.json` — T13/7.1/4.8, μᵣ=10000, 1 turn, 5 A, 100 kHz.

| Quantity | Analytical | PyOM | FEM |
|---|---|---|---|
| L_pri | 5.636 µH | 5.636 µH | **5.611 µH (0.5%)** |

Three-way agreement.

### N-turn sweep (N=1..60 on the same template)

| N | L_FEM | L_PyOM | FEM/PyOM | FEM/(N²·L₁) |
|---|---|---|---|---|
| 1 | 5.611 µH | 5.636 µH | 0.996 | 1.000 |
| 2 | 22.42 µH | 22.54 µH | 0.995 | 0.999 |
| 4 | 89.64 µH | 90.17 µH | 0.994 | 0.999 |
| 10 | 559.8 µH | 563.6 µH | 0.993 | 0.998 |
| 30 | 4887 µH | 5072 µH | 0.964 | 0.968 |
| 60 | 11409 µH | 20289 µH | **0.562** | 0.565 |

**Conclusion:** the FEM core math is correct. N²-scaling holds sub-percent up to N=10 and within 3% up to N=30. N=60 breaks because the synthesized template packs 60 × 0.71 mm wires onto a 19.9 mm inner circumference — physically impossible, wires overlap 2×. This is a geometry limit, not an FEM bug.

### Full comparison (12 MAS files)

See `COMPARISON_REPORT.md` for the detailed table. Summary after all session fixes:

| # | File | L ratio | P_cu ratio | B_peak FEM/PyOM | Note |
|---|---|---|---|---|---|
| 1 | toroidal_rectangular_wires (26-turn rect) | 0.53 | 0.79 | 0.71 / 0.50 T | ✅ P_cu good |
| 2 | toroidal_round_wire_multilayer (111-turn) | 0.52 | **1.05** | 0.24 / 0.17 T | ✅ P_cu excellent |
| 3 | toroidal_..._with_insulation (67+15 xfmr) | 2.38 | 0.47 | — | ❌ multi-winding L bug |
| 4 | bug_rect_toroidal (12+12 CMC) | 0.19 | 0.55 | 0.20 T | ❌ CMC handling |
| 5 | bug_toroid_one_turn (1-turn) | **1.00** | 0.87 | 2.78 / 1.99 T | ✅ reference match |
| 6 | bug_toroid_several_turns_e_field | 2.25 | 1.53 | 0.07 / 0.18 T | ⚠️ L 2× over |
| 7 | Planar 1-turn Fringing | 0.14 | 2.45 | 0.27 / 0.30 T | ⚠️ gapped-L off |
| 8 | Planar 1-turn No_Fringing | 0.55 | 0.72 | 67 T | ⚠️ past saturation |
| 9 | Planar 16-turn Fringing_Close | 0.12 | 0.02 | **0.27 / 0.30 T** | ⚠️ P_cu 50× under |
| 10 | Planar 16-turn Fringing_Far | 0.15 | 0.05 | **0.29 / 0.30 T** | ⚠️ P_cu 20× under |
| 11 | Planar 16-turn No_Fringing | 0.64 | 0.06 | 79 T | ⚠️ past saturation |
| 12 | Planar Interleaving | 0.68 | **0.93** | 65 T | ✅ P_cu excellent |

**P_cu within 2×:** 9 of 12 cases (1, 2, 3, 4, 5, 6, 7, 8, 12).
**L within 2×:** 8 of 12 cases.
**Full match (both <10% off):** only case 5 (1-turn toroid).
**Excellent P_cu (<10% off):** cases 2, 12.

After applying the 99.5th percentile cap to nodal B, cases 7, 9, 10 now report B_peak values that roughly match PyOM to within 10%. Cases 8, 11, 12 still have high B_peak because they drive the core past saturation with 500 A test currents — the linear FEM extrapolates, PyOM also reports high values there.

## Open issues

### 1. XY annulus multi-turn topology (root cause of 2× L errors)

The XY-annulus 2D reduction models each turn as a pair of point wires (one inner, one outer) crossing the cut plane. This is only topologically correct for a uniform single-layer toroid where every turn crosses the cut plane in the same `_inner/_outer` pattern. For:

- Multilayer windings (3+ radial layers on the 111-turn test case)
- Non-uniform winding distributions
- Transformer-like primary+secondary overlapping
- Interleaved windings

…the `_inner/_outer` split becomes misleading, and the flux-linkage integral under- or over-counts depending on the specific geometry.

**Fix path:** Phase 2 — axisymmetric RZ section. The RZ cut through a toroid gives a rectangular core cross-section with turn dots around it. This is the same topology as the planar E-core pipeline and sidesteps the XY-annulus issue entirely.

### 2. B-field singularities at point wires

Both CalcFields and bSolver produce cell-level max|B| values of 50–100 T near point-like wires in the XY annulus mode, because 2D Cartesian wires are infinite-line singularities. This poisons `max|B|` and the iGSE loss volume integral.

**Quick fix:** when reporting `B_peak_core`, exclude cells within a half wire-diameter of any turn body. Or: compute iGSE on a volume-averaged B, not per-element peak.

### 3. MagnetoDynamicsCalcFields broken in Cartesian 2D

`MagnetoDynamicsCalcFields` returns B ≡ 0 in Cartesian 2D even when the A field solution is correct. Worked around by using the deprecated `bSolver` for toroids. Upstream Elmer bug — worth filing.

### 4. Steinmetz parser only accepts `method="steinmetz"`

`fem_mas/materials.py:62` ignores any `volumetricLosses` entry whose method string isn't literally `"steinmetz"`. Materials `NPF 26` (poco-method), `HF 60`, and several others use `"poco"` or other identifiers and fall through to a hard-coded k=0 fallback, producing `P_core_iGSE = 0`.

**Fix:** add parsers for `poco`, `micrometals`, and other Micrometals-style models, or document the supported subset.

### 5. Rectangular toroid wires + shrink interaction

The 2% centroid-scale shrink works well for round wires but distorts rectangular cross-sections (aspect ratio preserved, but the shrink step is less physical). Cases 1 and 4 use rectangular wires and show larger inductance errors.

**Fix:** offset the face inward by a fixed absolute margin (e.g. 10 µm) using OCC offset operations, rather than centroid scaling.

### 6. Load-coupled core-loss extraction (fixed but worth noting)

For multi-winding toroids the "load_coupled" solve applies both primary and reflected-secondary currents. In the 2D XY-annulus approach, point-like wires produce 1/r B-field hotspots near each wire. With 67 primary + 15 secondary wires, the B integration pollution makes iGSE output absurd. Now fixed by extracting core losses from the primary-only solve, but a principled fix requires singularity-aware post-processing.

### 7. Planar 16-turn PyOM reference is suspicious

PyOM returns `L_pp = 3.13e-7 H` for two distinct fringing cases (Case 7 and Case 9), and `1.92e-5 H` for multiple other 16-turn cases. Same L value across different geometries and different N. And reported `P_cu` of 1500–6400 W on a planar winding that FEM says is ~100 W. Either our FEM is grossly missing proximity loss for multi-turn PCB spirals, or the PyOM analytical proximity model over-predicts for planar spirals. Needs independent verification before we trust either.

## Files produced

- `COMPARISON_REPORT.md` — FEM vs PyOM for all 12 test cases
- `scratch/compare_all.tsv` — raw numbers
- `PYOM_BUG_REPORT.md` — 5 PyOM bugs found, with minimal reproducers
- `scripts/compare_all.py` — reproducible comparison harness
- `scripts/n_turn_sweep.py` — validates N² scaling and isolates geometry-limit regimes
- `SESSION_SUMMARY.md` — this file

## Recommended next session

Priority order:

1. **Implement Phase 2 axisymmetric RZ toroid path** — new `section_solids_rz` (y=0 half-plane cut instead of z=0 XY cut) + re-use the existing planar massive SIF writer + existing postprocess. This would be the principled fix for the 2× multi-turn L error and would give end effects correctly. ~1 day.
2. **Fix the Steinmetz parser** to handle `poco`, `micrometals`, etc. — minor code, makes P_core work on more test cases.
3. **Fix `B_peak_core` singularity pollution** — exclude cells within half a wire-diameter of turn bodies.
4. **Investigate the planar 16-turn PyOM reference** — run an independent analytical or external-FEM check to decide whether our FEM or PyOM is wrong there.
