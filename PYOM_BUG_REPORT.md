# PyOpenMagnetics bug report

Bugs found while building the 2D toroidal FEM pipeline in `OpenMagnetics/FEM`
and cross-checking results against PyOpenMagnetics.

## Environment

- **PyOpenMagnetics version:** 1.3.6 (installed in `.venv/lib/python3.11/site-packages/PyOpenMagnetics/`)
- **Python:** 3.11 (project venv at `/home/alf/OpenMagnetics/FEM/.venv`)
- **Platform:** Linux (WSL2)
- **Import pattern used throughout:**
  ```python
  from PyOpenMagnetics import PyOpenMagnetics as POM
  ```
- **MAS test data:** `/home/alf/OpenMagnetics/MKF/tests/testData/`

All reproducers below assume you are in `/home/alf/OpenMagnetics/FEM` with the
project venv active (`.venv/bin/python`).

---

## Bug 1 — `calculate_maxwell_capacitance_matrix` crashes on MAS files without a `bobbin` entry

**Severity:** blocker for any capacitance comparison against real MAS test
files; affects all toroidal test cases we checked.

**Affected API:**
```
POM.calculate_maxwell_capacitance_matrix(magnetic: json, operating_point: json) -> json
```

**Symptom:** returns a `{'data': 'Exception: ...'}` sentinel instead of a
matrix. The exception message:

```
Exception: [json.exception.out_of_range.403] key 'bobbin' not found
```

**Expected behavior:** either (a) compute the matrix using defaults when the
`bobbin` field is absent, or (b) raise a proper Python exception so callers
can catch it — returning `{'data': '<stringified exception>'}` is both
non-Pythonic and silently swallowed by `json.dumps`.

**Reproducer:**
```python
import json
from PyOpenMagnetics import PyOpenMagnetics as POM

MAS = "/home/alf/OpenMagnetics/MKF/tests/testData/toroidal_inductor_round_wire_multilayer.json"
mas = json.load(open(MAS))
op = mas["inputs"]["operatingPoints"][0]

cm = POM.calculate_maxwell_capacitance_matrix(mas["magnetic"], op)
print(cm)
# -> {'data': "Exception: [json.exception.out_of_range.403] key 'bobbin' not found"}
```

**Also reproduces on:**
- `toroidal_inductor_round_wire_multilayer_with_insulation.json` (67+15 turn
  multi-winding toroid)

**Root cause guess:** the C++ implementation unconditionally dereferences
`magnetic["coil"]["bobbin"]` instead of using `.value("bobbin", default)` or
an existence check. MAS test files for toroids commonly omit `bobbin` because
toroidal windings don't use a bobbin in the same sense as EI/ETD cores.

---

## Bug 2 — `calculate_leakage_inductance` signature confusing, crashes with `key 'coil' not found`

**Severity:** high — blocks leakage inductance cross-check for any multi-winding
magnetic. We could not find a working call site.

**Affected API:**
```
POM.calculate_leakage_inductance(arg0: json, arg1: float, arg2: int) -> json
```

The `__doc__` string truncates at
`"Calculate leakage inductance between wind"` — so the exact argument meaning
(which one is magnetic vs operating_point vs index-of-winding) is not
discoverable from the stub.

**Symptom:** all invocation patterns we tried failed. Either with the
signature-mismatch error, or with the same string-sentinel pattern as Bug 1:

```
{'data': "Exception: [json.exception.out_of_range.403] key 'coil' not found"}
```

**Reproducer:**
```python
import json
from PyOpenMagnetics import PyOpenMagnetics as POM

MAS = "/home/alf/OpenMagnetics/MKF/tests/testData/toroidal_inductor_round_wire_multilayer_with_insulation.json"
mas = json.load(open(MAS))
mag = mas["magnetic"]
op = mas["inputs"]["operatingPoints"][0]
f = op["excitationsPerWinding"][0]["frequency"]

# Attempt 1: (operating_point, frequency, winding_index)
try:
    print(POM.calculate_leakage_inductance(op, f, 0))
except TypeError as e:
    print("attempt 1 TypeError:", e)

# Attempt 2: (magnetic, frequency, winding_index) — matches the stub signature
print(POM.calculate_leakage_inductance(mag, f, 0))
# -> {'data': "Exception: [json.exception.out_of_range.403] key 'coil' not found"}
```

**Expected behavior:**
1. The stub docstring should be complete so callers know which argument is
   which (and whether the first is `magnetic` or an `operating_point`).
2. The function should either compute the leakage inductance or raise a real
   Python exception — not return a string sentinel inside a `{'data': ...}`
   dict.

**Impact:** we can't generate any PyOM reference value for `L_leak` to
compare against FEM output.

---

## Bug 3 — `calculate_core_losses` silently returns 0 on a 100 kHz toroidal transformer with a valid material

**Severity:** high — breaks core-loss validation for the best multi-winding
toroid test case we have.

**Affected API:**
```
POM.calculate_core_losses(core: json, coil: json, inputs: json, models: json) -> json
```

**Symptom:** returns `coreLosses = 0.0` and `magneticFluxDensityAcPeak = 0.0`
on `toroidal_inductor_round_wire_multilayer_with_insulation.json`, even
though:

- Core material is `"98"` and the MAS `material.volumetricLosses` contains
  a `"default"` model entry (i.e. data is present).
- Operating point is 100 kHz, 5 A peak triangular current on a 67-turn primary
  with μᵣ≈5186 — B_peak in the core should clearly be non-zero.
- The *same* API call on the single-winding case
  (`toroidal_inductor_round_wire_multilayer.json`, NPF 26, 250 Hz, triangular)
  returns `coreLosses = 1.1233 W` and `B_peak = 0.169 T` — so the path works
  for some inputs.

**Reproducer:**
```python
import json
from PyOpenMagnetics import PyOpenMagnetics as POM

# A: works — returns non-zero core loss
MAS_A = "/home/alf/OpenMagnetics/MKF/tests/testData/toroidal_inductor_round_wire_multilayer.json"
mas_a = json.load(open(MAS_A))
cl_a = POM.calculate_core_losses(
    mas_a["magnetic"]["core"], mas_a["magnetic"]["coil"], mas_a["inputs"], {}
)
print("A coreLosses:", cl_a["coreLosses"])               # -> 1.1233...
print("A B_peak:    ", cl_a["magneticFluxDensityAcPeak"])  # -> 0.1687...

# B: silently returns 0
MAS_B = "/home/alf/OpenMagnetics/MKF/tests/testData/toroidal_inductor_round_wire_multilayer_with_insulation.json"
mas_b = json.load(open(MAS_B))
cl_b = POM.calculate_core_losses(
    mas_b["magnetic"]["core"], mas_b["magnetic"]["coil"], mas_b["inputs"], {}
)
print("B coreLosses:", cl_b["coreLosses"])                # -> 0.0
print("B B_peak:    ", cl_b["magneticFluxDensityAcPeak"])   # -> 0.0
```

**Expected behavior:** either
- return a non-zero loss (correct answer), or
- fail loudly with a specific reason ("missing B-at-temperature correction
  table for material 98 at 100 kHz", "operating point excitation does not
  drive the primary", etc.).

Silently returning zero masks the problem and makes the data look valid.

**Hypothesis:** `calculate_core_losses` may internally skip the calculation
when `magneticFluxDensity` is not pre-populated in the operating point —
and `process_inputs` may populate it differently for this case. Worth
checking whether calling `POM.process_inputs(mas["inputs"])` before
`calculate_core_losses` changes the outcome.

---

## Bug 4 — `PyOpenMagnetics.process_inputs` silently mutates `excitation["frequency"]` to a harmonic

**Severity:** medium — quiet correctness hazard for any pipeline that
reads `exc["frequency"]` after calling `process_inputs`.

**Affected API:**
```
POM.process_inputs(inputs: json) -> json
```

**Symptom:** the input MAS has `operatingPoints[0].excitationsPerWinding[0].frequency = 250`,
but after `process_inputs` runs it reads `750`. The replacement appears to be
the dominant harmonic frequency (3rd harmonic of 250 Hz triangular = 750 Hz),
not the fundamental.

**Reproducer:**
```python
import json
from PyOpenMagnetics import PyOpenMagnetics as POM

MAS = "/home/alf/OpenMagnetics/MKF/tests/testData/toroidal_inductor_round_wire_multilayer.json"
raw = json.load(open(MAS))
print("before:", raw["inputs"]["operatingPoints"][0]
                    ["excitationsPerWinding"][0]["frequency"])  # -> 250

processed = POM.process_inputs(raw["inputs"])
print("after: ", processed["operatingPoints"][0]
                    ["excitationsPerWinding"][0]["frequency"])  # -> 750.0
```

**Expected behavior:** either
1. **Don't mutate `frequency`.** Leave the fundamental in place and add a
   new field like `dominantHarmonicFrequency` or `effectiveFrequency`
   alongside it.
2. **Document the mutation clearly** in the `process_inputs` docstring and
   in the MAS schema: "`frequency` may be overwritten by the dominant
   non-DC harmonic after `process_inputs`".

The current behavior is dangerous for downstream tools: the FEM pipeline in
OpenMagnetics/FEM reads `exc["frequency"]` after `process_inputs` and runs a
single harmonic solve at 750 Hz with the full I_peak, which is **not** the
same physical setup as "a 250 Hz triangular waveform". This caused an
accidental P_cu match with PyOM's own (correct) harmonic decomposition at
low frequency where R_DC dominates, and was only detected because of a wide
discrepancy on another quantity.

Note: we already have `processed.effectiveFrequency` and
`processed.acEffectiveFrequency` populated with 19636.44 Hz on the same
operating point, so there are already purpose-built fields for this —
overwriting `frequency` is unnecessary and harmful.

---

## Bug 5 — `calculate_winding_losses` emits duplicate harmonic frequencies in its output

**Severity:** low — output quality issue, not a wrong-value bug. Mentioned
here so the fix can go in alongside the others.

**Affected API:**
```
POM.calculate_winding_losses(magnetic: json, operating_point: json, temperature: float) -> json
```

**Symptom:** the `harmonicFrequencies` list in `skinEffectLosses` and
`proximityEffectLosses` can contain duplicated entries, and the
`lossesPerHarmonic` list aligns with them positionally. Example from the
67+15 multi-winding case:

```python
# proximityEffectLosses.harmonicFrequencies: [0.0, 100000.0, 300000.0, 300000.0]
# proximityEffectLosses.lossesPerHarmonic: [0.0, 0.28890..., 0.06162..., 0.00524...]
```

`300000.0` appears twice with different loss values. It's unclear whether
this is (a) a double-counted harmonic that would lead to `sum(lossesPerHarmonic)`
overestimating the total, or (b) two different physical quantities being
flattened into one list.

**Reproducer:**
```python
import json
from PyOpenMagnetics import PyOpenMagnetics as POM

MAS = "/home/alf/OpenMagnetics/MKF/tests/testData/toroidal_inductor_round_wire_multilayer_with_insulation.json"
mas = json.load(open(MAS))
wl = POM.calculate_winding_losses(
    mas["magnetic"],
    mas["inputs"]["operatingPoints"][0],
    100.0,
)
primary = wl["windingLossesPerWinding"][0]
prox = primary["proximityEffectLosses"]
print("freqs:", prox["harmonicFrequencies"])
print("losses:", prox["lossesPerHarmonic"])
```

**Expected behavior:** harmonic frequency list should contain each unique
harmonic exactly once, or the schema should document what the second
`300000.0` entry represents.

---

## Bug 6 — `calculate_inductance_matrix` returns half of the textbook value for multi-winding toroidal transformers

**Severity:** high — breaks any cross-check of toroidal transformer inductance.

**Affected API:**
```
POM.calculate_inductance_matrix(magnetic: json, frequency: float, operating_point: json) -> json
```

**Symptom:** for `toroidal_inductor_round_wire_multilayer_with_insulation.json`
(T28/14/15 core, material "98" with μᵣ=5186, 67-turn primary + 15-turn
secondary), PyOM returns `L[Primary][Primary] = 20.31 mH`. The textbook
reluctance formula `N²·μ₀·μᵣ·A_eff/ℓ_eff` with the MAS-reported
`effectiveArea=1.05e-4 m²` and `effectiveLength=0.0660 m` gives **46.56 mH**
— 2.3× larger. Our independent 2D FEM also returns **48.36 mH** (4% off
analytical), confirming the analytical value.

**Reproducer:**
```python
import json, math
from PyOpenMagnetics import PyOpenMagnetics as POM

MAS = "/home/alf/OpenMagnetics/MKF/tests/testData/toroidal_inductor_round_wire_multilayer_with_insulation.json"
mas = json.load(open(MAS))
mag = mas["magnetic"]
op = mas["inputs"]["operatingPoints"][0]
f = op["excitationsPerWinding"][0]["frequency"]

im = POM.calculate_inductance_matrix(mag, f, op)
L_pp = im["magnitude"]["Primary"]["Primary"]["nominal"]
print(f"PyOM L_pp = {L_pp*1e3:.3f} mH")  # -> 20.308 mH

# Analytical from MAS effective parameters
pd = mag["core"]["processedDescription"]
eff = pd["effectiveParameters"]
mu_r = 5186  # from material '98'
N = 67
L_ana = N * N * 4 * math.pi * 1e-7 * mu_r * eff["effectiveArea"] / eff["effectiveLength"]
print(f"Analytical = {L_ana*1e3:.3f} mH")  # -> 46.560 mH
```

**Expected behavior:** return the self-inductance per N²·AL with the
effective parameters from the processed description. The 2.3× factor is
not explained by any known effect (not the loaded-primary Thevenin
equivalent, not core saturation at this operating point).

**Impact:** any tool using PyOM as a reference for toroidal transformer
inductance will get values ~2× too small. Flags as "FEM bug" things that
are actually correct.

---

## Bug 7 — `calculate_inductance_matrix` returns a suspiciously constant L_pp across distinct planar cases

**Severity:** medium — blocks cross-check for planar magnetics.

**Symptom:** for multiple unrelated planar MAS test files, PyOM's
`calculate_inductance_matrix` returns `L_pp = 3.13e-7 H` — the same value
— or `L_pp = 1.92e-5 H` for a different set of cases, regardless of
turn count or winding layout.

Examples (all from `MKF/tests/testData/`):
- `Test_Winding_Losses_One_Turn_Planar_Sinusoidal_Fringing.json` → `3.13e-7 H`
- `Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_Fringing_Close.json` → `3.13e-7 H`
- `Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_Fringing_Far.json` → `3.13e-7 H`
- `Test_Winding_Losses_One_Turn_Planar_Sinusoidal_No_Fringing.json` → `1.92e-5 H`
- `Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_No_Fringing.json` → `1.92e-5 H`
- `..._No_Fringing_Interleaving.json` → `1.92e-5 H`

Changing the turn count from 1 → 16 should change L_pp by ~256× (N²).
Getting the same value for 1-turn and 16-turn cases strongly suggests the
function is returning a cached or default value, not the computed one.

---

## Cross-cutting observation — string sentinels instead of exceptions

Bugs 1 and 2 both surface as:

```python
{"data": "Exception: <c++ exception message>"}
```

instead of raising a Python exception. This pattern:

1. **Hides errors from tooling.** `json.dumps` serializes it fine, so error
   strings end up in log files, comparison tables, and downstream MAS output
   without any loud failure.
2. **Breaks type expectations.** A caller expecting a `dict` with numeric
   fields gets a `dict` with a `"data"` string key and must special-case it.
3. **Loses the exception type.** `json.exception.out_of_range.403` is
   meaningful to C++ JSON library users but gets lost as a bare string.

**Recommended fix (library-wide):** convert C++ `std::exception` to Python
exceptions at the pybind11 boundary. Use a dedicated `PyOMException` subclass
if a library-specific type is useful, but make it a real Python exception
that `try/except` can catch and that propagates a real traceback.

---

## Suggested fix priority

1. **Bug 4 (`process_inputs` mutating frequency)** — quiet correctness
   hazard, affects every downstream consumer. Cheap to fix (rename or don't
   mutate).
2. **Bug 1 (`calculate_maxwell_capacitance_matrix`)** — blocks C matrix
   comparison; looks like a missing existence check in the C++ path.
3. **Bug 2 (`calculate_leakage_inductance`)** — blocks L_leak comparison;
   needs both a docstring fix and a missing-key fix.
4. **Bug 3 (`calculate_core_losses` silent zero)** — worst kind of bug
   because it produces plausible-looking output.
5. **Cross-cutting: replace string-sentinel exceptions with real
   `raise`s.** This is a one-time pybind11 boundary fix.
6. **Bug 5 (duplicate harmonic frequencies)** — cosmetic until confirmed
   to cause double-counting.
