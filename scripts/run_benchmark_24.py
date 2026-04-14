#!/usr/bin/env python3
"""Run all 24 MAS examples through FEM pipeline and compare against PyOpenMagnetics."""
import json
import math
import re
import subprocess
import sys
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, "/home/alf/OpenMagnetics/MVB/src")

PYTHON = "/home/alf/OpenMagnetics/FEM/.venv/bin/python"
MAS_DIR = Path("/home/alf/OpenMagnetics/MAS/examples")
SCRATCH = ROOT / "scratch"
SOLVE_SCRIPT = ROOT / "scripts" / "solve_full.py"

from PyOpenMagnetics import PyOpenMagnetics as PyOM

EXAMPLE_FILES = sorted(MAS_DIR.glob("[0-9][0-9]_*.json"))


def is_toroid(raw: dict) -> bool:
    """Return True if core shape is toroid (family 'T')."""
    try:
        shape = raw["magnetic"]["core"]["functionalDescription"]["shape"]
        return shape.lower().startswith("t") and any(c.isdigit() for c in shape[1:3])
    except (KeyError, TypeError):
        return False


def autocomplete_mas(raw: dict):
    """Try to autocomplete MAS; fix bobbin if needed."""
    try:
        result = PyOM.mas_autocomplete(raw, False)
        result = result.get('data', result) if isinstance(result, dict) and 'magnetic' not in result else result
        if isinstance(result, dict) and 'magnetic' in result:
            return result, None
    except Exception as e:
        if 'bobbin' in str(e).lower() or 'Basic' in str(e):
            pass
        else:
            return None, str(e)

    # Try with Dummy bobbin
    try:
        raw2 = json.loads(json.dumps(raw))
        raw2["magnetic"]["coil"]["bobbin"] = "Dummy"
        result = PyOM.mas_autocomplete(raw2, False)
        result = result.get('data', result) if isinstance(result, dict) and 'magnetic' not in result else result
        if isinstance(result, dict) and 'magnetic' in result:
            return result, None
        return None, "autocomplete returned unexpected structure even with Dummy bobbin"
    except Exception as e2:
        return None, f"bobbin fix failed: {e2}"


def get_pyom_values(path: Path):
    """Get L, P_cu, P_core from PyOpenMagnetics."""
    with open(path) as f:
        raw = json.load(f)
    if "outputs" not in raw:
        raw["outputs"] = []

    full, err = autocomplete_mas(raw)
    if full is None:
        return None, None, None, None, f"autocomplete failed: {err}"

    magnetic = full["magnetic"]
    inputs = full["inputs"]
    op = inputs["operatingPoints"][0]
    exc = op["excitationsPerWinding"][0]
    frequency = float(exc["frequency"])
    temperature = float(op["conditions"].get("ambientTemperature", 25))

    # Inductance
    L_nom = None
    try:
        models = {}
        L_mat = PyOM.calculate_inductance_matrix(magnetic, frequency, models)
        # Try to get primary-primary inductance
        mag = L_mat.get("magnitude", {})
        # Find first winding name
        winding_names = list(mag.keys())
        if winding_names:
            first = winding_names[0]
            L_nom = mag[first][first].get("nominal")
    except Exception as e:
        L_nom = None

    # Core losses
    P_core = None
    try:
        core_loss = PyOM.calculate_core_losses(magnetic["core"], magnetic["coil"], inputs, {})
        P_core = core_loss.get("coreLosses")
    except Exception as e:
        P_core = None

    # Winding losses
    P_cu = None
    try:
        wloss = PyOM.calculate_winding_losses(magnetic, op, temperature)
        P_cu = wloss.get("windingLosses") or wloss.get("totalLosses") or wloss.get("ohmicLosses")
        if P_cu is None:
            # Try to sum up losses per winding
            for k, v in wloss.items():
                if isinstance(v, (int, float)) and v > 0:
                    pass
    except Exception as e:
        P_cu = None

    return L_nom, P_cu, P_core, full, None


def parse_fem_output(stdout: str):
    """Parse FEM results from solve_full.py output."""
    L_m = P_cu = P_core = B_peak = None

    # Match lines like:  L_m (flux-linkage)  = XXX nH
    m = re.search(r'L_m.*?=\s*([\d.eE+\-]+)\s*nH', stdout)
    if m:
        L_m = float(m.group(1)) * 1e-9  # convert to H

    m = re.search(r'P_cu.*?=\s*([\d.eE+\-]+)\s*µW', stdout)
    if m:
        P_cu = float(m.group(1)) * 1e-6  # convert to W

    m = re.search(r'P_core.*?=\s*([\d.eE+\-]+)\s*µW', stdout)
    if m:
        P_core = float(m.group(1)) * 1e-6  # convert to W

    m = re.search(r'B_peak.*?=\s*([\d.eE+\-]+)\s*mT', stdout)
    if m:
        B_peak = float(m.group(1)) * 1e-3  # convert to T

    return L_m, P_cu, P_core, B_peak


def run_fem(path: Path, timeout=600):
    """Run solve_full.py for the given MAS file. Returns (L, P_cu, P_core, B_peak, error)."""
    # Wipe scratch to avoid stale state
    if SCRATCH.exists():
        shutil.rmtree(SCRATCH)

    try:
        result = subprocess.run(
            [PYTHON, str(SOLVE_SCRIPT), str(path)],
            capture_output=True,
            text=True,
            timeout=timeout
        )
        stdout = result.stdout + result.stderr
        if result.returncode != 0:
            return None, None, None, None, f"exit code {result.returncode}: {result.stderr[-500:]}"
        L_m, P_cu, P_core, B_peak = parse_fem_output(stdout)
        if L_m is None and P_cu is None:
            return None, None, None, None, f"no results parsed from output: {stdout[-300:]}"
        return L_m, P_cu, P_core, B_peak, None
    except subprocess.TimeoutExpired:
        return None, None, None, None, "timeout (>600s)"
    except Exception as e:
        return None, None, None, None, str(e)


def fmt(v, scale=1e9, unit="nH"):
    if v is None:
        return "N/A"
    return f"{v*scale:.2f}"


def ratio_str(a, b):
    if a is None or b is None or b == 0:
        return "N/A"
    return f"{a/b:.3f}"


results = []

for idx, path in enumerate(EXAMPLE_FILES):
    num = path.name[:2]
    name = path.stem
    print(f"\n[{num}] Processing {name} ...", flush=True)

    # Check for toroid
    with open(path) as f:
        raw = json.load(f)

    if is_toroid(raw):
        print(f"  -> SKIP: toroid core")
        results.append({
            "num": num, "name": name,
            "fem": (None, None, None, None, "skipped: toroid"),
            "pyom": (None, None, None, None, "skipped: toroid"),
        })
        continue

    # Get PyOM values
    print(f"  -> PyOM ...", flush=True)
    L_pyom, P_cu_pyom, P_core_pyom, full_mas, pyom_err = get_pyom_values(path)
    print(f"     L={fmt(L_pyom)} nH  P_cu={fmt(P_cu_pyom, 1e6, 'µW')} µW  P_core={fmt(P_core_pyom, 1e6, 'µW')} µW  err={pyom_err}", flush=True)

    # Run FEM
    print(f"  -> FEM ...", flush=True)
    L_fem, P_cu_fem, P_core_fem, B_peak_fem, fem_err = run_fem(path)
    print(f"     L={fmt(L_fem)} nH  P_cu={fmt(P_cu_fem, 1e6, 'µW')} µW  P_core={fmt(P_core_fem, 1e6, 'µW')} µW  err={fem_err}", flush=True)

    results.append({
        "num": num, "name": name,
        "fem": (L_fem, P_cu_fem, P_core_fem, B_peak_fem, fem_err),
        "pyom": (L_pyom, P_cu_pyom, P_core_pyom, None, pyom_err),
    })

# Print table
print("\n\n" + "="*140)
print("COMPARISON TABLE")
print("="*140)
header = f"{'#':>2} | {'Name':<45} | {'L_FEM(nH)':>10} | {'L_PyOM(nH)':>10} | {'L_ratio':>7} | {'Pcu_FEM(µW)':>11} | {'Pcu_PyOM(µW)':>12} | {'Pcu_ratio':>9} | {'Pcore_FEM(µW)':>13} | {'Pcore_PyOM(µW)':>14} | {'Pc_ratio':>8} | Notes"
print(header)
print("-"*140)

failures = []
for r in results:
    num = r["num"]
    name = r["name"]
    L_fem, P_cu_fem, P_core_fem, B_peak_fem, fem_err = r["fem"]
    L_pyom, P_cu_pyom, P_core_pyom, _, pyom_err = r["pyom"]

    notes = []
    if fem_err:
        notes.append(f"FEM: {fem_err[:60]}")
        failures.append(f"{num}: FEM: {fem_err[:80]}")
    if pyom_err:
        notes.append(f"PyOM: {pyom_err[:60]}")
        failures.append(f"{num}: PyOM: {pyom_err[:80]}")

    notes_str = "; ".join(notes)[:80]

    row = (
        f"{num:>2} | {name:<45} | {fmt(L_fem, 1e9, 'nH'):>10} | {fmt(L_pyom, 1e9, 'nH'):>10} | "
        f"{ratio_str(L_fem, L_pyom):>7} | {fmt(P_cu_fem, 1e6, 'µW'):>11} | {fmt(P_cu_pyom, 1e6, 'µW'):>12} | "
        f"{ratio_str(P_cu_fem, P_cu_pyom):>9} | {fmt(P_core_fem, 1e6, 'µW'):>13} | {fmt(P_core_pyom, 1e6, 'µW'):>14} | "
        f"{ratio_str(P_core_fem, P_core_pyom):>8} | {notes_str}"
    )
    print(row)

print("="*140)
print(f"\nTotal: {len(results)} examples")
ok = sum(1 for r in results if r["fem"][4] is None and r["pyom"][4] is None)
print(f"  Fully successful: {ok}")
skipped = sum(1 for r in results if "toroid" in (r["fem"][4] or ""))
print(f"  Skipped (toroid): {skipped}")
fem_fail = sum(1 for r in results if r["fem"][4] and "toroid" not in r["fem"][4])
pyom_fail = sum(1 for r in results if r["pyom"][4] and "toroid" not in (r["pyom"][4] or ""))
print(f"  FEM failures: {fem_fail}")
print(f"  PyOM failures: {pyom_fail}")
if failures:
    print("\nFailure details:")
    for f in failures:
        print(f"  {f}")
