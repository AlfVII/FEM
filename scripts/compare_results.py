#!/usr/bin/env python3
"""Compare FEM pipeline results vs PyOM analytical simulation for working MAS examples."""

import subprocess
import re
import os
import shutil
import sys
import json

EXAMPLES_DIR = "/home/alf/OpenMagnetics/MAS/examples"
FEM_DIR = "/home/alf/OpenMagnetics/FEM"
SCRATCH = "/home/alf/OpenMagnetics/FEM/scratch"
VENV_PYTHON = "/home/alf/OpenMagnetics/FEM/.venv/bin/python"
FEM_TIMEOUT = 600

WORKING_EXAMPLES = [
    "01_simple_inductor_etd34_n87.json",
    "03_buck_inductor_pq3230_n95.json",
    "06_llc_xfmr_eq4128_3c97.json",
    "08_pq_inductor_pq5050_n27.json",
    "09_planar_xfmr_er2510_3c94.json",
    "11_pushpull_etd49_tp4a.json",
    "13_current_sense_er95_n87.json",
    "14_dab_xfmr_pm8770_n97.json",
    "19_multi_op_xfmr_etd3920_pc95.json",
    "20_iso_buckboost_epc25_3c91.json",
    "21_interleaved_flyback_etd39_n87.json",
    "23_interleaved_llc_pq3530_n97.json",
    "24_margin_interleaved_flyback_pq3230_3c94.json",
]

ENV = os.environ.copy()
ENV.setdefault("DISPLAY", ":0")


def run_fem(path):
    """Run FEM pipeline and parse results. Returns dict or None."""
    shutil.rmtree(SCRATCH, ignore_errors=True)
    try:
        r = subprocess.run(
            [VENV_PYTHON, f"{FEM_DIR}/scripts/solve_full.py", path],
            capture_output=True, text=True, timeout=FEM_TIMEOUT, env=ENV,
            cwd=FEM_DIR,
        )
        out = r.stdout + r.stderr
        if r.returncode != 0 or "========== FEM results" not in out:
            return None
        result = {}
        m = re.search(r'L_m \(flux-linkage\)\s+=\s+([\d.eE+\-]+)\s+nH', out)
        result['L_m'] = float(m.group(1)) if m else None
        m = re.search(r'L_leak\s+=\s+([\d.eE+\-]+)\s+nH', out)
        result['L_leak'] = float(m.group(1)) if m else None
        m = re.search(r'P_cu \(winding\)\s+=\s+([\d.eE+\-]+)\s+[µu]W', out)
        result['P_cu'] = float(m.group(1)) if m else None
        m = re.search(r'P_core \(iGSE\)\s+=\s+([\d.eE+\-]+)\s+[µu]W', out)
        result['P_core'] = float(m.group(1)) if m else None
        return result
    except subprocess.TimeoutExpired:
        return None
    except Exception as e:
        print(f"  FEM exception: {e}", flush=True)
        return None


PYOM_HELPER = '''
import sys, json, math, copy
from PyOpenMagnetics import PyOpenMagnetics as PyOM

path = sys.argv[1]
with open(path) as f:
    raw = json.load(f)

mag = copy.deepcopy(raw["magnetic"])
# Replace "Basic" bobbin with "Dummy" so PyOM can process the coil shape
if mag["coil"].get("bobbin") == "Basic":
    mag["coil"]["bobbin"] = "Dummy"

inputs = raw["inputs"]
op = inputs["operatingPoints"][0]
freq = float(op["excitationsPerWinding"][0]["frequency"])
temperature = float(op["conditions"].get("ambientTemperature", 25))

res = {}

# L_m: self-inductance from number turns and gapping (works without coil processing)
try:
    lm = PyOM.calculate_inductance_from_number_turns_and_gapping(mag["core"], mag["coil"], op, {})
    res["L_m"] = float(lm) * 1e9  # H -> nH
except Exception as e:
    res["L_m"] = None

# Leakage inductance (needs winding index as int)
# For multi-winding transformers, PyOM returns a list per winding.
# The self-term (index 0) is 0; the mutual leakage is in the other entries.
# We pick the maximum non-zero value as the representative leakage.
try:
    n_windings = len(mag["coil"].get("functionalDescription", []))
    best_leak = None
    for widx in range(n_windings):
        ll = PyOM.calculate_leakage_inductance(mag, freq, widx)
        for item in ll.get("leakageInductancePerWinding", []):
            lv = item.get("nominal") if isinstance(item, dict) else item
            if lv is not None and float(lv) > 0:
                if best_leak is None or float(lv) > best_leak:
                    best_leak = float(lv)
    res["L_leak"] = best_leak * 1e9 if best_leak is not None else None
except Exception as e:
    res["L_leak"] = None

# Core losses (uses processed excitation from "inputs", not winding geometry)
try:
    mag_for_core = copy.deepcopy(mag)
    cl = PyOM.calculate_core_losses(mag_for_core["core"], mag_for_core["coil"], inputs, {})
    val = cl.get("coreLosses")
    res["P_core"] = float(val) * 1e6 if val is not None else None
except Exception as e:
    res["P_core"] = None

# Winding losses: use PyOM's full analytical model (supports round, planar, litz, etc.)
try:
    wl = PyOM.calculate_winding_losses(mag, op, temperature)
    val = wl.get("windingLosses")
    res["P_cu"] = float(val) * 1e6 if val is not None else None
except Exception as e:
    res["P_cu"] = None

print(json.dumps(res))
'''


def run_pyom(path):
    """Run PyOM analytical simulation via python3.11 subprocess. Returns dict or None."""
    try:
        r = subprocess.run(
            ["python3.11", "-c", PYOM_HELPER, path],
            capture_output=True, text=True, timeout=120, env=ENV,
        )
        if r.returncode != 0:
            print(f"  PyOM stderr: {r.stderr[-300:]}", flush=True)
            return None
        return json.loads(r.stdout.strip())
    except Exception as e:
        print(f"  PyOM exception: {e}", flush=True)
        return None


def fmt(val):
    """Format a number compactly, up to 8 chars wide."""
    if val is None:
        return "n/a"
    if val == 0.0:
        return "0"
    av = abs(val)
    if av >= 1e9:
        return f"{val/1e9:.2f}G"
    elif av >= 1e6:
        return f"{val/1e6:.2f}M"
    elif av >= 1e3:
        return f"{val:.0f}"
    elif av >= 100:
        return f"{val:.1f}"
    elif av >= 10:
        return f"{val:.2f}"
    else:
        return f"{val:.3f}"


def ratio_str(a, b):
    if a is None or b is None or b == 0:
        return "n/a"
    r = a / b
    return f"{r:.2f}"


def main():
    if len(sys.argv) > 1:
        paths = sys.argv[1:]
    else:
        paths = [f"{EXAMPLES_DIR}/{f}" for f in WORKING_EXAMPLES]

    rows = []
    for path in paths:
        name = os.path.basename(path).replace(".json", "")
        short = name[:28] + "..." if len(name) > 31 else name
        print(f"\n=== {name} ===", flush=True)

        print("  Running FEM...", flush=True)
        fem = run_fem(path)
        print(f"  FEM: {fem}", flush=True)

        print("  Running PyOM...", flush=True)
        pyom = run_pyom(path)
        print(f"  PyOM: {pyom}", flush=True)

        rows.append((short, fem, pyom))

    # --- Print table ---
    FW = 9   # field width per value
    RW = 5   # ratio width
    GW = FW * 2 + RW + 2  # group width per metric
    NAME_W = 32
    METRICS = [("L_m [nH]", "L_m"), ("L_leak [nH]", "L_leak"), ("P_cu [µW]", "P_cu"), ("P_core [µW]", "P_core")]

    print()
    # Header line 1
    hdr1 = f"{'Example':<{NAME_W}}"
    for label, _ in METRICS:
        hdr1 += f"  {label:<{GW}}"
    print(hdr1)

    # Header line 2
    hdr2 = " " * NAME_W
    sub = f"{'FEM':<{FW}}{'PyOM':<{FW}}{'ratio':<{RW}}"
    for _ in METRICS:
        hdr2 += f"  {sub}"
    print(hdr2)

    print("-" * (NAME_W + len(METRICS) * (GW + 2)))

    for short, fem, pyom in rows:
        line = f"{short:<{NAME_W}}"
        for _, key in METRICS:
            fv = fem.get(key) if fem else None
            pv = pyom.get(key) if pyom else None
            cell = f"{fmt(fv):<{FW}}{fmt(pv):<{FW}}{ratio_str(fv, pv):<{RW}}"
            line += f"  {cell}"
        print(line)


if __name__ == "__main__":
    main()
