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
try:
    ll = PyOM.calculate_leakage_inductance(mag, freq, 0)
    per_winding = ll.get("leakageInductancePerWinding", [])
    if per_winding:
        lv = per_winding[0]
        if isinstance(lv, dict):
            lv = lv.get("nominal")
        res["L_leak"] = float(lv) * 1e9 if lv is not None else None
    else:
        res["L_leak"] = None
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

# Winding losses: estimate from DC resistance + RMS current per winding
# (full winding_losses requires processed coil geometry which needs bobbin)
try:
    total_p_cu = 0.0
    coil_fds = mag["coil"]["functionalDescription"]
    for i, fd in enumerate(coil_fds):
        wire_name = fd.get("wire", "")
        n_turns = int(fd.get("numberTurns", 1))
        n_par = int(fd.get("numberParallels", 1))
        try:
            wire_data = PyOM.find_wire_by_name(wire_name)
        except Exception:
            wire_data = wire_name
        r_per_m = PyOM.calculate_dc_resistance_per_meter(wire_data, temperature)

        # Get mean turn length from core shape (approximate: use winding window + core limb)
        try:
            shape_data = PyOM.get_shape_data(mag["core"]["functionalDescription"]["shape"])
            dims = shape_data.get("dimensions", {})
            # MLT ≈ pi * (D + window_height) / 2 ... use simpler: pi * mean_of_core_limb_diameter
            d = dims.get("D", {}).get("maximum") or dims.get("D", {}).get("minimum")
            e = dims.get("E", {}).get("maximum") or dims.get("E", {}).get("minimum")
            if d and e:
                mlt = math.pi * (d + e) / 2.0
            elif d:
                mlt = math.pi * d
            else:
                mlt = 0.05  # fallback 5cm
        except Exception:
            mlt = 0.05

        total_turn_length = n_turns * mlt / n_par
        r_winding = r_per_m * total_turn_length

        # RMS current from processed excitation
        if i < len(op["excitationsPerWinding"]):
            exc = op["excitationsPerWinding"][i]
        else:
            exc = op["excitationsPerWinding"][0]
        proc = exc.get("current", {}).get("processed", {})
        i_rms = None
        if proc:
            label = proc.get("label", "")
            pk2pk = float(proc.get("peakToPeak", 0.0))
            offset = float(proc.get("offset", 0.0))
            dc = float(proc.get("dutyCycle", 0.5))
            if label in ("Triangular", "Triangular_DC"):
                i_ac_rms = (pk2pk / 2.0) / math.sqrt(3)
                i_rms = math.sqrt(i_ac_rms**2 + offset**2)
            elif label in ("Rectangular", "Square"):
                i_ac_rms = pk2pk / 2.0
                i_rms = math.sqrt(i_ac_rms**2 + offset**2)
            elif label == "Sinusoidal":
                i_ac_rms = (pk2pk / 2.0) / math.sqrt(2)
                i_rms = math.sqrt(i_ac_rms**2 + offset**2)
            else:
                i_rms = offset + pk2pk / (2.0 * math.sqrt(2))
        else:
            # waveform data
            wf = exc.get("current", {}).get("waveform", {})
            data = wf.get("data", [])
            if data:
                i_rms = math.sqrt(sum(v**2 for v in data) / len(data))
            else:
                i_rms = 1.0

        if i_rms is not None:
            total_p_cu += i_rms**2 * r_winding

    res["P_cu"] = total_p_cu * 1e6  # W -> µW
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
