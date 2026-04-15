#!/usr/bin/env python3
"""Run benchmark: FEA transient vs PyMKF for all 24 MAS examples."""
import subprocess
import re
import os
import shutil
import glob
import sys

# Pass display environment so gmsh can initialize
ENV = os.environ.copy()
ENV.setdefault("DISPLAY", ":0")

EXAMPLES_DIR = "/home/alf/OpenMagnetics/MAS/examples"
SCRIPTS_DIR = "/home/alf/OpenMagnetics/FEM/scripts"
SCRATCH = "/home/alf/OpenMagnetics/FEM/scratch/elmer"
RESULTS = "/home/alf/OpenMagnetics/FEM/benchmark_results.tsv"
FEA_TIMEOUT = 600
PYMKF_TIMEOUT = 120

examples = sorted(glob.glob(f"{EXAMPLES_DIR}/*.json"))

rows = []

for idx, example in enumerate(examples, 1):
    name = os.path.basename(example).replace(".json", "")
    print(f"\n=== [{idx}/{len(examples)}] {name} ===", flush=True)

    # Clean scratch
    shutil.rmtree(SCRATCH, ignore_errors=True)

    # --- FEA ---
    print("  FEA...", flush=True)
    try:
        r = subprocess.run(
            ["python3", f"{SCRIPTS_DIR}/solve_full.py", "--transient", "--periods", "2", "--steps", "100", example],
            capture_output=True, text=True, timeout=FEA_TIMEOUT, env=ENV
        )
        out = r.stdout + r.stderr
        if "TODO: 2D planar/axisymmetric solve does not support toroidal cores" in out:
            notes_fea = "TODO_3D"
            L_fea = P_cu_fea = P_core_fea = B_peak_fea = ""
        elif r.returncode != 0:
            notes_fea = "crash"
            # Extract last error
            for line in reversed(out.splitlines()):
                if any(w in line.lower() for w in ["error", "exception", "traceback"]):
                    notes_fea = line.strip()[:80]
                    break
            L_fea = P_cu_fea = P_core_fea = B_peak_fea = ""
        elif "========== FEM results" not in out:
            notes_fea = "no_results"
            for line in reversed(out.splitlines()):
                if line.strip():
                    notes_fea = line.strip()[:80]
                    break
            L_fea = P_cu_fea = P_core_fea = B_peak_fea = ""
        else:
            notes_fea = "ok"
            m = re.search(r'L_m \(flux-linkage\)\s+=\s+([\d.]+)\s+nH', out)
            L_fea = m.group(1) if m else ""
            m = re.search(r'P_cu \(winding\)\s+=\s+([\d.]+)\s+µW', out)
            P_cu_fea = m.group(1) if m else ""
            m = re.search(r'P_core \(iGSE\)\s+=\s+([\d.]+)\s+µW', out)
            P_core_fea = m.group(1) if m else ""
            m = re.search(r'B_peak \(core max\)\s+=\s+([\d.]+)\s+mT', out)
            B_peak_fea = m.group(1) if m else ""
    except subprocess.TimeoutExpired:
        notes_fea = "timeout"
        L_fea = P_cu_fea = P_core_fea = B_peak_fea = ""

    print(f"  FEA: L={L_fea} nH  P_cu={P_cu_fea} µW  P_core={P_core_fea} µW  B={B_peak_fea} mT  [{notes_fea}]", flush=True)

    # --- PyMKF ---
    print("  PyMKF...", flush=True)
    try:
        r = subprocess.run(
            ["python3.11", f"{SCRIPTS_DIR}/compare_pyom.py", example],
            capture_output=True, text=True, timeout=PYMKF_TIMEOUT, env=ENV
        )
        out = r.stdout + r.stderr
        if r.returncode != 0:
            notes_py = "crash"
            for line in reversed(out.splitlines()):
                if any(w in line.lower() for w in ["error", "exception", "traceback"]):
                    notes_py = line.strip()[:80]
                    break
            L_py = P_cu_py = P_core_py = B_peak_py = ""
        else:
            notes_py = "ok"
            m = re.search(r'L \(PyMKF\)\s*:\s*([\d.]+)\s+nH', out)
            L_py = m.group(1) if m else ""
            m = re.search(r'P_core \(PyMKF\)\s*:\s*([\d.]+)\s+µW', out)
            P_core_py = m.group(1) if m else ""
            m = re.search(r'B_peak \(PyMKF\)\s*:\s*([\d.]+)\s+mT', out)
            B_peak_py = m.group(1) if m else ""
            # windingLosses in Watts -> µW
            m = re.search(r'windingLosses:\s*([\d.eE+\-]+)', out)
            if m:
                try:
                    P_cu_py = f"{float(m.group(1))*1e6:.3f}"
                except:
                    P_cu_py = ""
            else:
                P_cu_py = ""
    except subprocess.TimeoutExpired:
        notes_py = "timeout"
        L_py = P_cu_py = P_core_py = B_peak_py = ""

    print(f"  PyMKF: L={L_py} nH  P_cu={P_cu_py} µW  P_core={P_core_py} µW  B={B_peak_py} mT  [{notes_py}]", flush=True)

    rows.append((idx, name, L_fea, P_cu_fea, P_core_fea, B_peak_fea,
                 L_py, P_cu_py, P_core_py, B_peak_py, notes_fea, notes_py))

# Write TSV
with open(RESULTS, "w") as f:
    f.write("idx\tname\tL_FEM\tP_cu_FEM\tP_core_FEM\tB_peak_FEM\tL_PyMKF\tP_cu_PyMKF\tP_core_PyMKF\tB_peak_PyMKF\tnotes_FEM\tnotes_PyMKF\n")
    for row in rows:
        f.write("\t".join(str(x) for x in row) + "\n")

print(f"\nResults saved to {RESULTS}")

# Print markdown table
def ratio(a, b):
    try:
        r = float(a) / float(b)
        return f"{r:.2f}"
    except:
        return "n/a"

print("\n")
print("| # | Name | L_FEM (nH) | L_PyMKF (nH) | L ratio | P_cu_FEM (µW) | P_cu_PyMKF (µW) | P_cu ratio | P_core_FEM (µW) | P_core_PyMKF (µW) | P_core ratio | B_peak_FEM (mT) | B_peak_PyMKF (mT) | Notes |")
print("|---|------|-----------|--------------|---------|--------------|----------------|------------|----------------|------------------|-------------|----------------|-----------------|-------|")
for row in rows:
    (idx, name, L_fea, P_cu_fea, P_core_fea, B_peak_fea,
     L_py, P_cu_py, P_core_py, B_peak_py, notes_fea, notes_py) = row
    notes = notes_fea if notes_fea != "ok" else (notes_py if notes_py != "ok" else "")
    print(f"| {idx} | {name} | {L_fea} | {L_py} | {ratio(L_fea, L_py)} | {P_cu_fea} | {P_cu_py} | {ratio(P_cu_fea, P_cu_py)} | {P_core_fea} | {P_core_py} | {ratio(P_core_fea, P_core_py)} | {B_peak_fea} | {B_peak_py} | {notes} |")
