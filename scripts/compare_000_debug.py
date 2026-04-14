#!/usr/bin/env python3
import subprocess
import json
import sys
import os
import shutil
import re
from pathlib import Path

FEM_DIR = "/home/alf/OpenMagnetics/FEM"
SCRATCH = "/home/alf/OpenMagnetics/FEM/scratch"
VENV_PYTHON = "/home/alf/OpenMagnetics/FEM/.venv/bin/python"

sys.path.insert(0, FEM_DIR)
sys.path.insert(0, "/home/alf/OpenMagnetics/MVB/src")

from fem_mas.mas_loader import load_mas
from PyOpenMagnetics import PyOpenMagnetics as PyOM

path = "/home/alf/OpenMagnetics/MAS/examples/000_debug.json"

# Run FEM
shutil.rmtree(SCRATCH, ignore_errors=True)
ENV = os.environ.copy()
ENV.setdefault("DISPLAY", ":0")
r = subprocess.run(
    [VENV_PYTHON, f"{FEM_DIR}/scripts/solve_full.py", path],
    capture_output=True, text=True, timeout=600, env=ENV, cwd=FEM_DIR,
)
out = r.stdout + r.stderr
fem = {}
m = re.search(r'L_m \(flux-linkage\)\s+=\s+([\d.eE+\-]+)\s+nH', out)
fem['L_m'] = float(m.group(1)) if m else None
m = re.search(r'P_cu \(winding\)\s+=\s+([\d.eE+\-]+)\s+[\u00b5u]W', out)
fem['P_cu'] = float(m.group(1)) if m else None
m = re.search(r'P_core \(iGSE\)\s+=\s+([\d.eE+\-]+)\s+[\u00b5u]W', out)
fem['P_core'] = float(m.group(1)) if m else None

# Run PyOM
mas = load_mas(path)
mag = mas['magnetic']
op = mas['inputs']['operatingPoints'][0]
temp = op['conditions']['ambientTemperature']

pyom = {}
try:
    wl = PyOM.calculate_winding_losses(mag, op, temp)
    pyom['P_cu_total'] = float(wl.get('windingLosses', 0)) * 1e6
    pyom['P_cu_ohmic'] = float(wl.get('windingLossesPerWinding', [{}])[0].get('ohmicLosses', {}).get('losses', 0)) * 1e6
    skin = wl.get('windingLossesPerWinding', [{}])[0].get('skinEffectLosses', {})
    prox = wl.get('windingLossesPerWinding', [{}])[0].get('proximityEffectLosses', {})
    pyom['P_cu_skin'] = float(sum(skin.get('lossesPerHarmonic', []))) * 1e6 if skin else 0
    pyom['P_cu_prox'] = float(sum(prox.get('lossesPerHarmonic', []))) * 1e6 if prox else 0
    pyom['R_dc_total'] = float(wl.get('dcResistancePerWinding', [0])[0]) if wl.get('dcResistancePerWinding') else None
except Exception as e:
    pyom['error'] = str(e)

try:
    cl = PyOM.calculate_core_losses(mag['core'], mag['coil'], mas['inputs'], {})
    pyom['P_core'] = float(cl.get('coreLosses', 0)) * 1e6
except Exception as e:
    pyom['P_core_err'] = str(e)

try:
    lm = PyOM.calculate_inductance_from_number_turns_and_gapping(mag['core'], mag['coil'], op, {})
    pyom['L_m'] = float(lm) * 1e9
except Exception:
    pass

print(f"000_debug.json @ 1 Hz:")
print(f"  FEM:  L_m={fem.get('L_m')!s:>12} nH  P_cu={fem.get('P_cu')!s:>12} µW  P_core={fem.get('P_core')!s:>12} µW")
print(f"  PyOM: L_m={pyom.get('L_m')!s:>12} nH  P_cu={pyom.get('P_cu_total')!s:>12} µW  P_core={pyom.get('P_core')!s:>12} µW")
if 'P_cu_skin' in pyom:
    print(f"  PyOM breakdown: ohmic={pyom['P_cu_ohmic']:.0f}µW  skin={pyom['P_cu_skin']:.0f}µW  prox={pyom['P_cu_prox']:.0f}µW  R_dc={pyom.get('R_dc_total')}")
if fem.get('P_cu') is not None and pyom.get('P_cu_total') is not None and pyom['P_cu_total'] > 0:
    print(f"  P_cu ratio FEM/PyOM = {fem['P_cu']/pyom['P_cu_total']:.3f}")
if fem.get('L_m') is not None and pyom.get('L_m') is not None and pyom['L_m'] > 0:
    print(f"  L_m ratio FEM/PyOM = {fem['L_m']/pyom['L_m']:.3f}")

# Also show MAS details
print("\nMAS details:")
coil = mag['coil']
for fd in coil.get('functionalDescription', []):
    print(f"  Winding: {fd.get('name')}, turns={fd.get('numberTurns')}, parallels={fd.get('numberParallels')}, wire={fd.get('wire', {}).get('name', '?')}")
exc = op['excitationsPerWinding'][0]['current']['processed']
print(f"  Current: peakToPeak={exc.get('peakToPeak')}, offset={exc.get('offset')}, rms={exc.get('rms')}")
