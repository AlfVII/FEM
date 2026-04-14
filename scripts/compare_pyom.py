"""Compare our FEA pipeline against PyOpenMagnetics for the same MAS file.

Uses python3.11 because the PyOpenMagnetics wheel is cp311.
"""
import json
import sys
from pathlib import Path

import argparse
ROOT = Path(__file__).resolve().parent.parent
_ap = argparse.ArgumentParser()
_ap.add_argument("mas", nargs="?", default=str(ROOT / "tests" / "data" / "test_inductor.mas.json"))
_args, _ = _ap.parse_known_args()
MAS_PATH = Path(_args.mas)

from PyOpenMagnetics import PyOpenMagnetics as po

mas_raw = json.loads(MAS_PATH.read_text())
if "outputs" not in mas_raw:
    mas_raw["outputs"] = []
# Use PyOpenMagnetics autocomplete to populate the MAS
from PyOpenMagnetics import PyOpenMagnetics as PyOM
full = PyOM.mas_autocomplete(mas_raw, False)
if "data" in full and "magnetic" not in full:
    full = full["data"]
magnetic = full["magnetic"]
inputs = full["inputs"]
frequency = float(inputs["operatingPoints"][0]["excitationsPerWinding"][0]["frequency"])

# Inductance matrix
models = {}
L_mat = po.calculate_inductance_matrix(magnetic, frequency, models)
print("L matrix:")
print(json.dumps(L_mat, indent=2))

op = inputs["operatingPoints"][0]
temperature = float(op["conditions"].get("ambientTemperature", 25))

print(f"\n--- Summary ---")
L_nom = L_mat["magnitude"]["Primary"]["Primary"]["nominal"]
print(f"L (PyMKF)           : {L_nom*1e9:.3f} nH")

core_loss = po.calculate_core_losses(
    magnetic["core"], magnetic["coil"], inputs, models
)
print(f"P_core (PyMKF)      : {core_loss['coreLosses']*1e6:.3f} µW")
# B_peak from core losses (often stored in coreLossesPerMaterial or similar)
import json as _json
cl_keys = list(core_loss.keys())
print(f"core_loss keys: {cl_keys}")
for k in ["magneticFluxDensityPeak", "bPeak", "B_peak", "fluxDensityPeak"]:
    if k in core_loss:
        print(f"B_peak (PyMKF)      : {core_loss[k]*1e3:.3f} mT")
# Try to extract from nested structure
for k, v in core_loss.items():
    if isinstance(v, (int, float)) and 0 < v < 10:
        print(f"  {k} = {v:.4f} T = {v*1e3:.2f} mT (candidate B)")
    elif isinstance(v, dict):
        for kk, vv in v.items():
            if "flux" in kk.lower() or "field" in kk.lower() or "density" in kk.lower():
                print(f"  {k}.{kk} = {vv}")

wloss = po.calculate_winding_losses(magnetic, op, temperature)
# Pull scalar fields from winding losses
def digg(obj, keys):
    for k in keys:
        if isinstance(obj, dict) and k in obj:
            return obj[k]
    return None

# dump top-level keys and any obvious loss scalars
print("winding loss top keys:", list(wloss.keys())[:20])
for k in ["windingLosses", "totalLosses", "ohmicLosses"]:
    if k in wloss:
        print(f"  {k}:", wloss[k])
# dcResistance, totalLosses are common fields
print("  dcResistancePerTurn:", wloss.get("dcResistancePerTurn"))
print("  dcResistancePerWinding:", wloss.get("dcResistancePerWinding"))
print("  methodUsed:", wloss.get("methodUsed"))
R_dc_w = wloss.get("dcResistancePerWinding")
if R_dc_w:
    R = R_dc_w[0] if isinstance(R_dc_w, list) else R_dc_w
    I_rms = 1.0 / (2 ** 0.5)
    print(f"  Check: I_rms² × R_dc = {I_rms**2 * R * 1e6:.1f} µW")

# Stray capacitance
try:
    C = po.calculate_stray_capacitance(magnetic["coil"], op, {})
    print("\nStray capacitance:")
    print(json.dumps(C, indent=2)[:1500])
except Exception as e:
    print("stray_C err:", str(e)[:300])
