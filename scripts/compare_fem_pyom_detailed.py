#!/usr/bin/env python3
"""Compare FEM vs PyOM with CORRECT API and DC validation."""
import subprocess
import json
import copy
import sys
import os
import shutil
import re
import math
from pathlib import Path

EXAMPLES_DIR = "/home/alf/OpenMagnetics/MAS/examples"
FEM_DIR = "/home/alf/OpenMagnetics/FEM"
SCRATCH = "/home/alf/OpenMagnetics/FEM/scratch"
VENV_PYTHON = "/home/alf/OpenMagnetics/FEM/.venv/bin/python"

sys.path.insert(0, FEM_DIR)
sys.path.insert(0, "/home/alf/OpenMagnetics/MVB/src")

from fem_mas.mas_loader import load_mas
from fem_mas.geometry import build_tagged_solids
from fem_mas.section2d import section_solids_xy
from PyOpenMagnetics import PyOpenMagnetics as PyOM

EXAMPLES = [
    "01_simple_inductor_etd34_n87.json",
    "02_flyback_efd25_3c95.json",
    "03_buck_inductor_pq3230_n95.json",
    "04_forward_xfmr_e3216_n87.json",
    "05_pfc_inductor_t4020_hf60.json",
    "06_llc_xfmr_eq4128_3c97.json",
    "07_cmc_t2515_w800.json",
    "08_pq_inductor_pq5050_n27.json",
    "09_planar_xfmr_er2510_3c94.json",
    "10_emi_filter_ep13_3f46.json",
    "11_pushpull_etd49_tp4a.json",
    "12_boost_inductor_t5026_26.json",
    "13_current_sense_er95_n87.json",
    "14_dab_xfmr_pm8770_n97.json",
    "15_gan_inductor_e138_3f4.json",
    "16_coupled_inductor_e2513_dmr95.json",
    "17_cllc_xfmr_e5528_3c92a.json",
    "18_stacked_inductor_e7033_n27.json",
    "19_multi_op_xfmr_etd3920_pc95.json",
    "20_iso_buckboost_epc25_3c91.json",
    "21_interleaved_flyback_etd39_n87.json",
    "22_margin_tape_forward_e4218_3c95.json",
    "23_interleaved_llc_pq3530_n97.json",
    "24_margin_interleaved_flyback_pq3230_3c94.json",
]

def run_pyom(path):
    mas = load_mas(path)
    mag = mas['magnetic']
    op = mas['inputs']['operatingPoints'][0]
    temp = op['conditions']['ambientTemperature']
    
    res = {}
    try:
        r = PyOM.calculate_winding_losses(mag, op, temp)
        res['P_cu_total'] = float(r.get('windingLosses', 0)) * 1e6
        res['P_cu_ohmic'] = float(r.get('windingLossesPerWinding', [{}])[0].get('ohmicLosses', {}).get('losses', 0)) * 1e6
        skin = r.get('windingLossesPerWinding', [{}])[0].get('skinEffectLosses', {})
        prox = r.get('windingLossesPerWinding', [{}])[0].get('proximityEffectLosses', {})
        res['P_cu_skin'] = float(sum(skin.get('lossesPerHarmonic', []))) * 1e6 if skin else 0
        res['P_cu_prox'] = float(sum(prox.get('lossesPerHarmonic', []))) * 1e6 if prox else 0
        res['R_dc_total'] = float(r.get('dcResistancePerWinding', [0])[0]) if r.get('dcResistancePerWinding') else None
    except Exception as e:
        res['error'] = str(e)
    
    try:
        cl = PyOM.calculate_core_losses(mag['core'], mag['coil'], mas['inputs'], {})
        res['P_core'] = float(cl.get('coreLosses', 0)) * 1e6
        res['B_peak'] = float(cl.get('magneticFluxDensityPeak', 0)) * 1e3
    except Exception as e:
        res['P_core_err'] = str(e)

    try:
        lm = PyOM.calculate_inductance_from_number_turns_and_gapping(mag['core'], mag['coil'], op, {})
        res['L_m'] = float(lm) * 1e9
    except Exception:
        pass

    # L_leak from the inductance matrix (primary-referred short-circuit value).
    # PyOM.calculate_leakage_inductance returns 0 for the primary winding entry,
    # so we compute L_leak = L11 - M^2 / L22 directly from the matrix.
    try:
        freq = float(op['excitationsPerWinding'][0]['frequency'])
        L_mat = PyOM.calculate_inductance_matrix(mag, freq, {})
        magd = L_mat['magnitude']
        names = list(magd.keys())
        L11 = magd[names[0]][names[0]]['nominal']
        if len(names) >= 2:
            L22 = magd[names[1]][names[1]]['nominal']
            M = magd[names[0]][names[1]]['nominal']
            res['L_leak'] = float(L11 - M**2 / L22) * 1e9
    except Exception:
        pass

    return res

def run_fem(path):
    shutil.rmtree(SCRATCH, ignore_errors=True)
    ENV = os.environ.copy()
    ENV.setdefault("DISPLAY", ":0")
    try:
        r = subprocess.run(
            [VENV_PYTHON, f"{FEM_DIR}/scripts/solve_full.py", path],
            capture_output=True, text=True, timeout=600, env=ENV, cwd=FEM_DIR,
        )
        out = r.stdout + r.stderr
        if "TODO: 2D planar/axisymmetric solve does not support toroidal cores" in out:
            print("  FEM: TODO (toroid not supported in 2D)")
            return None
        result = {}
        m = re.search(r'L_m \(flux-linkage\)\s+=\s+([\d.eE+\-]+)\s+nH', out)
        result['L_m'] = float(m.group(1)) if m else None
        m = re.search(r'L_leak\s+=\s+([\d.eE+\-]+)\s+nH', out)
        result['L_leak'] = float(m.group(1)) if m else None
        m = re.search(r'P_cu \(winding\)\s+=\s+([\d.eE+\-]+)\s+[\u00b5u]W', out)
        result['P_cu'] = float(m.group(1)) if m else None
        m = re.search(r'P_core \(iGSE\)\s+=\s+([\d.eE+\-]+)\s+[\u00b5u]W', out)
        result['P_core'] = float(m.group(1)) if m else None
        m = re.search(r'B_peak \(core max\)\s+=\s+([\d.eE+\-]+)\s+mT', out)
        result['B_peak'] = float(m.group(1)) if m else None
        return result
    except Exception as e:
        print(f"  FEM exception: {e}")
        return None

def compute_fem_dc_from_geometry(path, sigma=5.315e7):
    mas = load_mas(path)
    tagged = build_tagged_solids(mas, include_bobbin=False)
    faces = section_solids_xy(tagged, axisymmetric=True)
    op = mas["inputs"]["operatingPoints"][0]
    coil = mas["magnetic"]["coil"]
    turns = coil.get("turnsDescription", [])
    func_desc = coil.get("functionalDescription", [])
    
    n_par_by_winding = {}
    for fd in func_desc:
        wname = fd.get("name", "")
        n_par_by_winding[wname] = int(fd.get("numberParallels", 1))
    
    excitations = op.get("excitationsPerWinding", [])
    I_rms_by_winding = {}
    for i, exc in enumerate(excitations):
        proc = exc.get("current", {}).get("processed", {})
        pk2pk = float(proc.get("peakToPeak", 0.0))
        offset = float(proc.get("offset", 0.0))
        label = proc.get("label", "")
        i_ac_rms = 0.0
        if label in ("Triangular", "Triangular_DC"):
            i_ac_rms = (pk2pk / 2.0) / math.sqrt(3)
        elif label in ("Rectangular", "Square"):
            i_ac_rms = pk2pk / 2.0
        elif label == "Sinusoidal":
            i_ac_rms = (pk2pk / 2.0) / math.sqrt(2)
        else:
            i_ac_rms = pk2pk / (2.0 * math.sqrt(2))
        I_rms_by_winding[i] = math.sqrt(i_ac_rms**2 + offset**2)
    
    P_dc = 0.0
    for tf in faces:
        if tf.role != "turn":
            continue
        turn_idx = tf.index
        if turn_idx >= len(turns):
            continue
        turn_desc = turns[turn_idx]
        wname = turn_desc.get("winding", "")
        n_par = n_par_by_winding.get(wname, 1)
        
        widx = None
        for j, fd in enumerate(func_desc):
            if fd.get("name") == wname:
                widx = j
                break
        if widx is None:
            continue
        
        I_winding_rms = I_rms_by_winding.get(widx, 0.0)
        I_turn = I_winding_rms / max(n_par, 1)
        
        bb = tf.face.BoundingBox()
        r_mean = (bb.xmax + bb.xmin) / 2.0
        A_2d = tf.face.Area()
        R_dc = (2.0 * math.pi * r_mean) / (sigma * A_2d)
        P_dc += I_turn**2 * R_dc
    
    return P_dc

hdr = (f"{'Example':<35} {'L_m FEM':>10} {'L_m PyOM':>10} {'L_leak FEM':>10} {'L_leak PyOM':>10} "
       f"{'P_cu FEM':>10} {'P_cu PyOM':>10} {'P_core FEM':>10} {'P_core PyOM':>10} {'B_peak FEM':>10} {'B_peak PyOM':>10}")
print(hdr)
print("-" * len(hdr))

for ex in EXAMPLES:
    path = f"{EXAMPLES_DIR}/{ex}"
    name = ex.replace(".json", "")[:34]

    fem = run_fem(path)
    pyom = run_pyom(path)
    fem_dc = compute_fem_dc_from_geometry(path)

    def fmt(v):
        return f"{v:.1f}" if v is not None else "-"

    f_Lm = fem.get('L_m') if fem else None
    p_Lm = pyom.get('L_m')
    f_Llk = fem.get('L_leak') if fem else None
    p_Llk = pyom.get('L_leak')
    f_Pcu = fem.get('P_cu') if fem else None
    p_Pcu = pyom.get('P_cu_total')
    f_Pcore = fem.get('P_core') if fem else None
    p_Pcore = pyom.get('P_core')
    f_B = fem.get('B_peak') if fem else None
    p_B = pyom.get('B_peak')

    print(f"{name:<35} {fmt(f_Lm):>10} {fmt(p_Lm):>10} {fmt(f_Llk):>10} {fmt(p_Llk):>10} "
          f"{fmt(f_Pcu):>10} {fmt(p_Pcu):>10} {fmt(f_Pcore):>10} {fmt(p_Pcore):>10} {fmt(f_B):>10} {fmt(p_B):>10}")

    if pyom and 'P_cu_skin' in pyom:
        print(f"  PyOM skin={pyom['P_cu_skin']:.0f}µW  prox={pyom['P_cu_prox']:.0f}µW  R_dc={pyom.get('R_dc_total')}")

    f_dc = fem_dc * 1e6 if fem_dc else None
    p_dc = pyom.get('P_cu_ohmic')
    if f_dc is not None and p_dc is not None and p_dc > 0:
        print(f"  DC Ratio FEM/PyOM = {f_dc/p_dc:.3f}")
