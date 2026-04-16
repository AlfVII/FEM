"""Multi-turn toroid sweep: take the validated 1-turn MAS and synthesize
N-turn versions with turns distributed around the ring, then compare FEM
inductance against PyOM and against the analytical N² scaling of the 1-turn
result.

The 1-turn case validates to 0.5%, so any N>1 disagreement with N²·L₁ points
at a bug in how multi-turn currents are handled — not in the core FEM solve.
"""
from __future__ import annotations
import copy
import json
import math
import re
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MAS_1T = Path("/home/alf/OpenMagnetics/MKF/tests/testData/bug_toroidal_one_turn_h_field.json")


def make_n_turn_mas(n: int) -> Path:
    mas = json.load(open(MAS_1T))
    coil_fd = mas["magnetic"]["coil"]["functionalDescription"][0]
    coil_fd["numberTurns"] = n

    td_1 = mas["magnetic"]["coil"]["turnsDescription"][0]
    x_in, y_in = td_1["coordinates"]
    x_out, y_out = td_1["additionalCoordinates"][0]
    r_in = math.hypot(x_in, y_in)
    r_out = math.hypot(x_out, y_out)
    length = td_1["length"]

    turns = []
    for k in range(n):
        theta = 2.0 * math.pi * k / n
        c, s = math.cos(theta), math.sin(theta)
        t = copy.deepcopy(td_1)
        t["coordinates"] = [r_in * c * (-1), r_in * s * (-1)]  # keep sign from template
        t["additionalCoordinates"] = [[r_out * c * (-1), r_out * s * (-1)]]
        t["name"] = f"Primary parallel 0 turn {k}"
        t["parallel"] = 0
        turns.append(t)
    mas["magnetic"]["coil"]["turnsDescription"] = turns

    tmp = tempfile.NamedTemporaryFile(mode="w", suffix=f"_N{n}.mas.json", delete=False)
    json.dump(mas, tmp)
    tmp.close()
    return Path(tmp.name)


def run_fem(mas_path: Path) -> dict:
    work = ROOT / "scratch" / f"elmer_N{mas_path.stem}"
    r = subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "solve_full.py"), str(mas_path),
         "--work-dir", str(work), "--base-name", f"N_{mas_path.stem}"],
        capture_output=True, text=True, timeout=600,
    )
    out = r.stdout + r.stderr
    m_Lm = re.search(r"L_m \(flux-linkage\)\s+=\s+([0-9.eE+-]+)\s+nH", out)
    m_B = re.search(r"B_peak \(core max\)\s+=\s+([0-9.eE+-]+)\s+mT", out)
    return {
        "L_m_nH": float(m_Lm.group(1)) if m_Lm else float("nan"),
        "B_peak_mT": float(m_B.group(1)) if m_B else float("nan"),
        "ok": r.returncode == 0,
    }


def pyom_L(mas_path: Path) -> float:
    sys.path.insert(0, "/home/alf/OpenMagnetics/MVB/src")
    from PyOpenMagnetics import PyOpenMagnetics as POM
    mas = json.load(open(mas_path))
    mag = mas["magnetic"]
    op = mas["inputs"]["operatingPoints"][0]
    f = op["excitationsPerWinding"][0]["frequency"]
    im = POM.calculate_inductance_matrix(mag, f, op)
    v = im["magnitude"]["Primary"]["Primary"]
    if isinstance(v, dict):
        return float(v["nominal"])
    return float(v)


def main():
    Ns = [1, 2, 4, 10, 30, 60]
    print(f"{'N':>4} {'L_FEM (µH)':>14} {'L_PyOM (µH)':>14} {'L_N²scale (µH)':>16} {'FEM/PyOM':>10} {'FEM/N²L1':>10}")
    L1_fem = None
    for n in Ns:
        path = make_n_turn_mas(n)
        fem = run_fem(path)
        pyom = pyom_L(path)
        L_fem = fem["L_m_nH"] * 1e-3
        L_pyom = pyom * 1e6
        if L1_fem is None:
            L1_fem = L_fem
        L_n2 = L1_fem * n * n
        print(f"{n:4d} {L_fem:14.4f} {L_pyom:14.4f} {L_n2:16.4f} "
              f"{(L_fem/L_pyom if L_pyom else 0):10.4f} {(L_fem/L_n2 if L_n2 else 0):10.4f}")
        path.unlink()


if __name__ == "__main__":
    main()
