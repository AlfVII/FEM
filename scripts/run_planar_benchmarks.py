"""Run planar winding-loss benchmarks in axisymmetric FEM, scale by path-length,
write TSV, and update the MKF C++ test file."""
import copy
import json
import math
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from multiprocessing import Pool

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = Path("/home/alf/OpenMagnetics/MKF/tests/testData")
OUT_TSV = ROOT / "scratch" / "planar_fem_results.tsv"
CPP_PATH = Path("/home/alf/OpenMagnetics/MKF/tests/TestWindingLosses.cpp")

# Each case: name, MAS filename, list of frequencies, temperature from test
TEST_CASES = [
    {
        "name": "One_Turn_No_Fringing",
        "cpp_name": "Test_Winding_Losses_One_Turn_Planar_Sinusoidal_No_Fringing",
        "file": "Test_Winding_Losses_One_Turn_Planar_Sinusoidal_No_Fringing.json",
        "freqs": [1, 10000, 20000, 30000, 40000, 50000, 60000, 70000, 80000, 90000,
                  100000, 200000, 300000, 400000, 500000, 600000, 700000, 800000, 900000, 1000000],
    },
    {
        "name": "One_Turn_Fringing",
        "cpp_name": "Test_Winding_Losses_One_Turn_Planar_Sinusoidal_Fringing",
        "file": "Test_Winding_Losses_One_Turn_Planar_Sinusoidal_Fringing.json",
        "freqs": [1, 10000, 20000, 30000, 40000, 50000, 60000, 70000, 80000, 90000,
                  100000, 200000, 300000, 400000, 500000, 600000, 700000, 800000, 900000, 1000000, 1500000],
    },
    {
        "name": "Sixteen_Turns_No_Fringing",
        "cpp_name": "Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_No_Fringing",
        "file": "Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_No_Fringing.json",
        "freqs": [1, 10000, 20000, 30000, 40000, 50000, 60000, 70000, 80000, 90000,
                  100000, 200000, 300000, 400000, 500000, 600000, 700000, 800000, 900000, 1000000],
    },
    {
        "name": "Sixteen_Turns_Fringing_Close",
        "cpp_name": "Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_Fringing_Close",
        "file": "Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_Fringing_Close.json",
        "freqs": [1, 10000, 20000, 30000, 40000, 50000, 60000, 70000, 80000, 90000,
                  100000, 200000, 300000, 400000, 500000, 600000, 700000, 800000, 900000, 1000000],
    },
    {
        "name": "Sixteen_Turns_Fringing_Far",
        "cpp_name": "Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_Fringing_Far",
        "file": "Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_Fringing_Far.json",
        "freqs": [1, 10000, 20000, 30000, 40000, 50000, 60000, 70000, 80000, 90000,
                  100000, 200000, 300000, 400000, 500000, 600000, 700000, 800000, 900000, 1000000],
    },
    {
        "name": "Sixteen_Turns_Interleaving",
        "cpp_name": "Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_No_Fringing_Interleaving",
        "file": "Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_No_Fringing_Interleaving.json",
        "freqs": [1, 10000, 20000, 30000, 40000, 50000, 60000, 70000, 80000, 90000,
                  100000, 200000, 300000, 400000, 500000, 600000, 700000, 800000, 900000, 1000000],
    },
]


def _waveform_at_frequency(peak, frequency, n_samples=128):
    period = 1.0 / frequency if frequency > 0 else 1.0
    data = [peak * math.sin(2 * math.pi * i / n_samples) for i in range(n_samples)]
    time = [i * period / n_samples for i in range(n_samples)]
    return data, time


def _ac_dc_from_waveform(signal):
    wf = signal.get("waveform")
    if wf and "data" in wf:
        data = list(wf["data"])
        I_DC = sum(data) / len(data)
        I_AC_peak = max(abs(v - I_DC) for v in data)
        return I_AC_peak, I_DC
    proc = signal.get("processed", {})
    I_DC = float(proc.get("offset", 0.0))
    pk = proc.get("peak")
    if pk is not None:
        I_AC_peak = abs(float(pk) - I_DC)
    else:
        I_AC_peak = abs(float(proc.get("peakToPeak", 0.0))) / 2.0
    return I_AC_peak, I_DC


def _scale_factor_from_mas(mas):
    """Axisymmetric solve uses cylindrical path length 2πr per turn.
    Real planar winding path is turn length. Scale P_cu by total ratio
    sum(turn_length) / sum(2πr_i). If turns span multiple radii the
    axisymmetric assumption itself is questionable — warn the caller."""
    turns = mas.get("magnetic", {}).get("coil", {}).get("turnsDescription", [])
    if not turns:
        return 1.0, False
    total_length = 0.0
    total_circ = 0.0
    radii = set()
    for t in turns:
        length = float(t.get("length", 0.0))
        r = abs(float(t.get("coordinates", [0.0, 0.0])[0]))
        if r <= 0 or length <= 0:
            continue
        total_length += length
        total_circ += 2.0 * math.pi * r
        radii.add(round(r, 6))
    if total_circ <= 0:
        return 1.0, False
    multi_radius = len(radii) > 1
    return total_length / total_circ, multi_radius


def _run_one(args):
    test_name, mas_path, freq, scale = args
    with open(mas_path) as f:
        mas = json.load(f)

    op = mas["inputs"]["operatingPoints"][0]
    exc = op["excitationsPerWinding"][0]
    exc["frequency"] = freq

    I_AC_peak, I_DC = _ac_dc_from_waveform(exc["current"])
    I_peak = I_AC_peak + I_DC
    data, time = _waveform_at_frequency(I_peak, freq)
    exc["current"]["waveform"]["data"] = data
    exc["current"]["waveform"]["time"] = time
    exc["current"]["processed"]["acEffectiveFrequency"] = freq
    exc["current"]["processed"]["effectiveFrequency"] = freq
    exc["current"]["processed"]["peak"] = I_peak
    exc["current"]["harmonics"] = {"amplitudes": [I_DC, I_peak], "frequencies": [0, freq]}

    with tempfile.NamedTemporaryFile(mode="w", suffix=".mas.json", delete=False) as tf:
        json.dump(mas, tf)
        tmp_path = tf.name

    work_dir = ROOT / "scratch" / "elmer" / f"{test_name}_{freq}"
    base_name = f"solve_{test_name}_{freq}"
    try:
        result = subprocess.run(
            [sys.executable, str(ROOT / "scripts" / "solve_full.py"), tmp_path,
             "--work-dir", str(work_dir), "--base-name", base_name],
            capture_output=True, text=True, timeout=600,
        )
        out = result.stdout + result.stderr
        m = re.search(r"P_cu \(winding\)\s+=\s+([0-9.eE+-]+)\s+[µμu]W", out)
        if not m:
            print(f"[{test_name} @ {freq}] FAILED to parse P_cu")
            print(out[-500:])
            return (test_name, freq, None)
        pcu_uw = float(m.group(1))
        pcu_w = pcu_uw * 1e-6 * scale
        print(f"[{test_name} @ {freq}] P_cu={pcu_w:.4f} W (scale={scale:.4f})")
        return (test_name, freq, pcu_w)
    except Exception as e:
        print(f"[{test_name} @ {freq}] EXCEPTION: {e}")
        return (test_name, freq, None)
    finally:
        Path(tmp_path).unlink(missing_ok=True)


def run_all():
    tasks = []
    for test in TEST_CASES:
        mas_path = DATA_DIR / test["file"]
        with open(mas_path) as f:
            mas = json.load(f)
        scale, multi_radius = _scale_factor_from_mas(mas)
        if multi_radius:
            print(f"WARNING: {test['name']} has turns at multiple radii; "
                  f"axisymmetric scaling with a single scalar is incorrect for "
                  f"proximity effects. Global scale={scale:.4f}")
        for freq in test["freqs"]:
            tasks.append((test["name"], mas_path, freq, scale))

    print(f"Running {len(tasks)} FEM solves with {min(8, len(tasks))} workers ...")
    with Pool(processes=min(8, len(tasks))) as pool:
        results = pool.map(_run_one, tasks)

    # Organize by test name
    results_by_test: dict[str, list[tuple[int, float | None]]] = {}
    for test_name, freq, pcu in results:
        results_by_test.setdefault(test_name, []).append((freq, pcu))

    OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_TSV, "w") as out:
        out.write("test_name\tfrequency_hz\tP_cu_W\n")
        for test in TEST_CASES:
            name = test["name"]
            for freq, pcu in sorted(results_by_test.get(name, [])):
                out.write(f"{name}\t{freq}\t{pcu if pcu is not None else 'NaN'}\n")
    print(f"\nResults written to {OUT_TSV}")
    return results_by_test


def _format_cpp_value(freq, pcu):
    if freq == int(freq):
        freq = int(freq)
    # Use enough precision to match MKF style
    return f"{{{freq}, {pcu:.5g}}}"


def update_cpp(results_by_test):
    text = CPP_PATH.read_text()

    for test in TEST_CASES:
        cpp_name = test.get("cpp_name", test["name"])
        pairs = sorted(results_by_test.get(test["name"], []))
        # Skip entries with None
        pairs = [(f, p) for f, p in pairs if p is not None]
        if not pairs:
            continue

        values_str = ", ".join(_format_cpp_value(f, p) for f, p in pairs)

        if cpp_name == "Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_No_Fringing_Interleaving":
            # Interleaving test uses expectedWindingLosses({...}) instead of runJsonBasedWindingLossesTest
            pattern = rf'(TEST_CASE\("{cpp_name}".*?expectedWindingLosses\()\s*\\{{.*?\\}}\s*\)'
            replacement = r'\1{' + values_str + r'})'
        else:
            # Find the {{...}} array inside the runJsonBasedWindingLossesTest call.
            # The original array uses {{ at start and }} at end; values_str already has
            # {freq, val} for each element, so we only need one extra { and } wrapper.
            pattern = rf'(TEST_CASE\("{cpp_name}".*?runJsonBasedWindingLossesTest\(\s*"[^"]+"\s*,\s*\d+\s*,)\s*\\{{\\{{.*?\\}}\\}}'
            replacement = r'\1 {' + values_str + r'}'

        new_text, count = re.subn(pattern, replacement, text, count=1, flags=re.DOTALL)
        if count == 1:
            text = new_text
            print(f"Updated {cpp_name} with {len(pairs)} values")
        else:
            print(f"WARNING: could not find pattern for {cpp_name}")

    CPP_PATH.write_text(text)
    print(f"Updated {CPP_PATH}")


def main():
    results = run_all()
    update_cpp(results)


if __name__ == "__main__":
    main()
