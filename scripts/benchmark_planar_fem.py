"""Batch-run planar winding-loss benchmarks in Cartesian 2D and write a TSV report."""
import copy
import json
import math
import os
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, "/home/alf/OpenMagnetics/MVB/src")

from PyOpenMagnetics import PyOpenMagnetics as PyOM
from fem_mas.mas_loader import load_mas, load_core_material, load_wire_material, is_planar
from fem_mas.geometry import build_tagged_solids
from fem_mas.section2d import section_solids_xy
from fem_mas.meshing import build_mesh
from fem_mas.materials import resolve_core, resolve_wire
from fem_mas.run_elmer import build_and_run


TEST_CASES = [
    {
        # Planar-ER (round center column, ER 28/6.5/21) — 1 turn 5 mm × 0.5 mm
        # foil on an ungapped core, 500 A peak sinusoidal. Natural axisymmetric
        # geometry — used to validate the axi path end-to-end.
        "name": "One_Turn_ER_No_Fringing",
        "file": "Test_Winding_Losses_One_Turn_Planar_Sinusoidal_No_Fringing.json",
        "freqs": [1, 10000, 20000, 30000, 40000, 50000, 60000, 70000, 80000, 90000,
                  100000, 200000, 300000, 400000, 500000, 600000, 700000, 800000, 900000, 1000000],
        "temp": 22,
    },
    {
        "name": "One_Turn_Fringing",
        "file": "Test_Winding_Losses_One_Turn_Planar_Sinusoidal_Fringing.json",
        "freqs": [1, 10000, 20000, 30000, 40000, 50000, 60000, 70000, 80000, 90000,
                  100000, 200000, 300000, 400000, 500000, 600000, 700000, 800000, 900000, 1000000, 1500000],
        "temp": 22,
    },
    {
        "name": "Sixteen_Turns_No_Fringing",
        "file": "Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_No_Fringing.json",
        "freqs": [1, 10000, 20000, 30000, 40000, 50000, 60000, 70000, 80000, 90000,
                  100000, 200000, 300000, 400000, 500000, 600000, 700000, 800000, 900000, 1000000],
        "temp": 22,
    },
    {
        "name": "Sixteen_Turns_Fringing_Close",
        "file": "Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_Fringing_Close.json",
        "freqs": [1, 10000, 20000, 30000, 40000, 50000, 60000, 70000, 80000, 90000,
                  100000, 200000, 300000, 400000, 500000, 600000, 700000, 800000, 900000, 1000000],
        "temp": 100,
    },
    {
        "name": "Sixteen_Turns_Fringing_Far",
        "file": "Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_Fringing_Far.json",
        "freqs": [1, 10000, 20000, 30000, 40000, 50000, 60000, 70000, 80000, 90000,
                  100000, 200000, 300000, 400000, 500000, 600000, 700000, 800000, 900000, 1000000],
        "temp": 100,
    },
    {
        "name": "Sixteen_Turns_Interleaving",
        "file": "Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_No_Fringing_Interleaving.json",
        "freqs": [1, 10000, 20000, 30000, 40000, 50000, 60000, 70000, 80000, 90000,
                  100000, 200000, 300000, 400000, 500000, 600000, 700000, 800000, 900000, 1000000],
        "temp": 100,
    },
]

DATA_DIR = Path("/home/alf/OpenMagnetics/MKF/tests/testData")
OUT_TSV = ROOT / "scratch" / "planar_fem_results.tsv"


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


def _waveform_at_frequency(peak, frequency, n_samples=128):
    """Reconstruct a sinusoidal waveform data/time arrays."""
    period = 1.0 / frequency if frequency > 0 else 1.0
    data = [peak * math.sin(2 * math.pi * i / n_samples) for i in range(n_samples)]
    time = [i * period / n_samples for i in range(n_samples)]
    return data, time


def run_case(test):
    mas_path = DATA_DIR / test["file"]
    with open(mas_path) as f:
        raw_mas = json.load(f)

    # Cartesian 2D component_depth: in Elmer the 2D section is extruded by this
    # length. For a racetrack-shaped planar turn (MVB builds the spiral as two
    # straight bars joined by end-caps), the two bar cross-sections appear in
    # the XY section at ±x, each of length ≈ loop_perimeter/2. So the correct
    # extrusion depth is HALF the MAS turn length — which also equals the z-span
    # of the turn's 3D bounding box. Using the full perimeter would double every
    # conductor's volume and inflate both R_DC and AC-eddy losses by 2×.
    # We compute it from the 3D solid bbox below (after build_tagged_solids).
    turns = raw_mas.get("magnetic", {}).get("coil", {}).get("turnsDescription", [])

    results = []
    for freq in test["freqs"]:
        mas = copy.deepcopy(raw_mas)
        op = mas["inputs"]["operatingPoints"][0]
        exc = op["excitationsPerWinding"][0]
        exc["frequency"] = freq

        # Rebuild sinusoidal current waveform at this frequency
        I_AC_peak, I_DC = _ac_dc_from_waveform(exc["current"])
        I_peak = I_AC_peak + I_DC  # total peak for waveform reconstruction
        data, time = _waveform_at_frequency(I_peak, freq)
        exc["current"]["waveform"]["data"] = data
        exc["current"]["waveform"]["time"] = time
        exc["current"]["processed"]["acEffectiveFrequency"] = freq
        exc["current"]["processed"]["effectiveFrequency"] = freq
        exc["current"]["processed"]["peak"] = I_peak
        # Update harmonics
        exc["current"]["harmonics"] = {"amplitudes": [I_DC, I_peak], "frequencies": [0, freq]}

        # Write temporary MAS
        with tempfile.NamedTemporaryFile(mode="w", suffix=".mas.json", delete=False) as tf:
            json.dump(mas, tf)
            tmp_path = Path(tf.name)

        try:
            loaded = load_mas(tmp_path)
            op_loaded = loaded["inputs"]["operatingPoints"][0]
            exc_loaded = op_loaded["excitationsPerWinding"][0]
            temperature = float(op_loaded["conditions"]["ambientTemperature"])
            I_AC_peak2, I_DC2 = _ac_dc_from_waveform(exc_loaded["current"])
            I_peak2 = I_AC_peak2

            # Materials
            core_name = loaded["magnetic"]["core"]["functionalDescription"]["material"]
            core_mat = core_name if isinstance(core_name, dict) else load_core_material(core_name)
            core_props = resolve_core(core_mat, temperature, freq)

            # Residual-gap correction
            _gaps = loaded["magnetic"]["core"]["functionalDescription"].get("gapping", [])
            if _gaps:
                _mag_gapped = loaded["magnetic"]
                _mag_ungapped = copy.deepcopy(_mag_gapped)
                _mag_ungapped["core"]["functionalDescription"]["gapping"] = []
                try:
                    _L_gapped = float(
                        PyOM.calculate_inductance_from_number_turns_and_gapping(
                            _mag_gapped["core"], _mag_gapped["coil"], op_loaded, {}
                        )
                    )
                    _L_ungapped = float(
                        PyOM.calculate_inductance_from_number_turns_and_gapping(
                            _mag_ungapped["core"], _mag_ungapped["coil"], op_loaded, {}
                        )
                    )
                    if _L_ungapped > 0:
                        _gap_factor = _L_gapped / _L_ungapped
                        if 0.01 < _gap_factor < 1.0:
                            core_props.mu_r_initial *= _gap_factor
                except Exception:
                    pass

            wire_field = loaded["magnetic"]["coil"]["functionalDescription"][0]["wire"]
            wire_mat_name = wire_field.get("material")
            if not isinstance(wire_mat_name, str):
                strand = wire_field.get("strand") or {}
                wire_mat_name = strand.get("material") if isinstance(strand, dict) else None
            wire_mat = load_wire_material(wire_mat_name) if isinstance(wire_mat_name, str) else None
            wire_props = resolve_wire(wire_mat, temperature)

            # Decide coordinate system from core geometry:
            #   - round center column (planar ER, ETD, PQ, …) → axisymmetric (RZ)
            #     Each turn is a true annulus around the post; Cartesian would
            #     otherwise break it into a ±x racetrack and trigger a rank-
            #     deficient ZMUMPS circuit matrix on multi-turn designs.
            #   - rectangular center column (planar E) → Cartesian 2D (racetrack).
            _cols = (loaded["magnetic"]["core"].get("processedDescription") or {}).get("columns") or []
            _center_col = next((c for c in _cols if c.get("type") == "central"), None)
            _col_shape = (_center_col or {}).get("shape", "").lower()
            axi = _col_shape == "round"
            coord_sys = "Axi Symmetric" if axi else "Cartesian"

            # Geometry
            tagged = build_tagged_solids(loaded, include_bobbin=False)
            if axi:
                # Axisymmetric: component_depth irrelevant — revolved by 2πr.
                component_depth = 1.0
                print(f"  [coord] Axi Symmetric (round center column)")
            else:
                # Cartesian 2D component_depth = turn 3D bbox z-span (half
                # perimeter). Using full perimeter would double every
                # conductor's volume and inflate both R_DC and AC losses 2×.
                _z_lo, _z_hi = float("inf"), float("-inf")
                for _ts in tagged:
                    if _ts.role != "turn":
                        continue
                    _b = _ts.workplane.val().BoundingBox()
                    _z_lo = min(_z_lo, _b.zmin)
                    _z_hi = max(_z_hi, _b.zmax)
                component_depth = (_z_hi - _z_lo) if _z_hi > _z_lo else 0.0
                if component_depth <= 0:
                    _Lmean = sum(t.get("length", 0.0) for t in turns) / max(len(turns), 1)
                    component_depth = 0.5 * _Lmean
                print(f"  [coord] Cartesian  component_depth = {component_depth*1000:.2f} mm")
            faces = section_solids_xy(tagged, axisymmetric=axi)

            gap_refinements = []
            core_fd = loaded["magnetic"]["core"]["functionalDescription"]
            for gap in core_fd.get("gapping", []):
                coords = gap.get("coordinates")
                g_len = gap.get("length")
                if coords is not None and g_len is not None:
                    gap_refinements.append((abs(float(coords[0])), float(coords[1]), float(g_len)))

            mesh_diag = build_mesh(
                tagged_faces=faces,
                frequency=freq,
                wire_sigma=wire_props.sigma,
                output_dir=ROOT / "scratch",
                base_name=f"solve_{test['name']}_{freq}",
                gap_refinements=gap_refinements,
                axisymmetric=axi,
            )

            winding_names = [w["name"] for w in loaded["magnetic"]["coil"]["functionalDescription"]]
            n_parallels_by_winding = {
                w["name"]: int(w.get("numberParallels", 1))
                for w in loaded["magnetic"]["coil"]["functionalDescription"]
            }
            winding_polarity = {name: (+1.0 if i == 0 else -1.0) for i, name in enumerate(winding_names)}

            turn_area_by_role = {}
            turn_polarity_by_role = {}
            turn_n_parallels_by_role = {}
            for tf in faces:
                if tf.role != "turn":
                    continue
                if axi:
                    # Axisymmetric: each turn is a single annulus face (x >= 0).
                    key = f"turn_{tf.winding or 'w'}_{tf.index}_plus"
                else:
                    # Cartesian: racetrack gives TWO sub-faces at ±x. Split into
                    # _plus / _minus so run_elmer drives +I on one side and −I
                    # on the other, matching the physical current loop.
                    _bb = tf.face.BoundingBox()
                    _cx = 0.5 * (_bb.xmin + _bb.xmax)
                    _suffix = "plus" if _cx >= 0 else "minus"
                    key = f"turn_{tf.winding or 'w'}_{tf.index}_{_suffix}"
                turn_area_by_role[key] = turn_area_by_role.get(key, 0.0) + tf.face.Area()
                turn_polarity_by_role[key] = winding_polarity.get(tf.winding or "", 1.0)
                turn_n_parallels_by_role[key] = n_parallels_by_winding.get(tf.winding or "", 1)

            work_dir = ROOT / "scratch" / "elmer" / f"{test['name']}_{freq}"
            elmer_res = build_and_run(
                mesh_diag=mesh_diag,
                core_props=core_props,
                wire_props=wire_props,
                frequency=freq,
                I_peak=I_peak2,
                turn_area_by_role=turn_area_by_role,
                turn_polarity_by_role=turn_polarity_by_role,
                turn_n_parallels_by_role=turn_n_parallels_by_role,
                component_depth=component_depth,
                work_dir=work_dir,
                temperature=temperature,
                coordinate_system=coord_sys,
                is_toroidal=False,
            )

            # With massive-conductor (CircuitsAndDynamics) formulation, Elmer
            # resolves the full current distribution inside each conductor
            # (DC + skin + proximity) and reports the total Joule loss. Do not
            # add R_DC analytically — it's already included in elmer.P_cu.
            # (If FEM_FORCE_STRANDED=1 is set to work around a singular circuit
            # matrix, the low-f limit will be wrong and I²R_DC must be added
            # externally — we do that below for completeness.)
            from collections import defaultdict
            _loop_R = defaultdict(float)
            _loop_npar = {}
            for tf in faces:
                if tf.role != "turn":
                    continue
                _A = tf.face.Area()
                if _A <= 0:
                    continue
                _key = (tf.winding or "", tf.index)
                if axi:
                    # Axi: one annulus face per turn. R = ρ·(2π·r_c)/A_face.
                    _bb = tf.face.BoundingBox()
                    _r_c = 0.5 * (_bb.xmin + _bb.xmax)
                    _loop_R[_key] = (1.0 / wire_props.sigma) * (2.0 * math.pi * _r_c) / _A
                else:
                    # Cartesian racetrack: 2 faces (±x), each half-perimeter
                    # long, in series. Sum per-face ρ·component_depth/A.
                    _loop_R[_key] += (1.0 / wire_props.sigma) * component_depth / _A
                _loop_npar[_key] = n_parallels_by_winding.get(tf.winding or "", 1)
            R_DC_total = 0.0
            for _k, _Rloop in _loop_R.items():
                R_DC_total += _Rloop / max(_loop_npar[_k], 1)
            I_rms = I_peak2 / math.sqrt(2)
            P_DC = I_rms * I_rms * R_DC_total
            _force_stranded = os.environ.get("FEM_FORCE_STRANDED") == "1"
            P_cu_total = (P_DC + elmer_res.P_cu) if _force_stranded else elmer_res.P_cu

            print(f"  f={freq:>10} Hz  P_DC_ref={P_DC:>8.3f} W  "
                  f"P_elmer={elmer_res.P_cu:>12.3f} W  "
                  f"P_total={P_cu_total:>12.3f} W  "
                  f"L_m={elmer_res.L_m*1e6:.3f} µH")
            results.append((freq, P_cu_total))
        finally:
            tmp_path.unlink(missing_ok=True)
    return results


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--append", action="store_true",
                    help="Append to OUT_TSV instead of overwriting (resume)")
    ap.add_argument("--only", default=None,
                    help="Comma-separated subset of test names to run")
    args = ap.parse_args()

    OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    done = set()
    if args.append and OUT_TSV.exists():
        for ln in OUT_TSV.read_text().splitlines()[1:]:
            parts = ln.split("\t")
            if parts:
                done.add(parts[0])
        print(f"Already have data for: {sorted(done)}")
    mode = "a" if args.append else "w"
    with open(OUT_TSV, mode) as out:
        if mode == "w":
            out.write("test_name\tfrequency_hz\tP_cu_W\n")
        only = {x.strip() for x in args.only.split(",")} if args.only else None
        for test in TEST_CASES:
            if only and test["name"] not in only:
                continue
            if args.append and test["name"] in done:
                print(f"Skipping {test['name']} (already done)")
                continue
            print(f"\n======== {test['name']} ========")
            try:
                res = run_case(test)
                for freq, pcu in res:
                    out.write(f"{test['name']}\t{freq}\t{pcu:.6f}\n")
                out.flush()
            except Exception as e:
                print(f"  FAILED {test['name']}: {type(e).__name__}: {e}")
                out.write(f"# {test['name']} FAILED: {type(e).__name__}: {e}\n")
                out.flush()
    print(f"\nDone. Results written to {OUT_TSV}")


if __name__ == "__main__":
    main()
