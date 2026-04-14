"""Minimal test: run the circuit-coupled solve end-to-end on the 2w×2T MAS."""
import json
import math
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, "/home/alf/OpenMagnetics/MVB/src")

from fem_mas.mas_loader import load_mas, load_core_material, load_wire_material
from fem_mas.geometry import build_tagged_solids
from fem_mas.section2d import section_solids_xy
from fem_mas.meshing import build_mesh
from fem_mas.materials import resolve_core, resolve_wire
from fem_mas.elmer_writer import (
    convert_gmsh_to_elmer,
    parse_elmer_mesh_bodies,
    run_elmer,
)
from fem_mas.elmer_circuit import write_circuit_definitions, write_circuit_sif


def main() -> None:
    mas_path = ROOT / "tests" / "data" / "test_inductor.mas.json"
    mas = load_mas(mas_path)
    op = mas["inputs"]["operatingPoints"][0]
    exc = op["excitationsPerWinding"]
    freq = float(exc[0]["frequency"])
    T = float(op["conditions"]["ambientTemperature"])

    cm_field = mas["magnetic"]["core"]["functionalDescription"]["material"]
    core_mat = cm_field if isinstance(cm_field, dict) else load_core_material(cm_field)
    core = resolve_core(core_mat, T, freq)
    wire_field = mas["magnetic"]["coil"]["functionalDescription"][0]["wire"]
    wire_mat = wire_field["material"] if isinstance(wire_field, dict) else wire_field
    if isinstance(wire_mat, str):
        wire_mat = load_wire_material(wire_mat)
    wire = resolve_wire(wire_mat, T)

    # Peak I and V from waveforms
    def peak(sig):
        wf = sig.get("waveform")
        if wf:
            return max(abs(v) for v in wf["data"])
        return 0.0
    I_pri = peak(exc[0]["current"])
    V_sec = peak(exc[1]["voltage"])
    I_sec = peak(exc[1]["current"])
    # Effective load on secondary: |V_sec| / |I_sec| (the MAS operating point tells
    # us both — the resistor that gives that ratio is what the load actually is).
    R_load = V_sec / I_sec if I_sec > 0 else 1e6
    print(f"[mas] I_pri_peak={I_pri}, V_sec_peak={V_sec}, I_sec_peak={I_sec}")
    print(f"[mas] R_load = {R_load:.4e} Ω")
    print(f"[mas] frequency={freq} Hz")

    # Build mesh
    tagged = build_tagged_solids(mas, include_bobbin=False)
    faces = section_solids_xy(tagged)
    diag = build_mesh(
        tagged_faces=faces,
        frequency=freq,
        wire_sigma=wire.sigma,
        output_dir=ROOT / "scratch",
        base_name="circuit",
    )

    work = ROOT / "scratch" / "circuit_elmer"
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    mesh_dir = convert_gmsh_to_elmer(diag.msh_path, work)
    phys_bodies, phys_bnd = parse_elmer_mesh_bodies(mesh_dir)
    physical_to_body = {name: [bid] for name, bid in phys_bodies.items()}

    # Compute per-winding total conductor cross-sectional area from the
    # TaggedFaces (axisymmetric half-plane, so this is the physical cross-section).
    pri_area = sum(tf.face.Area() for tf in faces if tf.role == "turn" and tf.winding == "Primary")
    sec_area = sum(tf.face.Area() for tf in faces if tf.role == "turn" and tf.winding == "Secondary")
    print(f"[areas] primary={pri_area:.3e} m², secondary={sec_area:.3e} m²")

    # Write definitions and SIF
    defs_path = work / "circuits.definitions"
    write_circuit_definitions(defs_path)
    sif_path = work / "case.sif"
    body_ids = write_circuit_sif(
        sif_path=sif_path,
        definitions_path=defs_path,
        physical_to_body=physical_to_body,
        core_props=core,
        wire_props=wire,
        frequency=freq,
        I_primary_peak=I_pri,
        R_load=R_load,
        primary_winding="Primary",
        secondary_winding="Secondary",
        primary_area=pri_area,
        secondary_area=sec_area,
    )
    print("body_ids:", body_ids)

    stdout = run_elmer(work)
    # Summarise interesting lines from stdout
    for line in stdout.splitlines():
        if any(k in line for k in (
            "i_component",
            "v_component",
            "i_source",
            "v_source",
            "Tot.",
            "Energy",
            "Norm",
            "Circuit",
        )):
            print(line)


if __name__ == "__main__":
    main()
