import sys
from pathlib import Path
import shutil

ROOT = Path("/home/alf/OpenMagnetics/FEM")
sys.path.insert(0, str(ROOT))
sys.path.insert(0, "/home/alf/OpenMagnetics/MVB/src")

from fem_mas.mas_loader import load_mas, load_wire_material
from fem_mas.geometry import build_tagged_solids
from fem_mas.section2d import section_solids_xy
from fem_mas.meshing import build_mesh
from fem_mas.materials import resolve_core, resolve_wire
from fem_mas.run_elmer import build_and_run

mas_path = Path("/home/alf/OpenMagnetics/MAS/examples/01_simple_inductor_etd34_n87.json")
mas = load_mas(mas_path)

tagged = build_tagged_solids(mas, include_bobbin=False)
faces = section_solids_xy(tagged, axisymmetric=True)

# Override frequency to 1 Hz
op = mas["inputs"]["operatingPoints"][0]
frequency = 1.0  # Hz instead of 100 kHz
temperature = float(op["conditions"]["ambientTemperature"])

wire_field = mas["magnetic"]["coil"]["functionalDescription"][0]["wire"]
wire_mat_name = None
if isinstance(wire_field, dict):
    wire_mat_name = wire_field.get("material")
    if not isinstance(wire_mat_name, str):
        strand = wire_field.get("strand") or {}
        wire_mat_name = strand.get("material") if isinstance(strand, dict) else None
wire_mat = load_wire_material(wire_mat_name) if isinstance(wire_mat_name, str) else None
wire_props = resolve_wire(wire_mat, temperature)

core_name = mas["magnetic"]["core"]["functionalDescription"]["material"]
core_props = resolve_core(core_name, temperature, frequency)

mesh_diag = build_mesh(
    tagged_faces=faces,
    frequency=frequency,
    wire_sigma=wire_props.sigma,
    output_dir=ROOT / "scratch" / "dc_test",
    base_name="dc_test",
)

# Compute turn areas and depth
turn_area_by_role = {}
for tf in faces:
    if tf.role == "turn":
        role = f"turn_{tf.winding}_{tf.index}_plus"
        turn_area_by_role[role] = tf.face.Area()

# Depth
zs = [f.face.BoundingBox().zmin for f in faces] + [f.face.BoundingBox().zmax for f in faces]
component_depth = max(zs) - min(zs)

# Current: use the same I_peak as original
I_peak = float(op["excitationsPerWinding"][0]["current"]["processed"]["peakToPeak"]) / 2.0

work_dir = ROOT / "scratch" / "dc_test" / "elmer"
if work_dir.exists():
    shutil.rmtree(work_dir)

results = build_and_run(
    mesh_diag=mesh_diag,
    core_props=core_props,
    wire_props=wire_props,
    frequency=frequency,
    I_peak=I_peak,
    turn_area_by_role=turn_area_by_role,
    component_depth=component_depth,
    work_dir=work_dir,
    temperature=temperature,
)

print(f"1 Hz test for example 01:")
print(f"  I_peak = {I_peak:.3f} A")
print(f"  L_m = {results.L_m*1e9:.3f} nH")
print(f"  P_cu = {results.P_cu*1e6:.3f} µW")
print(f"  P_core = {results.P_core_iGSE*1e6:.3f} µW")
print(f"  Expected DC (from geometry) ≈ 777000 µW")
