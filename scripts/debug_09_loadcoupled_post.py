import sys
from pathlib import Path

ROOT = Path("/home/alf/OpenMagnetics/FEM")
sys.path.insert(0, str(ROOT))

from fem_mas.postprocess import compute_results
from fem_mas.materials import resolve_core, resolve_wire
from fem_mas.mas_loader import load_mas, load_core_material, load_wire_material

# Load MAS to get material properties
mas = load_mas("/home/alf/OpenMagnetics/MAS/examples/09_planar_xfmr_er2510_3c94.json")
op = mas["inputs"]["operatingPoints"][0]
frequency = float(op["excitationsPerWinding"][0]["frequency"])
temperature = float(op["conditions"]["ambientTemperature"])

core_name = mas["magnetic"]["core"]["functionalDescription"]["material"]
if isinstance(core_name, dict):
    core_mat = core_name
else:
    core_mat = load_core_material(core_name)
core_props = resolve_core(core_mat, temperature, frequency)

wire_field = mas["magnetic"]["coil"]["functionalDescription"][0]["wire"]
wire_mat_name = None
if isinstance(wire_field, dict):
    wire_mat_name = wire_field.get("material")
    if not isinstance(wire_mat_name, str):
        strand = wire_field.get("strand") or {}
        wire_mat_name = strand.get("material") if isinstance(strand, dict) else None
wire_mat = load_wire_material(wire_mat_name) if isinstance(wire_mat_name, str) else None
wire_props = resolve_wire(wire_mat, temperature)

vtu_path = ROOT / "scratch" / "elmer" / "load_coupled" / "mesh" / "case_t0001.vtu"
mesh_dir = vtu_path.parent

from fem_mas.elmer_writer import parse_elmer_mesh_bodies
phys_to_body, _ = parse_elmer_mesh_bodies(mesh_dir)

# Need turn_polarity for compute_results
turn_windings = sorted({
    role.split("_")[1] for role in phys_to_body.keys() if role.startswith("turn_")
})
pri = turn_windings[0]
pri_pol = {r: (+1.0 if r.split("_")[1] == pri else 0.0) for r in phys_to_body if r.startswith("turn_")}

I_peak = float(op["excitationsPerWinding"][0]["current"]["processed"]["peakToPeak"]) / 2.0

results = compute_results(
    vtu_path=vtu_path,
    core_props=core_props,
    wire_props=wire_props,
    frequency=frequency,
    I_peak=I_peak,
    body_name_to_tag=phys_to_body,
    temperature=temperature,
    turn_polarity=pri_pol,
)

print(f"Load-coupled solve postprocess:")
print(f"  L_m = {results.L_m*1e9:.3f} nH")
print(f"  P_cu = {results.P_cu*1e6:.3f} µW")
print(f"  P_core_iGSE = {results.P_core_iGSE*1e6:.3f} µW")
print(f"  P_core_eddy = {results.P_core_eddy*1e6:.3f} µW")
print(f"  B_peak_core = {results.B_peak_core*1e3:.3f} mT")
