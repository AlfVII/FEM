import sys
from pathlib import Path

ROOT = Path("/home/alf/OpenMagnetics/FEM")
sys.path.insert(0, str(ROOT))
sys.path.insert(0, "/home/alf/OpenMagnetics/MVB/src")

from fem_mas.mas_loader import load_mas
from fem_mas.geometry import build_tagged_solids
from fem_mas.section2d import section_solids_xy
from fem_mas.meshing import build_mesh
import cadquery as cq

mas = load_mas("/home/alf/OpenMagnetics/MAS/examples/09_planar_xfmr_er2510_3c94.json")
tagged = build_tagged_solids(mas, include_bobbin=False)
faces = section_solids_xy(tagged, axisymmetric=True)

out_dir = ROOT / "scratch" / "planar_inspection"
out_dir.mkdir(parents=True, exist_ok=True)

# Print section face details
print(f"Total section faces: {len(faces)}")
for tf in faces[:20]:
    bb = tf.face.BoundingBox()
    print(f"Face {tf.role}_{tf.index} ({tf.winding}): "
          f"r=[{bb.xmin*1000:.3f},{bb.xmax*1000:.3f}] "
          f"z=[{bb.ymin*1000:.3f},{bb.ymax*1000:.3f}] "
          f"area={tf.face.Area()*1e6:.3f} mm²")

# Build mesh and save PNG
op = mas["inputs"]["operatingPoints"][0]
frequency = float(op["excitationsPerWinding"][0]["frequency"])
temperature = float(op["conditions"]["ambientTemperature"])

wire_field = mas["magnetic"]["coil"]["functionalDescription"][0]["wire"]
wire_mat_name = None
if isinstance(wire_field, dict):
    wire_mat_name = wire_field.get("material")
    if not isinstance(wire_mat_name, str):
        strand = wire_field.get("strand") or {}
        wire_mat_name = strand.get("material") if isinstance(strand, dict) else None

from fem_mas.materials import resolve_wire
from fem_mas.mas_loader import load_wire_material
wire_mat = load_wire_material(wire_mat_name) if isinstance(wire_mat_name, str) else None
wire_props = resolve_wire(wire_mat, temperature)

mesh_diag = build_mesh(
    tagged_faces=faces,
    frequency=frequency,
    wire_sigma=wire_props.sigma,
    output_dir=out_dir,
    base_name="planar09_mesh",
)

print(f"\nMesh saved: {mesh_diag.msh_path}")
print(f"PNG saved: {mesh_diag.png_path}")

# Export 2D section to STEP
all_faces = cq.Workplane("XY")
for tf in faces:
    all_faces = all_faces.add(tf.face)
cq.exporters.export(all_faces, str(out_dir / "planar09_section.step"))
print(f"Section STEP saved: {out_dir / 'planar09_section.step'}")
