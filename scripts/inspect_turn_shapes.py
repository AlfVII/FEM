import sys
from pathlib import Path
import json

ROOT = Path("/home/alf/OpenMagnetics/FEM")
sys.path.insert(0, str(ROOT))
sys.path.insert(0, "/home/alf/OpenMagnetics/MVB/src")

from fem_mas.mas_loader import load_mas
from fem_mas.geometry import build_tagged_solids
from fem_mas.section2d import section_solids_xy
import math

# Check example 06 first
mas = load_mas("/home/alf/OpenMagnetics/MAS/examples/06_llc_xfmr_eq4128_3c97.json")
tagged = build_tagged_solids(mas, include_bobbin=False)
faces = section_solids_xy(tagged, axisymmetric=True)

# Wire info from MAS
wires = [fd.get("wire", "") for fd in mas["magnetic"]["coil"]["functionalDescription"]]
print("Example 06 - Wires in MAS:", wires)

# Check a few turn faces
for tf in faces:
    if tf.role != "turn":
        continue
    outer = tf.face.outerWire()
    # Count vertices in outer wire
    verts = list(outer.Vertices())
    bb = tf.face.BoundingBox()
    width = bb.xmax - bb.xmin
    height = bb.ymax - bb.ymin
    area = tf.face.Area()
    # Equivalent diameter if it were a circle
    eq_diam = 2.0 * math.sqrt(area / math.pi) * 1000  # mm
    print(f"Turn {tf.index} ({tf.winding}): area={area:.6e} m², bbox={width*1000:.3f}x{height*1000:.3f} mm, n_verts={len(verts)}, eq_diam={eq_diam:.3f} mm")
    if tf.index < 3 or (tf.index > 70 and tf.index < 75):
        # Print vertex coordinates for first few turns
        pts = [(v.X*1000, v.Y*1000) for v in verts]
        print(f"  vertices (mm): {pts}")
    if tf.index > 5 and tf.index < 70:
        continue
    if tf.index > 80:
        break

print("\n" + "="*60)

# Check example 01
mas = load_mas("/home/alf/OpenMagnetics/MAS/examples/01_simple_inductor_etd34_n87.json")
tagged = build_tagged_solids(mas, include_bobbin=False)
faces = section_solids_xy(tagged, axisymmetric=True)

wires = [fd.get("wire", "") for fd in mas["magnetic"]["coil"]["functionalDescription"]]
print("Example 01 - Wires in MAS:", wires)

for tf in faces:
    if tf.role != "turn":
        continue
    verts = list(tf.face.outerWire().Vertices())
    bb = tf.face.BoundingBox()
    width = bb.xmax - bb.xmin
    height = bb.ymax - bb.ymin
    area = tf.face.Area()
    eq_diam = 2.0 * math.sqrt(area / math.pi) * 1000
    print(f"Turn {tf.index}: area={area:.6e} m², bbox={width*1000:.3f}x{height*1000:.3f} mm, n_verts={len(verts)}, eq_diam={eq_diam:.3f} mm")
    if tf.index < 3:
        pts = [(v.X*1000, v.Y*1000) for v in verts]
        print(f"  vertices (mm): {pts}")
    if tf.index > 5:
        break
