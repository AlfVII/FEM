import sys
from pathlib import Path

import cadquery as cq

ROOT = Path("/home/alf/OpenMagnetics/FEM")
sys.path.insert(0, str(ROOT))
sys.path.insert(0, "/home/alf/OpenMagnetics/MVB/src")

from fem_mas.mas_loader import load_mas
from fem_mas.geometry import build_tagged_solids

mas = load_mas("/home/alf/OpenMagnetics/MAS/examples/09_planar_xfmr_er2510_3c94.json")
tagged = build_tagged_solids(mas, include_bobbin=False)

out_dir = ROOT / "scratch" / "planar_inspection"
out_dir.mkdir(parents=True, exist_ok=True)

# Export full 3D assembly as STEP
assembly = cq.Assembly()
colors = {"core": cq.Color("#c97"), "turn": cq.Color("#39c")}
for ts in tagged:
    color = colors.get(ts.role, cq.Color("#888"))
    assembly.add(ts.workplane.val(), name=f"{ts.role}_{ts.index}", color=color)

step_path = out_dir / "planar09_3d.step"
assembly.save(str(step_path))
print(f"Saved 3D STEP: {step_path}")
print(f"Total solids: {len(tagged)}")

# Print turn details
for i, ts in enumerate(tagged):
    if ts.role != "turn":
        continue
    val = ts.workplane.val()
    bb = val.BoundingBox()
    print(f"Turn {ts.index} ({ts.winding}): "
          f"x=[{bb.xmin*1000:.3f},{bb.xmax*1000:.3f}] "
          f"y=[{bb.ymin*1000:.3f},{bb.ymax*1000:.3f}] "
          f"z=[{bb.zmin*1000:.3f},{bb.zmax*1000:.3f}] "
          f"vol={val.Volume()*1e9:.3f} mm³")
    if i > 20:
        print("...")
        break

# Also inspect MAS coil info
coil = mas["magnetic"]["coil"]
print(f"\nCoil info:")
for fd in coil.get("functionalDescription", []):
    wire = fd.get("wire", {})
    print(f"  Winding {fd.get('name')}: turns={fd.get('numberTurns')}, parallels={fd.get('numberParallels')}")
    if isinstance(wire, dict):
        print(f"    wire type={wire.get('type')}, name={wire.get('name')}")
        print(f"    conductingWidth={wire.get('conductingWidth')}")
        print(f"    conductingHeight={wire.get('conductingHeight')}")
        print(f"    outerWidth={wire.get('outerWidth')}")
        print(f"    outerHeight={wire.get('outerHeight')}")

# Check first few turns description
turns = coil.get("turnsDescription", [])
print(f"\nFirst 5 turns:")
for t in turns[:5]:
    print(f"  winding={t.get('winding')}, parallel={t.get('parallel')}")
    dims = t.get('dimensions', {})
    print(f"    dimensions: {dims}")
