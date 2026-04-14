"""Plot the 1-turn mesh zoomed onto a single conductor using meshio + matplotlib."""
import sys
from pathlib import Path
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import meshio

ROOT = Path(__file__).resolve().parent.parent
msh = meshio.read(ROOT / "scratch" / "milestone.msh")

# gmsh physical groups are in field_data: {name: [phys_tag, dim]}
pg = msh.field_data
# Concatenate all triangle blocks and their physical tags in the same order.
import numpy as np
tri_blocks = [cb.data for cb in msh.cells if cb.type == "triangle"]
tri_cells = np.concatenate(tri_blocks)
tag_blocks = msh.cell_data_dict["gmsh:physical"]["triangle"]
if isinstance(tag_blocks, list):
    tri_tags = np.concatenate(tag_blocks)
else:
    tri_tags = np.concatenate([tag_blocks])

# Find a physical tag whose name starts with turn_
turn_tag = None
for name, (tag, dim) in pg.items():
    if name.startswith("turn_") and dim == 2:
        turn_tag = tag
        turn_name = name
        break

points = msh.points[:, :2]
mask = tri_tags == turn_tag
turn_tris = tri_cells[mask]
print(f"turn physical name: {turn_name}  triangles: {len(turn_tris)}")

# Pick first triangle's centroid to locate one of the two conductor crossings
c = points[turn_tris[0]].mean(axis=0)
half = 0.0012  # 1.2mm box around the center

fig, ax = plt.subplots(figsize=(7, 7))
# Plot full mesh lightly
all_tris = tri_cells
ax.triplot(mtri.Triangulation(points[:, 0], points[:, 1], all_tris),
           color="#ccc", lw=0.3)
# Plot conductor triangles highlighted
ax.triplot(mtri.Triangulation(points[:, 0], points[:, 1], turn_tris),
           color="#c33", lw=0.6)
ax.set_xlim(c[0] - half, c[0] + half)
ax.set_ylim(c[1] - half, c[1] + half)
ax.set_aspect("equal")
ax.set_title(f"Zoom into conductor ({turn_name}): {len(turn_tris)} triangles total in both crossings")
out = ROOT / "scratch" / "zoom_conductor.png"
fig.savefig(out, dpi=140, bbox_inches="tight")
print("wrote", out)
