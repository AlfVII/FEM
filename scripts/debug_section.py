"""Render the 2D section faces directly, bypassing gmsh, to audit MVB's cut."""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Polygon as MplPoly
from matplotlib.collections import PatchCollection

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, "/home/alf/OpenMagnetics/MVB/src")

from fem_mas.mas_loader import load_mas
from fem_mas.geometry import build_tagged_solids
from fem_mas.section2d import section_solids_xy


def sample_wire_points(wire, n=200):
    pts = []
    for i in range(n + 1):
        p = wire.positionAt(i / n)
        pts.append((p.x, p.y))
    return pts


def main():
    mas = load_mas(ROOT / "tests" / "data" / "test_inductor.mas.json")
    tagged = build_tagged_solids(mas, include_bobbin=False)
    faces = section_solids_xy(tagged)

    fig, ax = plt.subplots(figsize=(8, 10))
    colors = {"core": "#c97", "turn": "#39c"}
    for tf in faces:
        outer = tf.face.outerWire()
        ext = sample_wire_points(outer, 400)
        ax.fill(*zip(*ext), color=colors.get(tf.role, "#888"),
                alpha=0.5, edgecolor="k", linewidth=1.0,
                label=f"{tf.role}_{tf.index}_s{tf.sub}")
        # Also draw any inner wires (holes)
        try:
            inners = tf.face.innerWires()
        except Exception:
            inners = []
        for iw in inners:
            pts = sample_wire_points(iw, 400)
            ax.fill(*zip(*pts), color="white", edgecolor="r", linewidth=1.0)
        bb = tf.face.BoundingBox()
        n_inner = len(inners) if inners else 0
        print(f"{tf.role}_{tf.index}_s{tf.sub}: area={tf.face.Area():.3e}"
              f" outerWire npts={len(ext)} innerWires={n_inner}"
              f" bbox x=[{bb.xmin:.4f},{bb.xmax:.4f}] y=[{bb.ymin:.4f},{bb.ymax:.4f}]")

    ax.set_aspect("equal")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.set_title("Raw MVB section faces at z=0 (before gmsh)")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper right", fontsize=8)
    out = ROOT / "scratch" / "debug_section.png"
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print("wrote", out)


if __name__ == "__main__":
    main()
