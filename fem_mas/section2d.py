"""Cut each 3D tagged solid with the XY plane (z=0) and return 2D faces."""
from __future__ import annotations
import math
from dataclasses import dataclass
from typing import Any
import sys

sys.path.insert(0, "/home/alf/OpenMagnetics/MVB/src")
import cadquery as cq

from .geometry import TaggedSolid


@dataclass
class TaggedFace:
    role: str
    index: int
    winding: str | None
    sub: int        # sub-face index (0, 1, ...) for solids whose section is disconnected
    face: Any       # cq.Face
    # Multiplicity: number of physical MAS turns represented by this face.
    # For the XY path this is always 1; for the RZ axisymmetric path it equals
    # the count of MAS turns that collapse to a common (r, z, winding) ring.
    # Postprocess scales flux-linkage and polarity by this factor.
    multiplicity: int = 1


def _clip_face_half_plane(face: cq.Face, half_size: float = 1.0) -> list[cq.Face]:
    """Intersect a planar z=0 face with the half-plane {x ≥ 0}, in-plane."""
    L = half_size
    # Build a rectangular planar face on z=0 covering {0 ≤ x ≤ L, -L ≤ y ≤ L}
    from OCP.BRepBuilderAPI import (
        BRepBuilderAPI_MakeEdge,
        BRepBuilderAPI_MakeWire,
        BRepBuilderAPI_MakeFace,
    )
    from OCP.gp import gp_Pnt
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Common
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopAbs import TopAbs_FACE
    from OCP.TopoDS import TopoDS

    p = [gp_Pnt(0, -L, 0), gp_Pnt(L, -L, 0), gp_Pnt(L, L, 0), gp_Pnt(0, L, 0)]
    edges = [
        BRepBuilderAPI_MakeEdge(p[i], p[(i + 1) % 4]).Edge()
        for i in range(4)
    ]
    wire_b = BRepBuilderAPI_MakeWire()
    for e in edges:
        wire_b.Add(e)
    clip_face = BRepBuilderAPI_MakeFace(wire_b.Wire(), True).Face()

    common = BRepAlgoAPI_Common(face.wrapped, clip_face)
    common.Build()
    if not common.IsDone():
        return []
    shape = common.Shape()
    faces: list[cq.Face] = []
    exp = TopExp_Explorer(shape, TopAbs_FACE)
    while exp.More():
        faces.append(cq.Face(TopoDS.Face_s(exp.Current())))
        exp.Next()
    return faces


def _shrink_face_about_centroid(face: cq.Face, scale: float) -> cq.Face:
    """Scale a planar face about its centroid by `scale` (< 1 shrinks)."""
    from OCP.gp import gp_Trsf, gp_Pnt
    from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
    from OCP.TopoDS import TopoDS
    bb = face.BoundingBox()
    cx = 0.5 * (bb.xmin + bb.xmax)
    cy = 0.5 * (bb.ymin + bb.ymax)
    cz = 0.5 * (bb.zmin + bb.zmax)
    t = gp_Trsf()
    t.SetScale(gp_Pnt(cx, cy, cz), scale)
    xform = BRepBuilderAPI_Transform(face.wrapped, t, True)
    return cq.Face(TopoDS.Face_s(xform.Shape()))


def section_solids_xy(solids: list[TaggedSolid], axisymmetric: bool = True,
                      turn_shrink: float = 0.98) -> list[TaggedFace]:
    """Section 3D solids to 2D faces. Turn faces are shrunk slightly
    (default 2%) about their own centroid to create geometric clearance
    between wires that would otherwise touch in multilayer windings —
    OCC fragment merges near-touching bodies. Current density is recomputed
    from the shrunk area so total imposed current is preserved."""
    out: list[TaggedFace] = []
    for ts in solids:
        val = ts.workplane.val()
        # MVB sometimes returns a generic cq.Shape wrapper rather than a Solid/Compound.
        # CadQuery's findSolid() only recognizes Solid and Compound, so we must unwrap.
        if isinstance(val, (cq.Solid, cq.Compound)):
            wp_sec = cq.Workplane("XY").add(val).section(0)
        elif isinstance(val, cq.Shape):
            inner_solids = val.Solids()
            if not inner_solids:
                continue
            wp_sec = cq.Workplane("XY").add(inner_solids).section(0)
        else:
            wp_sec = cq.Workplane("XY").add(val).section(0)
        faces: list[cq.Face] = []
        for obj in wp_sec.vals():
            if isinstance(obj, cq.Compound):
                faces.extend(obj.Faces())
            elif isinstance(obj, cq.Face):
                faces.append(obj)
            else:
                faces.extend(cq.Shape(obj.wrapped).Faces())
        if axisymmetric:
            clipped: list[cq.Face] = []
            for f in faces:
                clipped.extend(_clip_face_half_plane(f))
            faces = clipped
        for j, f in enumerate(faces):
            if ts.role == "turn" and 0 < turn_shrink < 1:
                try:
                    f = _shrink_face_about_centroid(f, turn_shrink)
                except Exception:
                    pass
            out.append(TaggedFace(ts.role, ts.index, ts.winding, j, f))
    return out


def _clip_face_x_nonneg(face: cq.Face, half_size: float = 1.0) -> list[cq.Face]:
    """Intersect an XZ-plane face with the half-plane {x ≥ 0}.
    Used by the RZ toroid section path so the core annulus is clipped to one
    radial half before it's rotated into the mesh plane.
    """
    from OCP.BRepBuilderAPI import (
        BRepBuilderAPI_MakeEdge,
        BRepBuilderAPI_MakeWire,
        BRepBuilderAPI_MakeFace,
    )
    from OCP.gp import gp_Pnt
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Common
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopAbs import TopAbs_FACE
    from OCP.TopoDS import TopoDS

    L = half_size
    p = [gp_Pnt(0, 0, -L), gp_Pnt(L, 0, -L), gp_Pnt(L, 0, L), gp_Pnt(0, 0, L)]
    edges = [BRepBuilderAPI_MakeEdge(p[i], p[(i + 1) % 4]).Edge() for i in range(4)]
    wire_b = BRepBuilderAPI_MakeWire()
    for e in edges:
        wire_b.Add(e)
    clip_face = BRepBuilderAPI_MakeFace(wire_b.Wire(), True).Face()
    common = BRepAlgoAPI_Common(face.wrapped, clip_face)
    common.Build()
    if not common.IsDone():
        return []
    shape = common.Shape()
    faces: list[cq.Face] = []
    exp = TopExp_Explorer(shape, TopAbs_FACE)
    while exp.More():
        faces.append(cq.Face(TopoDS.Face_s(exp.Current())))
        exp.Next()
    return faces


def _rotate_xz_to_xy(face: cq.Face) -> cq.Face:
    """Rotate an XZ-plane face (y=0) around the X axis by -90° so it lies on z=0.
    Downstream meshing/writer expects 2D faces on the z=0 plane with (x, y)
    coordinates — so world z becomes mesh y (axial).
    """
    from OCP.gp import gp_Trsf, gp_Pnt, gp_Ax1, gp_Dir
    from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
    from OCP.TopoDS import TopoDS
    t = gp_Trsf()
    t.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0)), -math.pi / 2)
    xform = BRepBuilderAPI_Transform(face.wrapped, t, True)
    return cq.Face(TopoDS.Face_s(xform.Shape()))


def _make_rect_face(cx: float, cy: float, w: float, h: float) -> cq.Face:
    """Build an axis-aligned rectangle face on the z=0 plane centered at (cx, cy)."""
    from OCP.BRepBuilderAPI import (
        BRepBuilderAPI_MakeEdge,
        BRepBuilderAPI_MakeWire,
        BRepBuilderAPI_MakeFace,
    )
    from OCP.gp import gp_Pnt
    from OCP.TopoDS import TopoDS
    x0, y0 = cx - w / 2.0, cy - h / 2.0
    x1, y1 = cx + w / 2.0, cy + h / 2.0
    p = [gp_Pnt(x0, y0, 0), gp_Pnt(x1, y0, 0), gp_Pnt(x1, y1, 0), gp_Pnt(x0, y1, 0)]
    edges = [BRepBuilderAPI_MakeEdge(p[i], p[(i + 1) % 4]).Edge() for i in range(4)]
    wire_b = BRepBuilderAPI_MakeWire()
    for e in edges:
        wire_b.Add(e)
    return cq.Face(TopoDS.Face_s(BRepBuilderAPI_MakeFace(wire_b.Wire(), True).Face()))


def section_solids_rz(solids: list[TaggedSolid], mas: dict) -> list[TaggedFace]:
    """Axisymmetric RZ sectioning for toroids.

    - Core and bobbin solids are sectioned at y=0 (the XZ plane), clipped to
      x ≥ 0, then rotated so the face lies on z=0 with x → r and world-z → y.
    - Turns are built directly from MAS `turnsDescription`: each turn
      contributes two ring-conductor rectangles, one at (r_inner, z_turn)
      and one at (r_outer, z_turn), sized by the wire cross-section.
    - MAS turns that collapse to a common (r, z, winding) bucket (rounded
      to 10 µm) are merged into a single ring with `multiplicity = count`.
      Postprocess uses multiplicity to scale flux linkage for series
      inductance (L_series = mult² · L_ring).
    - Rings from different windings that would land at the same (r, z) are
      offset in z by half a wire height to keep them topologically distinct
      in OCC / Gmsh.
    """
    out: list[TaggedFace] = []

    # --- core / bobbin: 3D section at y=0 ---
    for ts in solids:
        if ts.role == "turn":
            continue
        val = ts.workplane.val()
        if isinstance(val, (cq.Solid, cq.Compound)):
            wp_sec = cq.Workplane("XZ").add(val).section(0)
        elif isinstance(val, cq.Shape):
            inner_solids = val.Solids()
            if not inner_solids:
                continue
            wp_sec = cq.Workplane("XZ").add(inner_solids).section(0)
        else:
            wp_sec = cq.Workplane("XZ").add(val).section(0)
        faces: list[cq.Face] = []
        for obj in wp_sec.vals():
            if isinstance(obj, cq.Compound):
                faces.extend(obj.Faces())
            elif isinstance(obj, cq.Face):
                faces.append(obj)
            else:
                faces.extend(cq.Shape(obj.wrapped).Faces())
        kept: list[cq.Face] = []
        for f in faces:
            bb = f.BoundingBox()
            if bb.xmax < 1e-9:
                continue  # fully in x<0 half
            clipped = _clip_face_x_nonneg(f) if bb.xmin < -1e-9 else [f]
            for fc in clipped:
                kept.append(_rotate_xz_to_xy(fc))
        for j, f in enumerate(kept):
            out.append(TaggedFace(ts.role, ts.index, ts.winding, j, f))

    # --- turns: build rectangles directly from MAS ---
    turns = mas.get("magnetic", {}).get("coil", {}).get("turnsDescription", []) or []

    # Bucket (r_rounded, z_rounded, winding) → members.
    # sub=0 = inner leg, sub=1 = outer leg.
    # Bucket tolerance = 10 µm — finer than any realistic turn-placement step.
    def _bucket_key(x: float, y: float, z: float, winding: str | None) -> tuple:
        r = math.hypot(x, y)
        return (round(r * 1e5), round(z * 1e5), winding or "")

    groups: dict[tuple, dict] = {}  # key=(rkey,zkey,winding,sub) → {r_sum,z_sum,w,h,count}

    def _accumulate(key_sub, r, z, w, h):
        g = groups.setdefault(key_sub, {"rs": [], "zs": [], "w": 0.0, "h": 0.0, "count": 0})
        g["rs"].append(r); g["zs"].append(z)
        g["w"] = max(g["w"], w); g["h"] = max(g["h"], h)
        g["count"] += 1

    for t in turns:
        winding = t.get("winding")
        coords = t.get("coordinates") or []
        if len(coords) < 2:
            continue
        add_coords = t.get("additionalCoordinates") or []
        dims = t.get("dimensions") or [1e-3, 1e-3]
        w, h = float(dims[0]), float(dims[1])
        x, y = float(coords[0]), float(coords[1])
        z = float(coords[2]) if len(coords) > 2 else 0.0
        r_inner = math.hypot(x, y)
        _accumulate(_bucket_key(x, y, z, winding) + (0,), r_inner, z, w, h)
        if add_coords:
            ac = add_coords[0]
            xo, yo = float(ac[0]), float(ac[1])
            zo = float(ac[2]) if len(ac) > 2 else z
            r_outer = math.hypot(xo, yo)
            _accumulate(_bucket_key(xo, yo, zo, winding) + (1,), r_outer, zo, w, h)

    # Emit one rectangle per group. Detect coincident rings across windings and
    # nudge in z by half a wire-height to keep OCC from merging them.
    ring_idx = 0
    emitted_rz: list[tuple[float, float, float]] = []  # (cx, cy, h) for occupied rings
    # Stable order: group by winding first, then by radial/axial position.
    for key in sorted(groups.keys(), key=lambda k: (str(k[2]), k[3], k[0], k[1])):
        g = groups[key]
        cr = sum(g["rs"]) / len(g["rs"])
        cz = sum(g["zs"]) / len(g["zs"])
        cw, ch = g["w"], g["h"]
        winding = key[2] or None
        sub = key[3]
        # Axial nudge for cross-winding coincidence.
        for (ox, oy, oh) in emitted_rz:
            if abs(ox - cr) < 0.5 * min(cw, 1e-3) and abs(oy - cz) < 0.5 * min(ch, oh):
                cz += 0.5 * ch  # push new ring up by half-height
                break
        face = _make_rect_face(cr, cz, cw, ch)
        tf = TaggedFace("turn", ring_idx, winding, sub, face, multiplicity=g["count"])
        out.append(tf)
        emitted_rz.append((cr, cz, ch))
        ring_idx += 1

    return out
