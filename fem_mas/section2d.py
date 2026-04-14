"""Cut each 3D tagged solid with the XY plane (z=0) and return 2D faces."""
from __future__ import annotations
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


def section_solids_xy(solids: list[TaggedSolid], axisymmetric: bool = True) -> list[TaggedFace]:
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
            out.append(TaggedFace(ts.role, ts.index, ts.winding, j, f))
    return out
