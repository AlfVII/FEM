"""Gmsh mesher for a 2D sectioned magnetic.

Takes the list of TaggedFace produced by section2d and builds a conforming
2D mesh with skin-depth refinement inside every conductor. The surrounding
air rectangle is added automatically.
"""
from __future__ import annotations
import math
import os
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import gmsh

from .section2d import TaggedFace


MU0 = 4.0e-7 * math.pi


@dataclass
class MeshDiagnostics:
    frequency: float
    skin_depth: float
    first_layer: float
    conductor_elem_counts: dict[str, int]
    msh_path: Path
    png_path: Path | None
    # Maps populated so downstream Elmer writer can label regions correctly.
    role_to_gmsh_tags: dict[str, list[int]] = None  # type: ignore[assignment]
    gmsh_tag_centroid: dict[int, tuple[float, float]] = None  # type: ignore[assignment]


def _export_face_brep(face: Any, path: Path) -> None:
    """Write a single cq.Face to a BREP file via OCP."""
    from OCP.BRepTools import BRepTools
    BRepTools.Write_s(face.wrapped, str(path))


def _face_centroid_2d(face: Any) -> tuple[float, float]:
    bb = face.BoundingBox()
    return ((bb.ymin + bb.ymax) / 2.0, (bb.zmin + bb.zmax) / 2.0)


def _compute_bbox(faces: list[TaggedFace]) -> tuple[float, float, float, float]:
    ys: list[float] = []
    zs: list[float] = []
    for tf in faces:
        bb = tf.face.BoundingBox()
        ys.extend([bb.ymin, bb.ymax])
        zs.extend([bb.zmin, bb.zmax])
    return min(ys), min(zs), max(ys), max(zs)


def build_mesh(
    tagged_faces: list[TaggedFace],
    frequency: float,
    wire_sigma: float,
    output_dir: Path,
    base_name: str = "fem_section",
    air_margin_factor: float = 1.5,
    core_target: float = 5e-4,
    air_target: float = 1e-3,
    gap_refinements: list[tuple[float, float, float]] | None = None,
    axisymmetric: bool = True,
    toroid_rz_mode: bool = False,
) -> MeshDiagnostics:
    """Build the 2D conforming mesh and return diagnostics + paths.

    Args:
        tagged_faces: 2D face list from section2d.
        frequency: Operating frequency [Hz] for skin depth.
        wire_sigma: Wire conductivity [S/m] for skin depth.
        output_dir: Where to drop the .geo / .msh / .png.
        air_margin_factor: Air rectangle is (component bbox) * this factor.
        core_target: Target element size in the core [m].
        air_target: Target element size in outer air [m].
        gap_refinements: Optional list of (x, y, gap_length) in the 2D section
            plane where local mesh refinement should be applied (e.g. air gaps).
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    omega = 2.0 * math.pi * frequency
    skin_depth = math.sqrt(2.0 / (omega * MU0 * wire_sigma))
    # Mesh must also resolve the conductor's smallest cross-section dimension
    # (foil thickness in planar). Otherwise at low frequency, where skin_depth
    # >> foil, we'd get ≤1 element through the foil and the harmonic solver
    # under-integrates |J|²/σ → P_cu tiny. Cap at h_min/4 so we always have
    # at least 4 elements across the thinnest dimension.
    min_cond_dim = math.inf
    for tf in tagged_faces:
        if tf.role != "turn":
            continue
        bb = tf.face.BoundingBox()
        dx = bb.xmax - bb.xmin
        dy = bb.ymax - bb.ymin
        if dx > 0:
            min_cond_dim = min(min_cond_dim, dx)
        if dy > 0:
            min_cond_dim = min(min_cond_dim, dy)
    if not math.isfinite(min_cond_dim):
        min_cond_dim = skin_depth  # fallback
    first_layer = min(skin_depth / 3.0, min_cond_dim / 4.0)

    gmsh.initialize(["-nopopup"])
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add(base_name)

    # CQ section faces live on z=0 already; gmsh's 2D plane is z=0 too — no rotation.
    surface_map: dict[int, TaggedFace] = {}

    with tempfile.TemporaryDirectory() as td:
        td_path = Path(td)
        for i, tf in enumerate(tagged_faces):
            brep_path = td_path / f"f_{i:03d}.brep"
            _export_face_brep(tf.face, brep_path)
            imported = gmsh.model.occ.importShapes(str(brep_path), highestDimOnly=True)
            for dim, tag in imported:
                if dim == 2:
                    surface_map[tag] = tf
        gmsh.model.occ.synchronize()

        # After rotate: original (y,z) -> gmsh (y,-(-z)) ... let's just compute bbox in gmsh
        def _bbox_all():
            xmin = ymin = math.inf
            xmax = ymax = -math.inf
            for dim, tag in gmsh.model.getEntities(2):
                x1, y1, _, x2, y2, _ = gmsh.model.getBoundingBox(dim, tag)
                xmin = min(xmin, x1); ymin = min(ymin, y1)
                xmax = max(xmax, x2); ymax = max(ymax, y2)
            return xmin, ymin, xmax, ymax

        xmin, ymin, xmax, ymax = _bbox_all()
        cx = (xmin + xmax) / 2.0
        cy = (ymin + ymax) / 2.0
        hx = (xmax - xmin) / 2.0 * air_margin_factor
        hy = (ymax - ymin) / 2.0 * air_margin_factor
        # Clamp air box to x ≥ 0 only in axisymmetric mode (x = r ≥ 0).
        # Cartesian 2D (e.g. toroid XY annulus) uses the full extent.
        x_lo = max(0.0, cx - hx) if axisymmetric else (cx - hx)
        x_hi = cx + hx
        air_tag = gmsh.model.occ.addRectangle(x_lo, cy - hy, 0, x_hi - x_lo, 2 * hy)
        gmsh.model.occ.synchronize()

        # Fragment: partition air by the imported surfaces.
        imp_surfs = [(2, t) for t in surface_map]
        out, out_map = gmsh.model.occ.fragment([(2, air_tag)], imp_surfs)
        gmsh.model.occ.synchronize()

        # Use out_map to directly track which new surface entities came from each
        # original imported surface. This is far more robust than polygon ray
        # casting, which can fail when the outer wire is wound CW instead of CCW.
        #
        # out_map layout: [air_tag_entities, imp_surfs[0]_entities, imp_surfs[1]_entities, ...]
        # A new entity can appear in multiple out_map entries (e.g. a turn face
        # appears in both the air's fragments AND the turn's fragments). We assign
        # priority: imported-shape entries (out_map[1:]) take precedence over air.

        # Build a mapping: new surface tag → original TaggedFace.
        # After fragment, a turn entity that sits inside a core face appears in
        # BOTH the core's out_map entry AND the turn's out_map entry.  We want
        # the turn (small, specific) to win over the core (large, enclosing).
        # Strategy: process in descending face-area order so large faces (cores)
        # are processed first and small faces (turns) overwrite them last.
        surf_to_tf: dict[int, TaggedFace] = {}

        # Sort imp_surfs by TaggedFace area descending (cores first, turns last).
        imp_surfs_indexed = sorted(
            enumerate(imp_surfs),
            key=lambda x: -(surface_map[x[1][1]].face.Area() if x[1][1] in surface_map else 0),
        )

        for imp_idx, (dim_i, imp_orig_tag) in imp_surfs_indexed:
            tf = surface_map.get(imp_orig_tag)
            if tf is None:
                continue
            # out_map[0] = air fragments, out_map[1+] = imported shape fragments
            map_entry = out_map[imp_idx + 1]
            for (dim_new, tag_new) in map_entry:
                if dim_new == 2:
                    surf_to_tf[tag_new] = tf

        # Compute centroids for all current 2D entities (used for +/- split later)
        centroids: dict[int, tuple[float, float]] = {}
        for dim, tag in gmsh.model.getEntities(2):
            com = gmsh.model.occ.getCenterOfMass(2, tag)
            centroids[tag] = (com[0], com[1])

        role_to_surfs: dict[str, list[int]] = {}
        air_surfs: list[int] = []
        # In RZ toroid mode we pre-label each turn face as _inner (sub=0) or
        # _outer (sub=1) at emission time. Keep the sub index in the key so
        # each ring stays distinct and carries the right suffix.
        for dim, tag in gmsh.model.getEntities(2):
            tf = surf_to_tf.get(tag)
            if tf is None:
                air_surfs.append(tag)
            else:
                if tf.role == "turn":
                    if toroid_rz_mode:
                        suffix = "_inner" if tf.sub == 0 else "_outer"
                        key = f"turn_{tf.winding or 'w'}_{tf.index}{suffix}"
                    else:
                        key = f"turn_{tf.winding or 'w'}_{tf.index}"
                else:
                    key = f"{tf.role}_{tf.index}"
                role_to_surfs.setdefault(key, []).append(tag)
        role_to_surfs["air"] = air_surfs

        # Detect toroidal core from the original tagged_faces.
        # In RZ mode we suppress this — RZ is treated as an axisymmetric planar
        # case end-to-end (massive SIF writer, _inner/_outer polarity from sub).
        is_toroidal = (not toroid_rz_mode) and \
            any(tf.role == "core" and tf.winding is None for tf in tagged_faces) and \
            any(tf.role == "turn" for tf in tagged_faces)
        core_faces = [tf for tf in tagged_faces if tf.role == "core"]
        if core_faces and not toroid_rz_mode:
            first_core = core_faces[0].face
            is_toroidal = len(list(first_core.innerWires())) > 0

        # Split each turn role into sub-groups.
        # For normal axisymmetric parts: split by centroid x-sign (left/right halves).
        # For toroids: split by radial distance from origin into _inner and _outer.
        # In a real toroidal turn, current flows +z through the inner hole and -z
        # around the outside (or vice versa).  Modeling them as opposite currents
        # in planar 2D reproduces the closed-loop topology (see FEMM planar toroid
        # approach: inner conductor +I, outer conductor -I, same number of turns).
        split_role_to_surfs: dict[str, list[int]] = {}
        for name, surfs in role_to_surfs.items():
            if not name.startswith("turn_") or not surfs:
                split_role_to_surfs[name] = surfs
                continue
            # RZ-mode keys already carry _inner / _outer from the sub index.
            if name.endswith("_inner") or name.endswith("_outer"):
                split_role_to_surfs[name] = surfs
                continue
            if is_toroidal:
                dists = [math.hypot(centroids[t][0], centroids[t][1]) for t in surfs]
                mean_dist = sum(dists) / len(dists)
                inner = [t for t, d in zip(surfs, dists) if d < mean_dist]
                outer = [t for t, d in zip(surfs, dists) if d >= mean_dist]
                if inner:
                    split_role_to_surfs[f"{name}_inner"] = inner
                if outer:
                    split_role_to_surfs[f"{name}_outer"] = outer
            else:
                plus = [t for t in surfs if centroids[t][0] >= 0.0]
                minus = [t for t in surfs if centroids[t][0] < 0.0]
                if plus:
                    split_role_to_surfs[f"{name}_plus"] = plus
                if minus:
                    split_role_to_surfs[f"{name}_minus"] = minus
        role_to_surfs = split_role_to_surfs

        # Physical groups
        group_tag_counter = 1
        role_phys: dict[str, int] = {}
        for name, surfs in role_to_surfs.items():
            if not surfs:
                continue
            pg = gmsh.model.addPhysicalGroup(2, surfs, group_tag_counter)
            gmsh.model.setPhysicalName(2, pg, name)
            role_phys[name] = pg
            group_tag_counter += 1

        # Outer-air boundary physical group (far-field): edges that lie on the
        # outermost rectangle of the mesh bounding box. Geometric check — not
        # based on adjacency counts, because after OCC fragment on imported
        # BREP shapes, interface edges can appear with adjacency 1 even when
        # physically interior, causing wire bodies to be Dirichlet-isolated.
        outer_curves: list[int] = []
        axis_curves: list[int] = []
        # Whole-mesh bounding box (post-fragment).
        _all_x_lo = _all_y_lo = math.inf
        _all_x_hi = _all_y_hi = -math.inf
        for dim, tag in gmsh.model.getEntities(2):
            x1, y1, _, x2, y2, _ = gmsh.model.getBoundingBox(dim, tag)
            _all_x_lo = min(_all_x_lo, x1); _all_y_lo = min(_all_y_lo, y1)
            _all_x_hi = max(_all_x_hi, x2); _all_y_hi = max(_all_y_hi, y2)
        _box_eps = 1e-4 * max(_all_x_hi - _all_x_lo, _all_y_hi - _all_y_lo, 1e-9)
        for dim, tag in gmsh.model.getEntities(1):
            bb = gmsh.model.occ.getBoundingBox(dim, tag)
            ex_lo, ey_lo, _, ex_hi, ey_hi, _ = bb
            on_axis = abs(ex_lo) < 1e-6 and abs(ex_hi) < 1e-6
            on_x_lo = abs(ex_lo - _all_x_lo) < _box_eps and abs(ex_hi - _all_x_lo) < _box_eps
            on_x_hi = abs(ex_lo - _all_x_hi) < _box_eps and abs(ex_hi - _all_x_hi) < _box_eps
            on_y_lo = abs(ey_lo - _all_y_lo) < _box_eps and abs(ey_hi - _all_y_lo) < _box_eps
            on_y_hi = abs(ey_lo - _all_y_hi) < _box_eps and abs(ey_hi - _all_y_hi) < _box_eps
            if on_axis:
                axis_curves.append(tag)
            elif on_x_lo or on_x_hi or on_y_lo or on_y_hi:
                outer_curves.append(tag)
        if outer_curves:
            bc_pg = gmsh.model.addPhysicalGroup(1, outer_curves, group_tag_counter)
            gmsh.model.setPhysicalName(1, bc_pg, "outer_air")
            group_tag_counter += 1
        if axis_curves:
            bc_pg = gmsh.model.addPhysicalGroup(1, axis_curves, group_tag_counter)
            gmsh.model.setPhysicalName(1, bc_pg, "axis")
            group_tag_counter += 1

        # Per-body boundary physical groups, used by the electrostatic solve.
        # Exclude curves on the r=0 symmetry axis — in axisymmetric Elmer,
        # applying Dirichlet on the axis mixes with the r·dV weighting and
        # causes the StatElec iterative solver to diverge.
        axis_curve_set = set(axis_curves)
        per_body_boundary: dict[str, list[int]] = {}
        for name, surfs in role_to_surfs.items():
            if not surfs or name == "air":
                continue
            body_boundary: list[int] = []
            for dim, tag in gmsh.model.getBoundary(
                [(2, t) for t in surfs], oriented=False, recursive=False
            ):
                if dim == 1 and tag not in axis_curve_set:
                    body_boundary.append(tag)
            if not body_boundary:
                continue
            per_body_boundary[name] = body_boundary
            pg = gmsh.model.addPhysicalGroup(1, body_boundary, group_tag_counter)
            gmsh.model.setPhysicalName(1, pg, f"{name}_bnd")
            group_tag_counter += 1

        # Aggregate boundary groups, one per winding (union of all its turns'
        # boundaries) and one for all cores combined. These are what the
        # electrostatic solver uses as individual constraint-mode electrodes
        # to produce a full winding-level capacitance matrix.
        winding_to_curves: dict[str, list[int]] = {}
        core_curves: list[int] = []
        for name, curves in per_body_boundary.items():
            if name.startswith("turn_"):
                parts = name.split("_")
                # turn_<winding>_<idx>_plus  → winding = parts[1]
                winding = parts[1] if len(parts) > 2 else "w"
                winding_to_curves.setdefault(winding, []).extend(curves)
            elif name.startswith("core_"):
                core_curves.extend(curves)
        for wname, curves in winding_to_curves.items():
            pg = gmsh.model.addPhysicalGroup(1, curves, group_tag_counter)
            gmsh.model.setPhysicalName(1, pg, f"winding_{wname}_bnd")
            group_tag_counter += 1
        if core_curves:
            pg = gmsh.model.addPhysicalGroup(1, core_curves, group_tag_counter)
            gmsh.model.setPhysicalName(1, pg, "core_all_bnd")
            group_tag_counter += 1

        # Mesh size control
        # Global defaults
        gmsh.option.setNumber("Mesh.CharacteristicLengthMin", first_layer)
        gmsh.option.setNumber("Mesh.CharacteristicLengthMax", air_target)
        gmsh.option.setNumber("Mesh.Algorithm", 6)  # Frontal-Delaunay

        # Identify conductor entities (turns) + their boundary curves
        conductor_surfs = [
            t for name, surfs in role_to_surfs.items() if name.startswith("turn_") for t in surfs
        ]
        conductor_curves: list[int] = []
        for t in conductor_surfs:
            for dim, c in gmsh.model.getBoundary([(2, t)], oriented=False, recursive=False):
                if dim == 1 and c not in conductor_curves:
                    conductor_curves.append(c)

        core_surfs = [
            t for name, surfs in role_to_surfs.items() if name.startswith("core_") for t in surfs
        ]

        # Field 1: distance from conductor boundary
        dist_field = gmsh.model.mesh.field.add("Distance")
        gmsh.model.mesh.field.setNumbers(dist_field, "CurvesList", conductor_curves)
        gmsh.model.mesh.field.setNumber(dist_field, "Sampling", 200)

        # Field 2: threshold -> first_layer near the boundary, coarser inside/outside
        thr_field = gmsh.model.mesh.field.add("Threshold")
        gmsh.model.mesh.field.setNumber(thr_field, "InField", dist_field)
        gmsh.model.mesh.field.setNumber(thr_field, "SizeMin", first_layer)
        gmsh.model.mesh.field.setNumber(thr_field, "SizeMax", core_target)
        gmsh.model.mesh.field.setNumber(thr_field, "DistMin", 0.0)
        gmsh.model.mesh.field.setNumber(thr_field, "DistMax", 4.0 * skin_depth)

        # Field 3: constant interior size on conductor surfaces (keep fine)
        const_field = gmsh.model.mesh.field.add("Constant")
        gmsh.model.mesh.field.setNumbers(const_field, "SurfacesList", conductor_surfs)
        gmsh.model.mesh.field.setNumber(const_field, "VIn", first_layer)
        gmsh.model.mesh.field.setNumber(const_field, "VOut", air_target)

        # Core field: moderate size
        core_field = gmsh.model.mesh.field.add("Constant")
        gmsh.model.mesh.field.setNumbers(core_field, "SurfacesList", core_surfs)
        gmsh.model.mesh.field.setNumber(core_field, "VIn", core_target)
        gmsh.model.mesh.field.setNumber(core_field, "VOut", air_target)

        all_fields = [thr_field, const_field, core_field]

        # Gap fringing refinement: small elements near air-gap regions
        if gap_refinements:
            for i, (gx, gy, g_len) in enumerate(gap_refinements):
                ball = gmsh.model.mesh.field.add("Ball")
                gmsh.model.mesh.field.setNumber(ball, "XCenter", gx)
                gmsh.model.mesh.field.setNumber(ball, "YCenter", gy)
                gmsh.model.mesh.field.setNumber(ball, "ZCenter", 0.0)
                gmsh.model.mesh.field.setNumber(ball, "Radius", max(g_len * 4.0, 0.3e-3))
                gmsh.model.mesh.field.setNumber(ball, "VIn", max(g_len / 3.0, 5e-6))
                gmsh.model.mesh.field.setNumber(ball, "VOut", air_target)
                all_fields.append(ball)

        # Combine via Min
        min_field = gmsh.model.mesh.field.add("Min")
        gmsh.model.mesh.field.setNumbers(min_field, "FieldsList", all_fields)
        gmsh.model.mesh.field.setAsBackgroundMesh(min_field)
        gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
        gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)

        gmsh.model.mesh.generate(2)

        msh_path = output_dir / f"{base_name}.msh"
        gmsh.write(str(msh_path))

        # Count elements per conductor
        conductor_counts: dict[str, int] = {}
        for name, surfs in role_to_surfs.items():
            if not name.startswith("turn_"):
                continue
            total = 0
            for t in surfs:
                types, elem_tags, _ = gmsh.model.mesh.getElements(2, t)
                for etags in elem_tags:
                    total += len(etags)
            conductor_counts[name] = total

        # PNG rendering permanently disabled to avoid GUI pop-ups
        png_path = None

    gmsh.finalize()

    return MeshDiagnostics(
        frequency=frequency,
        skin_depth=skin_depth,
        first_layer=first_layer,
        conductor_elem_counts=conductor_counts,
        msh_path=msh_path,
        png_path=png_path,
        role_to_gmsh_tags=role_to_surfs,
        gmsh_tag_centroid=centroids,
    )
