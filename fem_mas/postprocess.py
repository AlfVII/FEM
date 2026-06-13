"""Post-process an Elmer 2D axisymmetric harmonic solution to extract the
five target quantities:

    L_m         magnetizing inductance        [H]
    L_leak      leakage inductance            [H]   (only if >= 2 windings)
    P_cu        winding loss                  [W]
    P_core      core loss via iGSE            [W]
    P_core_eddy core eddy loss (fallback)     [W]

Everything is done numerically from the per-node field data written by
Elmer's MagnetoDynamicsCalcFields solver: the complex vector potential
`potential re`/`potential im`, the complex flux density `magnetic flux
density re`/`im`, and the mesh geometry.

Integration strategy
====================

The mesh is 2D (r, z). For each triangle we compute its area and its
centroid, then weight by 2*pi*r_centroid to get the axisymmetric volume
integral:

    ∫_V f dV  ≈  Σ_K A_K * 2π r_K * f_K

Per-triangle field values are averaged from the 3 node values.
"""
from __future__ import annotations
import math
from dataclasses import dataclass
from pathlib import Path

import meshio
import numpy as np

from .materials import CoreProps, WireProps


MU0 = 4.0e-7 * math.pi


def _read_elmer_body_ids(elements_file: Path, n_tris: int) -> np.ndarray:
    """Read body IDs for triangles from Elmer mesh.elements file.

    mesh.elements format (no header for 2D):
        <elem_idx> <body_id> <elem_type> <node1> <node2> <node3> ...
    elem_type 303 = triangle.  We return one body_id per triangle.
    """
    tags: list[int] = []
    with elements_file.open() as f:
        for line in f:
            parts = line.split()
            if len(parts) < 5:
                continue
            if parts[2] != "303":
                continue
            tags.append(int(parts[1]))
    if len(tags) != n_tris:
        raise RuntimeError(
            f"mesh.elements has {len(tags)} triangles but VTU has {n_tris}"
        )
    return np.asarray(tags, dtype=int)


@dataclass
class SolveResults:
    L_m: float
    P_cu: float
    P_core_iGSE: float
    P_core_eddy: float
    B_peak_core: float
    energy_method_L: float
    P_cu_per_body: dict[str, float] | None = None
    P_cu_source: str = "elmer_joule_heating"


def _triangles_and_centroids(mesh: meshio.Mesh, coordinate_system: str = "Axi Symmetric", component_depth: float = 1.0):
    pts = mesh.points[:, :2]  # (r, z) or (x, y)
    tri_blocks = [cb for cb in mesh.cells if cb.type == "triangle"]
    all_tris = np.concatenate([cb.data for cb in tri_blocks], axis=0)
    # Physical tags for each triangle (one per element, same order as all_tris)
    tag_blocks = mesh.cell_data_dict.get("GeometryIds", {}).get("triangle")
    if tag_blocks is None:
        tag_blocks = mesh.cell_data_dict.get("gmsh:physical", {}).get("triangle")
    if isinstance(tag_blocks, list):
        tags = np.concatenate(tag_blocks)
    else:
        tags = np.asarray(tag_blocks)

    p0 = pts[all_tris[:, 0]]
    p1 = pts[all_tris[:, 1]]
    p2 = pts[all_tris[:, 2]]
    # 2D triangle area
    area = 0.5 * np.abs(
        (p1[:, 0] - p0[:, 0]) * (p2[:, 1] - p0[:, 1])
        - (p2[:, 0] - p0[:, 0]) * (p1[:, 1] - p0[:, 1])
    )
    centroid = (p0 + p1 + p2) / 3.0
    if coordinate_system.lower() in ("cartesian", "cartesian 2d"):
        # Cartesian 2D: extrude by component_depth to get volume
        dV = component_depth * area
    else:
        # Axisymmetric differential volume element: 2π r dA
        dV = 2.0 * math.pi * centroid[:, 0] * area
    return pts, all_tris, area, centroid, dV, tags


def _per_triangle_node_mean(values: np.ndarray, tris: np.ndarray) -> np.ndarray:
    """Average a nodal field onto triangles."""
    return (values[tris[:, 0]] + values[tris[:, 1]] + values[tris[:, 2]]) / 3.0


def compute_results(
    vtu_path: Path,
    core_props: CoreProps,
    wire_props: WireProps,
    frequency: float,
    I_peak: float,
    body_name_to_tag: dict[str, int],
    temperature: float = 25.0,
    turn_polarity: dict[str, float] | None = None,
    turn_n_parallels: dict[str, int] | None = None,
    coordinate_system: str = "Axi Symmetric",
    component_depth: float = 1.0,
) -> SolveResults:
    """Read the VTU and compute the target quantities.

    Args:
        body_name_to_tag: mapping Elmer body name -> integer body id (from
            mesh.names). Used to identify which triangles belong to the core
            vs the conductors vs air.
    """
    omega = 2.0 * math.pi * frequency
    m = meshio.read(vtu_path)

    pts, tris, area, centroid, dV, _ = _triangles_and_centroids(m, coordinate_system, component_depth)
    r_c = centroid[:, 0]

    # Read true body IDs from the Elmer mesh.elements file.  Elmer's VTU
    # GeometryIds cannot be trusted because ResultOutput may reorder them.
    # The i-th triangle in the VTU corresponds to the i-th 303 element in
    # mesh.elements (Elmer preserves element order when writing VTU).
    mesh_dir = vtu_path.parent
    elements_file = mesh_dir / "mesh.elements"
    tags = _read_elmer_body_ids(elements_file, len(tris))

    # Nodal field data — support both old ("potential re") and new ("a re") naming
    pd = {k.lower(): v for k, v in m.point_data.items()}
    cd = {k.lower(): v for k, v in m.cell_data.items()}
    # The magnetic vector potential A_z is THE primary solution; flux linkage
    # (and thus L_m) is built from it. A missing A field means the solve failed,
    # so throw rather than silently substitute zeros (which would report L_m=0).
    # A_im is legitimately absent in a DC solve, so only A_re is required.
    if "a re" in pd:
        A_re = np.asarray(pd["a re"]).ravel()
        A_im = np.asarray(pd.get("a im", np.zeros(len(pts)))).ravel()
    elif "potential re" in pd:
        A_re = np.asarray(pd["potential re"]).ravel()
        A_im = np.asarray(pd.get("potential im", np.zeros(len(pts)))).ravel()
    else:
        raise RuntimeError(
            f"VTU {vtu_path.name} has no magnetic vector potential "
            f"('a re' or 'potential re'); the solve produced no A_z field. "
            f"Available point fields: {sorted(pd)}")

    # B field: bSolver exports "b re 1/2" and "b im 1/2" as cell data;
    # old CalcFields uses "magnetic flux density re/im" as point Nx2 arrays.
    A_re_t = _per_triangle_node_mean(A_re, tris)
    A_im_t = _per_triangle_node_mean(A_im, tris)
    if "b re" in cd or "b re 1" in cd:
        # Cell data from bSolver: meshio stores a list per cell block.
        # We only need the triangle block (block 0); line elements (block 1)
        # don't carry volumetric B. Newer bSolver writes "b re" as a single
        # Nx3 vector field; older builds emitted separate "b re 1" / "b re 2"
        # scalar components.
        tri_block_idx = next((i for i, cb in enumerate(m.cells) if cb.type == "triangle"), 0)
        def _tri(key):
            raw = cd[key]
            return np.asarray(raw[tri_block_idx]) if isinstance(raw, list) else np.asarray(raw)
        if "b re" in cd:
            Br_v = _tri("b re")
            Bi_v = _tri("b im")
            Br_t = Br_v[:, :2] if Br_v.ndim == 2 else np.column_stack([Br_v, np.zeros(len(Br_v))])
            Bi_t = Bi_v[:, :2] if Bi_v.ndim == 2 else np.column_stack([Bi_v, np.zeros(len(Bi_v))])
        else:
            Br_t = np.stack([_tri("b re 1").ravel(), _tri("b re 2").ravel()], axis=1)
            Bi_t = np.stack([_tri("b im 1").ravel(), _tri("b im 2").ravel()], axis=1)
        # Create nodal Br/Bi by averaging surrounding cell values for any code
        # that still expects nodal arrays (e.g. diagnostic output).
        node_to_cells = [[] for _ in range(len(pts))]
        for tri_idx, tri in enumerate(tris):
            for nid in tri:
                node_to_cells[nid].append(tri_idx)
        Br = np.zeros((len(pts), 2))
        Bi = np.zeros((len(pts), 2))
        for nid, cells in enumerate(node_to_cells):
            if cells:
                Br[nid] = Br_t[cells].mean(axis=0)
                Bi[nid] = Bi_t[cells].mean(axis=0)
    elif "b re 1" in pd:
        Br = np.stack([pd["b re 1"], pd.get("b re 2", np.zeros(len(pts)))], axis=1)
        Bi = np.stack([pd["b im 1"], pd.get("b im 2", np.zeros(len(pts)))], axis=1)
        Br_t = _per_triangle_node_mean(Br, tris)
        Bi_t = _per_triangle_node_mean(Bi, tris)
    elif "magnetic flux density re" in pd:
        Bi_raw = pd.get("magnetic flux density im", np.zeros((len(pts), 2)))
        Br = np.asarray(pd["magnetic flux density re"])[:, :2]
        Bi = np.asarray(Bi_raw)[:, :2]
        Br_t = _per_triangle_node_mean(Br, tris)
        Bi_t = _per_triangle_node_mean(Bi, tris)
    else:
        raise RuntimeError(
            f"VTU {vtu_path.name} has no magnetic flux density field (none of "
            f"'b re' / 'b re 1' / 'magnetic flux density re'); CalcFields/bSolver "
            f"wrote no B. Point fields: {sorted(pd)}; cell fields: {sorted(cd)}")
    B_mag2 = Br_t[:, 0] ** 2 + Br_t[:, 1] ** 2 + Bi_t[:, 0] ** 2 + Bi_t[:, 1] ** 2

    # Body masks
    def body_mask(name: str) -> np.ndarray:
        tag = body_name_to_tag.get(name)
        if tag is None:
            return np.zeros(len(tags), dtype=bool)
        return tags == tag

    core_names = [n for n in body_name_to_tag if n.startswith("core_")]
    turn_names = [n for n in body_name_to_tag if n.startswith("turn_")]

    core_mask = np.zeros(len(tags), dtype=bool)
    for n in core_names:
        core_mask |= body_mask(n)
    turn_mask = np.zeros(len(tags), dtype=bool)
    for n in turn_names:
        turn_mask |= body_mask(n)

    # ---- Inductance via flux-linkage method ----
    # ψ = (1/A_c) Σ_k A_z_k dV_k  where dV_k = 2π r_k dA_k (axi volume element)
    # L or M = ψ / I_peak, with turn_polarity selecting which turns contribute.
    #
    # When turn_polarity is provided:
    #   - All turns with polarity=+1 are integrated (e.g. secondary for M, primary for L11)
    #   - Turns with polarity=0 are excluded (e.g. primary when computing M)
    # When turn_polarity is None: integrate all turns (polarity=+1 for all).
    #
    # This correctly handles M extraction: call with A from primary-only solve but
    # polarity pointing at secondary turns → ψ_secondary / I_primary = M.
    _pol = turn_polarity or {nm: 1.0 for nm in turn_names}
    psi_re = 0.0
    for nm in turn_names:
        mk = body_mask(nm)
        if not mk.any():
            continue
        pol = _pol.get(nm, 0.0)
        if pol == 0.0:
            continue
        # A MAS turn wrapping a center post appears as two conductor bodies in
        # the 2D section: one carrying +I (_plus) and one carrying -I (_minus).
        # The drive in run_elmer multiplies turn_polarity by this leg sign when
        # building I_body, so here we apply the same sign to the flux-linkage
        # integrand. Without this the ±A_z contributions cancel and ψ → 0.
        if nm.endswith("_minus"):
            pol = -pol
        # Physical cross-section area:
        #   Axisymmetric: A_c = Σ dV_k / (2π r_k)
        #   Cartesian:    A_c = Σ dV_k / component_depth
        if coordinate_system.lower() in ("cartesian", "cartesian 2d"):
            A_c = float(np.sum(dV[mk])) / max(component_depth, 1e-12)
        else:
            r_mk = r_c[mk]
            A_c = float(np.sum(dV[mk] / (2.0 * math.pi * np.maximum(r_mk, 1e-12))))
        if A_c < 1e-30:
            continue
        # Divide by n_par: for windings with N_par parallel strands, each body
        # contributes 1/N_par of the electrical winding's flux linkage.
        # Without this, the formula overcounts by N_par (treats parallel strands
        # as if in series), giving k = sqrt(N_par) instead of the true value.
        n_par = (turn_n_parallels or {}).get(nm, 1)
        psi_re += pol * float(np.sum(A_re_t[mk] * dV[mk])) / A_c / max(n_par, 1)
    L_m = abs(psi_re) / I_peak if I_peak > 0.0 else 0.0

    # Energy method kept for diagnostic purposes only
    mu_elem = np.where(core_mask, MU0 * core_props.mu_r_initial, MU0)
    W_avg = float(np.sum(B_mag2 / (4.0 * mu_elem) * dV))
    L_m_energy = 4.0 * W_avg / (I_peak ** 2)

    # ---- Winding loss: integrate Joule Heating from FEM over conductor bodies ----
    # With real σ in wire material and CircuitsAndDynamics imposing total current,
    # Elmer computes the redistributed J (skin + proximity + fringing).
    # Time-averaged P_cu = ∫ Joule_Heating dV  where Joule_Heating [W/m³] is the
    # harmonic time average already computed by bSolver (= |J|²/(2σ) in harmonic).
    JH_raw = pd.get("joule heating", pd.get("joule field", None))
    if JH_raw is not None:
        JH = np.asarray(JH_raw).ravel()
    else:
        JH = np.zeros(len(pts))
    JH_t = _per_triangle_node_mean(JH, tris)
    P_cu_per_body: dict[str, float] = {}
    for nm in turn_names:
        mk = body_mask(nm)
        if not mk.any():
            continue
        P_cu_per_body[nm] = float((JH_t[mk] * dV[mk]).sum())
    P_cu_elmer = float(sum(P_cu_per_body.values()))

    # Fallback: compute Joule heating ourselves from σ, ω, and A when Elmer's
    # value is missing, zero, or suspiciously negative (Cartesian CalcFields
    # has historically returned wrong sign). For a massive conductor driven by
    # an imposed total current I in a 2D harmonic solve:
    #     ∂V/∂l = -I/(σ·A_body) - jω·<A>_body
    #     J(x) = σ·jω·(<A>_body − A(x)) + I/A_body
    # Joule = (1/2) ∫ (|J_re|²+|J_im|²)/σ dV
    # With turn_I we have per-body I; when absent we fall back to σω²|A|² only.
    #
    # VALIDITY: the σω²|A-<A>|² formula assumes the conductor is thin enough
    # that skin depth >> conductor thickness — so the external A field
    # penetrates uniformly and the current density redistributes analytically.
    # When the thinnest conductor dimension exceeds ~δ, this under-resolves
    # skin/proximity and the result scales as f² without saturating (Dowell
    # F_s curve shows saturation past Δ=h/δ=1). We estimate Δ for the active
    # bodies and warn when out of validity so callers don't silently trust a
    # bad number.
    use_fallback = JH_raw is None or P_cu_elmer <= 0.0
    P_cu_self_per_body: dict[str, float] = {}
    if use_fallback and wire_props.sigma > 0 and omega > 0:
        sigma = wire_props.sigma
        # Skin depth in the conductor material at this frequency
        _delta = math.sqrt(2.0 / (omega * MU0 * sigma))
        _max_delta_ratio = 0.0
        _turn_I = (turn_polarity or {})  # not used directly; transport current term below
        for nm in turn_names:
            mk = body_mask(nm)
            if not mk.any():
                continue
            A_c_body = (float(np.sum(dV[mk])) / max(component_depth, 1e-12)
                        if coordinate_system.lower() in ("cartesian", "cartesian 2d")
                        else float(np.sum(dV[mk] / (2.0 * math.pi * np.maximum(r_c[mk], 1e-12)))))
            if A_c_body <= 0:
                continue
            # Estimate thinnest cross-section dimension: from the per-body
            # bounding box of the triangle centroids (dominant aspect).
            _bb_x_lo = float(pts[tris[mk]][:, :, 0].min())
            _bb_x_hi = float(pts[tris[mk]][:, :, 0].max())
            _bb_y_lo = float(pts[tris[mk]][:, :, 1].min())
            _bb_y_hi = float(pts[tris[mk]][:, :, 1].max())
            _h_min = min(_bb_x_hi - _bb_x_lo, _bb_y_hi - _bb_y_lo)
            if _h_min > 0:
                _max_delta_ratio = max(_max_delta_ratio, _h_min / _delta)
            w = dV[mk] / max(float(np.sum(dV[mk])), 1e-30)
            A_mean_re = float(np.sum(A_re_t[mk] * w))
            A_mean_im = float(np.sum(A_im_t[mk] * w))
            # Eddy part: σω² |A − <A>|²
            dA_re = A_re_t[mk] - A_mean_re
            dA_im = A_im_t[mk] - A_mean_im
            p_eddy_vol = 0.5 * sigma * omega ** 2 * (dA_re ** 2 + dA_im ** 2)
            P_eddy = float((p_eddy_vol * dV[mk]).sum())
            # Transport part: (1/2)·|I|²/(σ·A_body²) integrated = I²/(2σA_body)
            # but we don't always have per-body I here. Pick it up from
            # body_name_to_tag via a sibling lookup if the caller passed it.
            # For now, omit and let the caller add I²R_DC/2 externally; we
            # return just the AC (eddy) part when taking the fallback.
            P_cu_self_per_body[nm] = P_eddy
        if _max_delta_ratio > 1.0:
            import warnings
            warnings.warn(
                f"postprocess stranded-mode AC fallback used with h/δ="
                f"{_max_delta_ratio:.2f} > 1 (δ={_delta*1e6:.1f} µm). The "
                f"σω²|A-<A>|² formula assumes skin depth >> conductor "
                f"thickness; at this frequency losses will be overpredicted "
                f"(grows as f² without saturation). Prefer the massive "
                f"conductor path (unset FEM_FORCE_STRANDED and avoid "
                f"multi-turn Cartesian planar).",
                stacklevel=2,
            )
    if use_fallback and P_cu_self_per_body:
        P_cu_per_body = P_cu_self_per_body
        P_cu = float(sum(P_cu_per_body.values()))
        p_cu_source = "self_computed_eddy_only"
    else:
        P_cu = P_cu_elmer
        p_cu_source = "elmer_joule_heating"
    # P_core eddy: same field integrated over core elements
    P_core_eddy = float((JH_t[core_mask] * dV[core_mask]).sum())

    # ---- Peak B in core (for sanity, useful for iGSE check) ----
    # Use the 95th percentile instead of the strict max — in 2D Cartesian
    # XY mode single-cell B-field hotspots near point-like wire bodies can
    # give unphysical values (50–100 T) that are purely numerical singularities
    # and don't represent the physical core flux density.
    if core_mask.any():
        core_B2 = B_mag2[core_mask]
        if len(core_B2) > 10:
            B_peak_core = float(np.sqrt(np.percentile(core_B2, 95.0)))
        else:
            B_peak_core = float(np.sqrt(np.max(core_B2)))
    else:
        B_peak_core = 0.0

    # ---- iGSE core loss ----
    # For a pure sinusoidal excitation, iGSE reduces analytically to the
    # Steinmetz form P_vol = k · f^α · B_peak^β (see Venkatachalam 2002).
    # We're running a single-harmonic solve here, so we apply that per-element
    # with the *true* local peak of |B_vec(t)| over one period.
    #
    # For a 2-component harmonic vector B_vec(t) = Re(B̃·e^{jωt}) with
    # B̃ = B_re + j·B_im (each component has its own complex phasor),
    # |B_vec(t)|² = A·cos²(ωt) + B·sin²(ωt) - 2·C·sin(ωt)·cos(ωt)
    # with A = |B_re|², B = |B_im|², C = B_re · B_im (vector dot product).
    # The peak-over-t of |B_vec|² is
    #     max = (A+B)/2 + sqrt(((A-B)/2)² + C²)
    k = core_props.steinmetz_k
    alpha = core_props.steinmetz_alpha
    beta = core_props.steinmetz_beta
    # MAS Steinmetz temperature correction: ct = ct2·T² − ct1·T + ct0
    ct = (
        core_props.steinmetz_ct2 * temperature ** 2
        - core_props.steinmetz_ct1 * temperature
        + core_props.steinmetz_ct0
    )
    ct = max(ct, 0.0)
    # Use NODAL quadrature: evaluate p_vol(B) at each node of the triangle,
    # then average. Since p_vol ∝ B^β with β > 2, evaluating at nodes (where
    # B is sharper) and averaging is closer to ∫ B^β dA than B_avg^β.
    A_n = Br[:, 0] ** 2 + Br[:, 1] ** 2
    B_n = Bi[:, 0] ** 2 + Bi[:, 1] ** 2
    C_n = Br[:, 0] * Bi[:, 0] + Br[:, 1] * Bi[:, 1]
    half_sum_n = 0.5 * (A_n + B_n)
    half_diff_n = 0.5 * (A_n - B_n)
    R_n = np.sqrt(half_diff_n ** 2 + C_n ** 2)
    B_peak_node = np.sqrt(np.clip(half_sum_n + R_n, 0.0, None))
    # Cap per-node B at the 95th percentile of nodal values inside the core,
    # to prevent 1/r singularities near point-like wires in 2D Cartesian mode
    # from blowing up the iGSE volume integral (β ≈ 2.74). 95% is aggressive
    # but needed because even 0.5% of nodes near wires can carry B ≫ core avg.
    core_nodes = np.unique(tris[core_mask].ravel()) if core_mask.any() else np.array([], dtype=int)
    if len(core_nodes) > 10:
        B_core_cap = float(np.percentile(B_peak_node[core_nodes], 95.0))
        B_peak_node = np.minimum(B_peak_node, B_core_cap)
    p_node = ct * k * (frequency ** alpha) * (B_peak_node ** beta)
    # Triangle-wise average of nodal p_vol
    p_tri = (p_node[tris[:, 0]] + p_node[tris[:, 1]] + p_node[tris[:, 2]]) / 3.0
    P_core_iGSE = float((p_tri[core_mask] * dV[core_mask]).sum())
    B_peak_elem = np.sqrt(0.5 * (A_n[tris[:, 0]] + A_n[tris[:, 1]] + A_n[tris[:, 2]]) / 3.0 +
                          0.5 * (B_n[tris[:, 0]] + B_n[tris[:, 1]] + B_n[tris[:, 2]]) / 3.0)  # informational only

    return SolveResults(
        L_m=float(L_m),
        P_cu=P_cu,
        P_core_iGSE=P_core_iGSE,
        P_core_eddy=P_core_eddy,
        B_peak_core=B_peak_core,
        energy_method_L=float(L_m_energy),
        P_cu_per_body=P_cu_per_body or None,
        P_cu_source=p_cu_source,
    )


def _b_from_az_cartesian(
    pts: np.ndarray, tris: np.ndarray, Az: np.ndarray
) -> np.ndarray:
    """Compute Cartesian 2D B-field (Bx, By) from nodal Az.

    Bx = dAz/dy,  By = -dAz/dx  (constant per triangle, then area-averaged to nodes).
    """
    p0 = pts[tris[:, 0]]
    p1 = pts[tris[:, 1]]
    p2 = pts[tris[:, 2]]
    a0 = Az[tris[:, 0]]
    a1 = Az[tris[:, 1]]
    a2 = Az[tris[:, 2]]

    dx1 = p1[:, 0] - p0[:, 0]
    dy1 = p1[:, 1] - p0[:, 1]
    dx2 = p2[:, 0] - p0[:, 0]
    dy2 = p2[:, 1] - p0[:, 1]
    det = dx1 * dy2 - dx2 * dy1
    det = np.where(np.abs(det) < 1e-30, 1e-30, det)

    da1 = a1 - a0
    da2 = a2 - a0

    daz_dx = (da1 * dy2 - da2 * dy1) / det
    daz_dy = (-da1 * dx2 + da2 * dx1) / det

    Bx_tri = daz_dy
    By_tri = -daz_dx
    area = 0.5 * np.abs(det)

    n_nodes = pts.shape[0]
    B_nodes = np.zeros((n_nodes, 2), dtype=np.float64)
    weight = np.zeros(n_nodes, dtype=np.float64)
    for i in range(3):
        nodes = tris[:, i]
        B_nodes[nodes, 0] += Bx_tri * area
        B_nodes[nodes, 1] += By_tri * area
        weight[nodes] += area
    weight = np.where(weight < 1e-30, 1e-30, weight)
    B_nodes[:, 0] /= weight
    B_nodes[:, 1] /= weight
    return B_nodes


def compute_results_transient(
    vtu_paths: list[Path],
    core_props: "CoreProps",
    wire_props: "WireProps",
    frequency: float,
    I_peak: float,
    body_name_to_tag: dict[str, int],
    temperature: float = 25.0,
    turn_polarity: dict[str, float] | None = None,
    I_of_t: list[float] | None = None,
    lm_polarity: dict[str, float] | None = None,
    turn_n_parallels: dict[str, int] | None = None,
    coordinate_system: str = "Axi Symmetric",
    component_depth: float = 1.0,
) -> SolveResults:
    """Post-process a list of transient VTU files (one per saved timestep).

    Args:
        vtu_paths:  sorted list of VTU files covering exactly ONE period
                    (the warm-up period should already be excluded).
        I_of_t:     time-series of applied current [A] at each timestep.
                    If None, a sinusoidal I_peak*sin(...) is reconstructed.
    """
    n = len(vtu_paths)
    if n == 0:
        raise ValueError("No VTU files provided")

    dt = 1.0 / (frequency * n)  # step size ≈ T/n_steps
    T = 1.0 / frequency

    # ---------- Read all timesteps into arrays ----------
    # First pass: get mesh topology (constant across steps)
    m0 = meshio.read(vtu_paths[0])
    pts, tris, area, centroid, dV, _ = _triangles_and_centroids(m0, coordinate_system, component_depth)
    n_nodes = pts.shape[0]
    n_tri = tris.shape[0]

    # Read true body IDs from Elmer mesh.elements (VTU GeometryIds are unreliable)
    mesh_dir = vtu_paths[0].parent
    elements_file = mesh_dir / "mesh.elements"
    tags = _read_elmer_body_ids(elements_file, n_tri)

    # B[step, node, 2] and JH[step, node]
    B_all = np.zeros((n, n_nodes, 2), dtype=np.float64)
    JH_all = np.zeros((n, n_nodes), dtype=np.float64)
    Az_all = np.zeros((n, n_nodes), dtype=np.float64)

    is_cartesian = coordinate_system.lower() in ("cartesian", "cartesian 2d")

    for i, p in enumerate(vtu_paths):
        mi = meshio.read(p)
        B_field = mi.point_data.get("magnetic flux density")
        if B_field is None:
            B_field = mi.point_data.get("Magnetic Flux Density")
        if B_field is not None:
            B_all[i] = np.asarray(B_field)[:, :2]
        # Fallback: Elmer's MagnetoDynamicsCalcFields writes zero B in Cartesian 2D.
        # Reconstruct B from Az gradients numerically.
        if is_cartesian and np.max(np.abs(B_all[i])) < 1e-20:
            Az = mi.point_data.get("az")
            if Az is None:
                Az = mi.point_data.get("Az")
            if Az is not None:
                Az_arr = np.asarray(Az).ravel()
                B_all[i] = _b_from_az_cartesian(pts, tris, Az_arr)
        JH = mi.point_data.get("joule heating")
        if JH is None:
            JH = mi.point_data.get("Joule Heating")
        if JH is not None:
            JH_all[i] = np.asarray(JH).ravel()
        Az = mi.point_data.get("az")
        if Az is None:
            Az = mi.point_data.get("Az")
        if Az is not None:
            Az_all[i] = np.asarray(Az).ravel()

    # ---------- Body masks ----------
    def body_mask(name: str) -> np.ndarray:
        tag = body_name_to_tag.get(name)
        if tag is None:
            return np.zeros(n_tri, dtype=bool)
        return tags == tag

    core_names = [nm for nm in body_name_to_tag if nm.startswith("core_")]
    turn_names = [nm for nm in body_name_to_tag if nm.startswith("turn_")]

    core_mask = np.zeros(n_tri, dtype=bool)
    for nm in core_names:
        core_mask |= body_mask(nm)
    turn_mask = np.zeros(n_tri, dtype=bool)
    for nm in turn_names:
        turn_mask |= body_mask(nm)

    r_c = centroid[:, 0]

    # ---------- Current time-series ----------
    if I_of_t is None:
        # Reconstruct from sinusoidal assumption
        t_arr = np.arange(n) * dt
        I_of_t = (I_peak * np.sin(2.0 * math.pi * frequency * t_arr)).tolist()
    I_arr = np.asarray(I_of_t)

    # ---------- L_m: flux linkage at peak-current timestep ----------
    peak_idx = int(np.argmax(np.abs(I_arr)))
    I_at_peak = I_arr[peak_idx]
    # For L_m, use lm_polarity if provided (e.g. primary-only=+1, rest=0).
    # This ensures we integrate Az * J over the driven winding only, so the
    # result is the open-circuit inductance of that winding — not leakage.
    _lm_pol = lm_polarity if lm_polarity is not None else turn_polarity

    if abs(I_at_peak) < 1e-30:
        L_m = 0.0
    else:
        Az_peak = Az_all[peak_idx]  # nodal
        Az_t_peak = (Az_peak[tris[:, 0]] + Az_peak[tris[:, 1]] + Az_peak[tris[:, 2]]) / 3.0
        contrib = 0.0
        for nm in turn_names:
            mk = body_mask(nm)
            if not mk.any():
                continue
            if _lm_pol is not None and nm in _lm_pol:
                polarity = _lm_pol[nm]
            else:
                polarity = 1.0
            # The drive in run_elmer multiplies I_body by the _minus leg sign, so
            # mirror it here (as compute_results does unconditionally). _lm_pol is a
            # winding *selector* (1/0), NOT a signed map, so without this flip the
            # ±A_z contributions of a split turn's two legs cancel and L_m collapses.
            if nm.endswith("_minus"):
                polarity = -polarity
            if polarity == 0.0:
                continue
            n_par = (turn_n_parallels or {}).get(nm, 1)
            if is_cartesian:
                turn_area_phys = dV[mk].sum() / max(component_depth, 1e-12)
            else:
                turn_area_phys = dV[mk].sum() / (2.0 * math.pi * max(r_c[mk].mean(), 1e-12))
            J0 = (abs(I_at_peak) / max(n_par, 1) / max(turn_area_phys, 1e-30)) * polarity
            contrib += float((Az_t_peak[mk] * J0 * dV[mk]).sum())
        L_m = abs(contrib) / (I_at_peak ** 2)

    # ---------- P_cu: time-averaged Joule heating in turn regions ----------
    # JH_all[step, node] already integrated by Elmer with real σ in wire
    # (for stranded coil σ=0, we compute J²/σ analytically from imposed J(t))
    # Since we use stranded coil (σ_wire=0 in SIF), Elmer's JH=0 in turns.
    # We compute it analytically from the imposed current waveform.
    P_cu_steps = np.zeros(n)
    sigma_wire = wire_props.sigma
    for nm in turn_names:
        mk = body_mask(nm)
        if not mk.any():
            continue
        n_par = (turn_n_parallels or {}).get(nm, 1)
        if is_cartesian:
            turn_area_phys = dV[mk].sum() / max(component_depth, 1e-12)
        else:
            turn_area_phys = dV[mk].sum() / (2.0 * math.pi * max(r_c[mk].mean(), 1e-12))
        dV_turn = dV[mk].sum()
        for step in range(n):
            J0 = I_arr[step] / max(n_par, 1) / max(turn_area_phys, 1e-30)
            P_cu_steps[step] += (J0 ** 2) / sigma_wire * dV_turn
    P_cu = float(np.mean(P_cu_steps))

    # ---------- Core eddy from Elmer JH (core has real σ) ----------
    JH_t_all = (JH_all[:, tris[:, 0]] + JH_all[:, tris[:, 1]] + JH_all[:, tris[:, 2]]) / 3.0
    P_core_eddy = float(np.mean(
        np.einsum('st,t->s', JH_t_all[:, core_mask], dV[core_mask])
    ))

    # ---------- Peak B in core ----------
    B_mag2_all = B_all[:, :, 0] ** 2 + B_all[:, :, 1] ** 2  # (n, n_nodes)
    B_mag_tri = (
        B_mag2_all[:, tris[:, 0]] + B_mag2_all[:, tris[:, 1]] + B_mag2_all[:, tris[:, 2]]
    ) / 3.0  # (n, n_tri)
    if core_mask.any():
        # Match the harmonic path: 95th percentile over the core cells (and time
        # steps) rather than the strict max, to suppress 1/r B hotspots at
        # point-like wires in 2D Cartesian mode that otherwise blow up iGSE.
        core_B2 = B_mag_tri[:, core_mask]
        if core_B2.size > 10:
            B_peak_core = float(np.sqrt(np.percentile(core_B2, 95.0)))
        else:
            B_peak_core = float(np.sqrt(np.max(core_B2)))
    else:
        B_peak_core = 0.0

    # ---------- iGSE core loss from B(t) history ----------
    # Per element (triangle), compute |B(t)| scalar from nodal means, then apply
    # full iGSE: P_vol = (1/T) ∫ k_i |dB/dt|^α · ΔB^(β-α) dt
    k = core_props.steinmetz_k
    alpha = core_props.steinmetz_alpha
    beta = core_props.steinmetz_beta
    ct = (
        core_props.steinmetz_ct2 * temperature ** 2
        - core_props.steinmetz_ct1 * temperature
        + core_props.steinmetz_ct0
    )
    ct = max(ct, 0.0)

    # Compute k_i from Steinmetz k (Venkatachalam 2002, eq. 9):
    #   k_i = k / (2^β · π^(α-1) · ∫₀^π |sin θ|^α dθ)
    # This guarantees that for sinusoidal B(t)=B_pk·sin(ωt), iGSE reduces
    # exactly to the Steinmetz formula k · f^α · B_pk^β.
    # The integral ∫₀^π (sin θ)^α dθ = sqrt(π) · Γ((α+1)/2) / Γ((α/2+1))
    try:
        from scipy.special import gamma as _gamma
        _integral_sin = math.sqrt(math.pi) * _gamma((alpha + 1) / 2) / _gamma(alpha / 2 + 1)
    except ImportError:
        _integral_sin = math.sqrt(math.pi) * math.gamma((alpha + 1) / 2) / math.gamma(alpha / 2 + 1)
    k_i = k / (2.0 ** beta * math.pi ** (alpha - 1) * _integral_sin)
    # Temperature correction applies to k_i the same way as k
    k_i_T = k_i * ct

    core_tri_idx = np.where(core_mask)[0]  # indices of core triangles
    if core_tri_idx.size > 0:
        # B(t) scalar per element: average nodal |B| magnitudes
        # B_all[step, node, 2] -> B_mag2_all[step, node]
        # Triangle mean: B_mag_t[step, tri]
        B_mag_t_core = np.sqrt(np.maximum(B_mag_tri[:, core_tri_idx], 0.0))  # (n, n_core_tri)

        # ΔB per element (peak-to-peak swing / 2 for iGSE)
        B_max_e = np.max(B_mag_t_core, axis=0)
        B_min_e = np.min(B_mag_t_core, axis=0)
        delta_B = B_max_e - B_min_e  # (n_core_tri,)

        # dB/dt via central differences (periodic wrap)
        B_next = np.roll(B_mag_t_core, -1, axis=0)
        B_prev = np.roll(B_mag_t_core, +1, axis=0)
        dBdt = (B_next - B_prev) / (2.0 * dt)  # (n, n_core_tri)

        # iGSE integrand: k_i_T * |dB/dt|^α * ΔB^(β-α) * dt, summed over time
        delta_B_safe = np.maximum(delta_B, 1e-20)[np.newaxis, :]
        integrand = k_i_T * (np.abs(dBdt) ** alpha) * (delta_B_safe ** (beta - alpha))
        # Time average: (1/T) Σ integrand[step] * dt = mean(integrand)
        P_vol_per_tri = np.mean(integrand, axis=0)  # (n_core_tri,)

        # Volume-weighted sum
        P_core_iGSE = float(np.dot(P_vol_per_tri, dV[core_tri_idx]))
    else:
        P_core_iGSE = 0.0

    # Energy-based L (at peak timestep, for sanity)
    mu_elem = np.where(core_mask, MU0 * core_props.mu_r_initial, MU0)
    B_peak_t = B_mag_tri[peak_idx]  # (n_tri,)
    W_mag = float(np.sum(B_peak_t / (2.0 * mu_elem) * dV))
    L_m_energy = 2.0 * W_mag / max(I_at_peak ** 2, 1e-30)

    return SolveResults(
        L_m=float(L_m),
        P_cu=P_cu,
        P_core_iGSE=P_core_iGSE,
        P_core_eddy=P_core_eddy,
        B_peak_core=B_peak_core,
        energy_method_L=float(L_m_energy),
    )


EPS0 = 8.8541878128e-12


def parse_capacitance_matrix(
    elmer_stdout: str, winding_order: list[str]
) -> dict[str, dict[str, float]]:
    """Parse the Maxwell capacitance matrix that Elmer's StatElecSolver prints
    via `FinalizeLumpedMatrix` lines when Constraint Modes Lumped = True.

    Each line looks like:
        FinalizeLumpedMatrix:   i  j  <value>
    with i, j integer 1-based indices and value in F (Permittivity Of Vacuum
    default). Only the upper triangle is printed when Constraint Modes Matrix
    Symmetric = True; mirror it to the lower triangle.
    """
    import re as _re
    n = len(winding_order)
    C = np.zeros((n, n), dtype=float)
    pattern = _re.compile(
        r"FinalizeLumpedMatrix:\s+(\d+)\s+(\d+)\s+([-+\deE.]+)"
    )
    for match in pattern.finditer(elmer_stdout):
        i = int(match.group(1)) - 1
        j = int(match.group(2)) - 1
        val = float(match.group(3))
        if i < n and j < n:
            C[i, j] = val
            C[j, i] = val
    out: dict[str, dict[str, float]] = {}
    for i, wi in enumerate(winding_order):
        out[wi] = {wj: float(C[i, j]) for j, wj in enumerate(winding_order)}
    return out


def _read_vtu_with_vtk(vtu_path: Path):
    """Fallback VTU reader using vtk when meshio chokes on higher-order fields."""
    import vtk

    reader = vtk.vtkXMLUnstructuredGridReader()
    reader.SetFileName(str(vtu_path))
    reader.Update()
    grid = reader.GetOutput()

    pts = np.array(grid.GetPoints().GetData())
    tris = []
    for i in range(grid.GetNumberOfCells()):
        cell = grid.GetCell(i)
        if cell.GetCellType() == 5:  # VTK_TRIANGLE
            tri = [cell.GetPointId(j) for j in range(3)]
            tris.append(tri)
    tris = np.array(tris, dtype=int)

    pd = grid.GetPointData()
    w_arr = pd.GetArray("electric energy density")
    w = np.array([w_arr.GetValue(i) for i in range(w_arr.GetNumberOfTuples())])
    return pts, tris, w


def compute_c_stray(vtu_path: Path, coordinate_system: str = "Axi Symmetric", component_depth: float = 1.0) -> float:
    """C_stray = 2·W_e/V² with V=1 V set in the SIF.

    Uses Elmer's `electric energy density` nodal field (= (ε/2)|E|² with
    the per-body ε already applied), integrated in the axisymmetric volume.
    """
    try:
        m = meshio.read(vtu_path)
        pts, tris, area, centroid, dV, _ = _triangles_and_centroids(m, coordinate_system, component_depth)
        w = np.asarray(m.point_data["electric energy density"]).ravel()
    except ValueError:
        # meshio fails when Elmer writes higher-order fields with mismatching
        # node counts (e.g. StatElecSolver on some meshes). Fall back to vtk.
        pts, tris, w = _read_vtu_with_vtk(vtu_path)
        p0 = pts[tris[:, 0]]
        p1 = pts[tris[:, 1]]
        p2 = pts[tris[:, 2]]
        area = 0.5 * np.linalg.norm(np.cross(p1 - p0, p2 - p0), axis=1)
        centroid = (p0 + p1 + p2) / 3.0
        if coordinate_system.lower() in ("cartesian", "cartesian 2d"):
            dV = area * component_depth
        else:
            dV = 2.0 * math.pi * centroid[:, 0] * area

    w_t = (w[tris[:, 0]] + w[tris[:, 1]] + w[tris[:, 2]]) / 3.0
    W_e = float(np.sum(w_t * dV))
    V = 1.0
    return 2.0 * W_e / V ** 2
