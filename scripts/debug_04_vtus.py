import sys
from pathlib import Path
import numpy as np
import meshio

ROOT = Path("/home/alf/OpenMagnetics/FEM")
sys.path.insert(0, str(ROOT))

from fem_mas.postprocess import _triangles_and_centroids, _read_elmer_body_ids
from fem_mas.elmer_writer import parse_elmer_mesh_bodies

for subdir in ["pri_only/mesh", "load_coupled/mesh"]:
    vtu_path = ROOT / "scratch" / "elmer" / subdir / "case_t0001.vtu"
    if not vtu_path.exists():
        continue
    mesh_dir = vtu_path.parent
    print(f"\n=== {subdir} ===")
    
    phys_to_body, _ = parse_elmer_mesh_bodies(mesh_dir)
    m = meshio.read(vtu_path)
    pts, tris, area, centroid, dV, _ = _triangles_and_centroids(m)
    tags = _read_elmer_body_ids(mesh_dir / "mesh.elements", len(tris))
    
    pd = {k.lower(): v for k, v in m.point_data.items()}
    J_re = np.asarray(pd["current density re"])[:, 2]
    J_im = np.asarray(pd["current density im"])[:, 2]
    J_mag = np.sqrt(J_re**2 + J_im**2)
    JH = np.asarray(pd["joule heating"]).ravel()
    
    J_mag_t = (J_mag[tris[:, 0]] + J_mag[tris[:, 1]] + J_mag[tris[:, 2]]) / 3.0
    JH_t = (JH[tris[:, 0]] + JH[tris[:, 1]] + JH[tris[:, 2]]) / 3.0
    
    Br = np.asarray(pd["magnetic flux density re"])[:, :2]
    Bi = np.asarray(pd["magnetic flux density im"])[:, :2]
    Br_t = (Br[tris[:, 0]] + Br[tris[:, 1]] + Br[tris[:, 2]]) / 3.0
    Bi_t = (Bi[tris[:, 0]] + Bi[tris[:, 1]] + Bi[tris[:, 2]]) / 3.0
    B_mag2 = Br_t[:, 0]**2 + Br_t[:, 1]**2 + Bi_t[:, 0]**2 + Bi_t[:, 1]**2
    
    core_mask = np.zeros(len(tags), dtype=bool)
    turn_mask = np.zeros(len(tags), dtype=bool)
    for name, tag in phys_to_body.items():
        if name.startswith("core_"):
            core_mask |= tags == tag
        elif name.startswith("turn_"):
            turn_mask |= tags == tag
    
    if core_mask.any():
        print(f"B_peak_core = {float(np.sqrt(np.max(B_mag2[core_mask])))*1e3:.3f} mT")
        print(f"B_mean_core = {float(np.sqrt(np.mean(B_mag2[core_mask])))*1e3:.3f} mT")
    
    P_cu = float((JH_t[turn_mask] * dV[turn_mask]).sum())
    P_core_eddy = float((JH_t[core_mask] * dV[core_mask]).sum())
    print(f"P_cu = {P_cu*1e6:.3f} µW")
    print(f"P_core_eddy = {P_core_eddy*1e6:.3f} µW")
    
    for name in ["turn_Primary_0_plus", "turn_Secondary 12V_18_plus", "turn_Secondary 3.3V_38_plus"]:
        tag = phys_to_body.get(name)
        if tag is None:
            continue
        mask = tags == tag
        if not mask.any():
            continue
        I_complex_re = (J_re[tris[:, 0]] + J_re[tris[:, 1]] + J_re[tris[:, 2]])[mask].mean() * area[mask].sum() / 3.0 * 3.0
        # Better: use average J * area
        J_avg = J_mag_t[mask].mean()
        A = area[mask].sum()
        I_est = J_avg * A
        power = (JH_t[mask] * dV[mask]).sum()
        print(f"  {name}: J_avg={J_avg:.3e} A/m², I_est={I_est:.3e} A, power={power*1e6:.3f} µW")
