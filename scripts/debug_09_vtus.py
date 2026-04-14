import sys
from pathlib import Path
import numpy as np
import meshio

ROOT = Path("/home/alf/OpenMagnetics/FEM")
sys.path.insert(0, str(ROOT))

from fem_mas.postprocess import _triangles_and_centroids, _read_elmer_body_ids
from fem_mas.elmer_writer import parse_elmer_mesh_bodies

for subdir, label in [
    ("mesh", "Main solve (balanced OP)"),
    ("pri_only/mesh", "Primary-only solve"),
    ("load_coupled/mesh", "Load-coupled solve"),
]:
    vtu_path = ROOT / "scratch" / "elmer" / subdir / "case_t0001.vtu"
    if not vtu_path.exists():
        continue
    mesh_dir = vtu_path.parent
    print(f"\n=== {label} ===")
    
    phys_to_body, _ = parse_elmer_mesh_bodies(mesh_dir)
    m = meshio.read(vtu_path)
    pts, tris, area, centroid, dV, _ = _triangles_and_centroids(m)
    tags = _read_elmer_body_ids(mesh_dir / "mesh.elements", len(tris))
    
    pd = {k.lower(): v for k, v in m.point_data.items()}
    Br = np.asarray(pd["magnetic flux density re"])[:, :2]
    Bi = np.asarray(pd["magnetic flux density im"])[:, :2]
    Br_t = (Br[tris[:, 0]] + Br[tris[:, 1]] + Br[tris[:, 2]]) / 3.0
    Bi_t = (Bi[tris[:, 0]] + Bi[tris[:, 1]] + Bi[tris[:, 2]]) / 3.0
    B_mag2 = Br_t[:, 0]**2 + Br_t[:, 1]**2 + Bi_t[:, 0]**2 + Bi_t[:, 1]**2
    
    core_mask = np.zeros(len(tags), dtype=bool)
    for name, tag in phys_to_body.items():
        if name.startswith("core_"):
            core_mask |= tags == tag
    
    if core_mask.any():
        B_peak = float(np.sqrt(np.max(B_mag2[core_mask])))
        B_mean = float(np.sqrt(np.mean(B_mag2[core_mask])))
        print(f"  B_peak = {B_peak*1e3:.1f} mT")
        print(f"  B_rms_mean = {B_mean*1e3:.1f} mT")
    
    JH = np.asarray(pd["joule heating"]).ravel()
    JH_t = (JH[tris[:, 0]] + JH[tris[:, 1]] + JH[tris[:, 2]]) / 3.0
    turn_mask = np.zeros(len(tags), dtype=bool)
    for name, tag in phys_to_body.items():
        if name.startswith("turn_"):
            turn_mask |= tags == tag
    
    P_cu = float((JH_t[turn_mask] * dV[turn_mask]).sum())
    P_core_eddy = float((JH_t[core_mask] * dV[core_mask]).sum())
    print(f"  P_cu = {P_cu*1e6:.1f} µW")
    print(f"  P_core_eddy = {P_core_eddy*1e6:.1f} µW")
