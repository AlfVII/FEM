import sys
from pathlib import Path
import numpy as np
import meshio

ROOT = Path("/home/alf/OpenMagnetics/FEM")
sys.path.insert(0, str(ROOT))

from fem_mas.postprocess import _triangles_and_centroids, _read_elmer_body_ids
from fem_mas.elmer_writer import parse_elmer_mesh_bodies

vtu_path = ROOT / "scratch" / "dc_test" / "elmer" / "mesh" / "case_t0001.vtu"
mesh_dir = vtu_path.parent

phys_to_body, _ = parse_elmer_mesh_bodies(mesh_dir)
m = meshio.read(vtu_path)
pts, tris, area, centroid, dV, _ = _triangles_and_centroids(m)
tags = _read_elmer_body_ids(mesh_dir / "mesh.elements", len(tris))

pd = {k.lower(): v for k, v in m.point_data.items()}

J_re = np.asarray(pd["current density re"])[:, 2]
J_im = np.asarray(pd["current density im"])[:, 2]
JH = np.asarray(pd["joule heating"]).ravel()

J_re_t = (J_re[tris[:, 0]] + J_re[tris[:, 1]] + J_re[tris[:, 2]]) / 3.0
J_im_t = (J_im[tris[:, 0]] + J_im[tris[:, 1]] + J_im[tris[:, 2]]) / 3.0
JH_t = (JH[tris[:, 0]] + JH[tris[:, 1]] + JH[tris[:, 2]]) / 3.0

sigma = 5.315e7

total_turn_power = 0.0
for name, tag in sorted(phys_to_body.items()):
    if not name.startswith("turn_"):
        continue
    mask = tags == tag
    if not mask.any():
        continue
    
    # Complex current via area integral
    I_re = (J_re_t[mask] * area[mask]).sum()
    I_im = (J_im_t[mask] * area[mask]).sum()
    I_mag = np.sqrt(I_re**2 + I_im**2)
    
    # Physical current via J*dV
    I_phys = (np.sqrt(J_re_t[mask]**2 + J_im_t[mask]**2) * dV[mask]).sum()
    
    # Power from JH
    power_JH = (JH_t[mask] * dV[mask]).sum()
    
    # Power from J^2/(2*sigma)
    J_mag_t = np.sqrt(J_re_t**2 + J_im_t**2)
    power_J = ((J_mag_t[mask]**2) / (2.0 * sigma) * dV[mask]).sum()
    
    # Geometry
    vol = dV[mask].sum()
    A_2d = area[mask].sum()
    r_mean = centroid[mask, 0].mean()
    R_dc = (2.0 * np.pi * r_mean) / (sigma * A_2d)
    
    print(f"{name:30s}: I_area={I_mag:.4f}A  I_phys={I_phys:.4f}A  P_JH={power_JH*1e6:8.1f}µW  P_J={power_J*1e6:8.1f}µW  R_dc={R_dc*1e3:.4f}mΩ")
    total_turn_power += power_JH

print(f"\nTotal turn power (JH) = {total_turn_power*1e6:.1f} µW")
print(f"Expected for I=1A peak sinusoidal: P = 0.5 * I_peak^2 * R_dc_total")
# R_dc_total from PyOM was 0.02868 Ω
print(f"Expected with R_dc_total=28.68mΩ: P = {0.5 * 1.0**2 * 0.02868 * 1e6:.1f} µW")
