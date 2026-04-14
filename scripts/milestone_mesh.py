"""Milestone: MAS -> MVB -> 2D section -> gmsh mesh with skin-depth refinement."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, "/home/alf/OpenMagnetics/MVB/src")

from fem_mas.mas_loader import load_mas, load_wire_material
from fem_mas.geometry import build_tagged_solids
from fem_mas.section2d import section_solids_xy
from fem_mas.meshing import build_mesh


def _wire_sigma_from_mas(mas: dict) -> float:
    """Pull wire conductivity (S/m) from the first winding's wire material.

    Wire material sits in coil.functionalDescription[0].wire after autocomplete.
    """
    wire = mas["magnetic"]["coil"]["functionalDescription"][0]["wire"]
    if isinstance(wire, str):
        raise RuntimeError("Wire should be resolved to a dict after mas_autocomplete")
    mat = wire.get("material")
    if isinstance(mat, str):
        mat = load_wire_material(mat)
    # Resistivity is stored as a temperature-dependent dict typically:
    # { "resistivity": [{"value": 1.72e-8, "temperature": 20}], ... }
    res = mat.get("resistivity")
    if isinstance(res, list) and res:
        rho = float(res[0]["value"])
    elif isinstance(res, dict):
        rho = float(res["referenceValue"])
    else:
        rho = float(res)
    return 1.0 / rho


def main() -> None:
    mas_path = ROOT / "tests" / "data" / "test_inductor.mas.json"
    out_dir = ROOT / "scratch"

    mas = load_mas(mas_path)
    freq = float(
        mas["inputs"]["operatingPoints"][0]["excitationsPerWinding"][0]["frequency"]
    )
    sigma = _wire_sigma_from_mas(mas)
    print(f"[mas] frequency = {freq:.1f} Hz")
    print(f"[mas] wire conductivity = {sigma:.3e} S/m")

    tagged = build_tagged_solids(mas, include_bobbin=False)
    print(f"[geom] tagged solids: {[(t.role, t.index) for t in tagged]}")

    faces = section_solids_xy(tagged)
    print(f"[section] produced {len(faces)} 2D faces")
    for tf in faces:
        bb = tf.face.BoundingBox()
        print(
            f"   - {tf.role}_{tf.index}_s{tf.sub}"
            f" area={tf.face.Area():.3e}"
            f" x=[{bb.xmin:.4f},{bb.xmax:.4f}]"
            f" y=[{bb.ymin:.4f},{bb.ymax:.4f}]"
        )

    diag = build_mesh(
        tagged_faces=faces,
        frequency=freq,
        wire_sigma=sigma,
        output_dir=out_dir,
        base_name="milestone",
    )

    print("---- milestone diagnostics ----")
    print(f"frequency       = {diag.frequency:.1f} Hz")
    print(f"skin depth      = {diag.skin_depth*1e6:.2f} um")
    print(f"first layer     = {diag.first_layer*1e6:.2f} um")
    print("conductor elements per region:")
    for name, n in diag.conductor_elem_counts.items():
        print(f"  {name}: {n}")
    print(f"mesh file : {diag.msh_path}")
    print(f"png       : {diag.png_path}")


if __name__ == "__main__":
    main()
