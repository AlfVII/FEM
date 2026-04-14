"""Time the pipeline for N=1,2,5,10 turns on the same PQ 20/20 test."""
import copy
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, "/home/alf/OpenMagnetics/MVB/src")

from PyOpenMagnetics import PyOpenMagnetics as PyOM
from fem_mas.geometry import build_tagged_solids
from fem_mas.section2d import section_solids_xy
from fem_mas.meshing import build_mesh


def make_mas(n_turns: int) -> dict:
    raw = json.loads((ROOT / "tests" / "data" / "test_inductor.mas.json").read_text())
    raw["magnetic"]["coil"]["functionalDescription"][0]["numberTurns"] = n_turns
    result = PyOM.mas_autocomplete(raw, False)
    if "data" in result and "magnetic" not in result:
        result = result["data"]
    return result


def run(n: int) -> dict:
    t0 = time.perf_counter()
    mas = make_mas(n)
    t_mas = time.perf_counter() - t0

    t0 = time.perf_counter()
    tagged = build_tagged_solids(mas, include_bobbin=False)
    t_geom = time.perf_counter() - t0

    t0 = time.perf_counter()
    faces = section_solids_xy(tagged)
    t_sec = time.perf_counter() - t0

    freq = mas["inputs"]["operatingPoints"][0]["excitationsPerWinding"][0]["frequency"]
    sigma = 5.959e7  # copper, same as milestone

    t0 = time.perf_counter()
    diag = build_mesh(
        tagged_faces=faces,
        frequency=float(freq),
        wire_sigma=sigma,
        output_dir=ROOT / "scratch",
        base_name=f"bench_{n}T",
    )
    t_mesh = time.perf_counter() - t0

    return {
        "n": n,
        "n_faces": len(faces),
        "mas_s": t_mas,
        "geom_s": t_geom,
        "sec_s": t_sec,
        "mesh_s": t_mesh,
        "total_s": t_mas + t_geom + t_sec + t_mesh,
        "elems_per_cond": diag.conductor_elem_counts,
    }


def main():
    for n in [50, 100]:
        r = run(n)
        print(
            f"N={r['n']:2d}  faces={r['n_faces']:3d}  "
            f"mas={r['mas_s']:.2f}s  geom={r['geom_s']:.2f}s  "
            f"sec={r['sec_s']:.2f}s  mesh={r['mesh_s']:.2f}s  "
            f"total={r['total_s']:.2f}s  "
            f"cond_elems={sum(r['elems_per_cond'].values())}"
        )


if __name__ == "__main__":
    main()
