"""Smoke test: load MAS -> autocomplete -> MVB -> list solids."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, "/home/alf/OpenMagnetics/MVB/src")

from fem_mas.mas_loader import load_mas
from OpenMagneticsVirtualBuilder.builder import Builder


def main() -> None:
    mas_path = ROOT / "tests" / "data" / "test_inductor.mas.json"
    mas = load_mas(mas_path)
    print("MAS top keys:", list(mas.keys()))
    core = mas["magnetic"]["core"]
    print("core keys:", list(core.keys()))
    geom = core.get("geometricalDescription")
    print("n geometrical pieces:", len(geom) if geom else None)
    coil = mas["magnetic"]["coil"]
    print("coil keys:", list(coil.keys()))
    print("n turns:", len(coil.get("turnsDescription", [])))

    pieces = Builder().get_magnetic(
        mas["magnetic"],
        project_name="fem_test",
        export_files=False,
        include_bobbin=False,
        include_residual_gaps=False,
    )
    print("type(pieces):", type(pieces).__name__)
    print("n pieces:", len(pieces) if pieces is not None else None)
    for i, p in enumerate(pieces or []):
        try:
            solids = p.val().Solids()
            bb = solids[0].BoundingBox() if solids else None
            info = (
                f"  [{i}] type={type(p).__name__} nsolids={len(solids)}"
                + (
                    f" bbox=({bb.xmin:.4f},{bb.ymin:.4f},{bb.zmin:.4f})->"
                    f"({bb.xmax:.4f},{bb.ymax:.4f},{bb.zmax:.4f})"
                    if bb is not None
                    else ""
                )
            )
        except Exception as e:
            info = f"  [{i}] type={type(p).__name__} err={e!r}"
        print(info)


if __name__ == "__main__":
    main()
