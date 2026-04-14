import sys
from pathlib import Path

import cadquery as cq

ROOT = Path("/home/alf/OpenMagnetics/FEM")
sys.path.insert(0, str(ROOT))
sys.path.insert(0, "/home/alf/OpenMagnetics/MVB/src")

from fem_mas.mas_loader import load_mas
from fem_mas.geometry import build_tagged_solids

out_dir = ROOT / "scratch" / "step_inspection"
out_dir.mkdir(parents=True, exist_ok=True)

examples = [
    ("/home/alf/OpenMagnetics/MAS/examples/02_flyback_efd25_3c95.json", "02_flyback"),
    ("/home/alf/OpenMagnetics/MAS/examples/04_forward_xfmr_e3216_n87.json", "04_forward"),
]

for mas_path, name in examples:
    print(f"\nProcessing {name} ...")
    mas = load_mas(mas_path)
    tagged = build_tagged_solids(mas, include_bobbin=False)

    # Export full 3D assembly as STEP
    assembly = cq.Assembly()
    colors = {"core": cq.Color("#c97"), "turn": cq.Color("#39c")}
    for ts in tagged:
        color = colors.get(ts.role, cq.Color("#888"))
        assembly.add(ts.workplane.val(), name=f"{ts.role}_{ts.index}", color=color)

    step_path = out_dir / f"{name}_3d.step"
    assembly.save(str(step_path))
    print(f"  Saved 3D STEP: {step_path}")
    print(f"  Total solids: {len(tagged)}")

    # Also inspect each solid type
    for i, ts in enumerate(tagged[:5]):
        val = ts.workplane.val()
        tname = type(val).__name__
        nsolids = len(val.Solids()) if hasattr(val, "Solids") else "n/a"
        nfaces = len(val.Faces()) if hasattr(val, "Faces") else "n/a"
        print(f"    [{i}] {ts.role}_{ts.index}: {tname}, solids={nsolids}, faces={nfaces}")
    if len(tagged) > 5:
        print(f"    ... and {len(tagged)-5} more")

print(f"\nAll STEP files written to: {out_dir}")
