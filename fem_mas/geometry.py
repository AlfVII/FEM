"""Call MVB in-memory and keep per-part solids with role tags."""
from __future__ import annotations
import sys
from dataclasses import dataclass
from typing import Any

sys.path.insert(0, "/home/alf/OpenMagnetics/MVB/src")

from OpenMagneticsVirtualBuilder.builder import Builder


@dataclass
class TaggedSolid:
    role: str            # "core", "turn", "bobbin"
    index: int           # per-role index (core_0, turn_3, ...)
    winding: str | None  # winding name for turns; None otherwise
    workplane: Any       # cq.Workplane
    parallel: int = 0    # parallel strand index within the turn (0-based)


def build_tagged_solids(mas: dict, include_bobbin: bool = False) -> list[TaggedSolid]:
    """Run MVB.get_magnetic and attach role/index tags.

    MVB returns pieces in the order: [core_pieces..., bobbin?, turn_pieces...].
    We reconstruct tags by counting the same structure MVB builds internally.
    """
    magnetic = mas["magnetic"]
    pieces = Builder().get_magnetic(
        magnetic,
        project_name="fem",
        export_files=False,
        include_bobbin=include_bobbin,
        include_residual_gaps=False,
    )
    if pieces is None:
        raise RuntimeError("MVB.get_magnetic returned None")

    core_geom = magnetic["core"].get("geometricalDescription", [])
    n_core = sum(1 for g in core_geom if g["type"] in ("half set", "toroidal"))

    turns = magnetic["coil"].get("turnsDescription", [])
    n_turns = len(turns)

    n_bobbin = 1 if (include_bobbin and len(pieces) == n_core + 1 + n_turns) else 0

    tagged: list[TaggedSolid] = []
    idx = 0
    for i in range(n_core):
        tagged.append(TaggedSolid("core", i, None, pieces[idx]))
        idx += 1
    for i in range(n_bobbin):
        tagged.append(TaggedSolid("bobbin", i, None, pieces[idx]))
        idx += 1
    for i in range(n_turns):
        winding_name = turns[i].get("winding")
        parallel_idx = turns[i].get("parallel", 0)
        tagged.append(TaggedSolid("turn", i, winding_name, pieces[idx], parallel=parallel_idx))
        idx += 1

    if idx != len(pieces):
        raise RuntimeError(
            f"MVB returned {len(pieces)} pieces but tagging expected {idx} "
            f"(n_core={n_core}, n_bobbin={n_bobbin}, n_turns={n_turns})"
        )
    return tagged
