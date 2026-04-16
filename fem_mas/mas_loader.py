"""Load and fully populate a MAS file via PyOpenMagnetics, and resolve materials."""
from __future__ import annotations
import json
import os
from pathlib import Path
from typing import Any

from PyOpenMagnetics import PyOpenMagnetics as PyOM

_MAS_DATA_DIR = Path("/home/alf/OpenMagnetics/MAS/data")


def _load_ndjson_by_name(path: Path, name: str) -> dict[str, Any]:
    with path.open() as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            obj = json.loads(line)
            if obj.get("name") == name:
                return obj
    raise KeyError(f"Material {name!r} not found in {path}")


def load_core_material(name: str) -> dict[str, Any]:
    return _load_ndjson_by_name(_MAS_DATA_DIR / "core_materials.ndjson", name)


def load_wire_material(name: str) -> dict[str, Any]:
    return _load_ndjson_by_name(_MAS_DATA_DIR / "wire_materials.ndjson", name)


def load_insulation_material(name: str) -> dict[str, Any]:
    return _load_ndjson_by_name(
        _MAS_DATA_DIR / "insulation_materials.ndjson", name
    )


def is_planar(mas: dict[str, Any]) -> bool:
    """Return True if any winding uses planar wire type (wire.type == 'planar').

    Mirrors MKF's Coil::is_planar() which checks wire type, not wiringTechnology.
    The MAS wiringTechnology group field ('Printed') is a separate concept but
    planar wire type is the reliable indicator for PCB-spiral windings.
    """
    for winding in mas.get("magnetic", {}).get("coil", {}).get("functionalDescription", []):
        wire = winding.get("wire", {})
        if isinstance(wire, dict) and wire.get("type", "").lower() == "planar":
            return True
    return False


def has_rectangular_central_column(mas: dict[str, Any]) -> bool:
    """Return True if the core's central column is rectangular (E/EQ/EL/EFD/U/C families).

    Axisymmetric 2D FEA treats the sectioned half-plane as a solid of revolution,
    which is only correct for round-post families (ER/ETD/EC/PQ/RM/P). For
    rectangular-post cores the revolved cylinder has the wrong cross-section area
    (π·(F/2)² vs F·C), so the pipeline should route these through Cartesian 2D.
    """
    columns = (mas.get("magnetic", {}).get("core", {})
               .get("processedDescription", {}).get("columns", [])) or []
    for col in columns:
        if col.get("type") == "central":
            return col.get("shape", "").lower() == "rectangular"
    return False


def central_column_depth(mas: dict[str, Any]) -> float | None:
    """Return the central column's depth (extent along the axis perpendicular to the
    Cartesian 2D cut plane). Used as the 2D extrusion depth for rectangular-post cores."""
    columns = (mas.get("magnetic", {}).get("core", {})
               .get("processedDescription", {}).get("columns", [])) or []
    for col in columns:
        if col.get("type") == "central":
            d = col.get("depth")
            return float(d) if d is not None else None
    return None


def load_mas(path: str | os.PathLike) -> dict[str, Any]:
    """Load a MAS JSON from disk and run PyMKF.mas_autocomplete.

    Returns a fully populated MAS dict with geometricalDescription, turnsDescription,
    processed bobbin, etc., ready to hand to MVB.
    """
    try:
        with open(path) as f:
            raw = json.load(f)
    except UnicodeDecodeError:
        with open(path, encoding="latin-1") as f:
            raw = json.load(f)
    # PyMKF requires "outputs" to be present even if empty
    if "outputs" not in raw:
        raw["outputs"] = []
    # Let PyOM process inputs first: it calculates harmonics, waveform RMS,
    # and fills in missing derived quantities (e.g. voltage from current).
    raw["inputs"] = PyOM.process_inputs(raw["inputs"])
    # Second arg is "simulate" (bool) in PyOpenMagnetics >= 1.3.6.
    # We skip the internal simulation (False) since FEM does its own solve.
    def _try_autocomplete(data):
        completed = PyOM.mas_autocomplete(data, False)
        if not isinstance(completed, dict):
            return None, f"non-dict result: {completed!r:.200}"
        # PyOpenMagnetics >= 1.3.6 wraps result in {"data": {...}}
        if "data" in completed and "magnetic" not in completed:
            inner = completed["data"]
            if not isinstance(inner, dict):
                return None, f"data field is not dict: {inner!r:.200}"
            completed = inner
        if "magnetic" not in completed:
            return None, f"no 'magnetic' key in result: {list(completed.keys())}"
        return completed, None

    completed, err = _try_autocomplete(raw)
    if completed is None and ("bobbin" in (err or "").lower() or "INVALID_BOBBIN" in (err or "")):
        # Retry with Dummy bobbin
        import copy
        raw2 = copy.deepcopy(raw)
        try:
            raw2["magnetic"]["coil"]["bobbin"] = "Dummy"
        except (KeyError, TypeError):
            pass
        completed, err = _try_autocomplete(raw2)

    if completed is None:
        raise RuntimeError(f"mas_autocomplete failed for {path}: {err}")
    return completed
