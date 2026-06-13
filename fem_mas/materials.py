"""Resolve physical properties of core / wire / insulation materials from MAS.

Only the quantities the FEA pipeline actually needs:
- core: initial relative permeability, conductivity, iGSE Steinmetz (k, α, β, ct0, ct1, ct2)
- wire: conductivity
- insulation: relative permittivity
"""
from __future__ import annotations
from dataclasses import dataclass
from typing import Any


def _nearest_value(entries: list[dict[str, Any]], key: str, target: float) -> float:
    """Given a list like [{key: T, "value": v}, ...], return the value at T nearest to target."""
    if not entries:
        raise ValueError("Empty entries list")
    best = min(entries, key=lambda e: abs(float(e[key]) - target))
    return float(best["value"])


def _interp_by_temperature(entries: list[dict[str, Any]], target: float) -> float:
    """Linear interpolation of {key: T, "value": v} entries by temperature.

    Unlike _nearest_value this interpolates between tabulated temperatures so a
    resistivity given at, e.g., 20 C and 100 C is corrected to the operating
    temperature instead of snapping to the nearest table point (which silently
    drops the copper temperature coefficient, under-estimating P_cu by ~30% at
    100 C). Out-of-range targets clamp to the endpoint (single-entry tables
    cannot be corrected without a temperature coefficient, which is the data's
    own limitation, not a bug to paper over)."""
    if not entries:
        raise ValueError("Empty entries list")
    pts = sorted((float(e["temperature"]), float(e["value"])) for e in entries)
    if target <= pts[0][0]:
        return pts[0][1]
    if target >= pts[-1][0]:
        return pts[-1][1]
    for (t0, v0), (t1, v1) in zip(pts, pts[1:]):
        if t0 <= target <= t1:
            frac = (target - t0) / (t1 - t0)
            return v0 + frac * (v1 - v0)
    return pts[-1][1]


@dataclass
class CoreProps:
    name: str
    mu_r_initial: float      # from permeability.initial at the nearest temperature
    sigma: float             # S/m, derived from resistivity (1/rho)
    steinmetz_k: float
    steinmetz_alpha: float
    steinmetz_beta: float
    steinmetz_ct0: float
    steinmetz_ct1: float
    steinmetz_ct2: float


def _interp_by_frequency(entries: list[dict[str, Any]], target_hz: float) -> float | None:
    """Log-frequency linear interpolation of {frequency, value} entries.
    Returns None if entries is empty. Out-of-range → clamped to endpoint."""
    if not entries:
        return None
    pts = sorted((float(e["frequency"]), float(e["value"])) for e in entries
                 if e.get("frequency") is not None and e.get("value") is not None)
    if not pts:
        return None
    if target_hz <= pts[0][0]:
        return pts[0][1]
    if target_hz >= pts[-1][0]:
        return pts[-1][1]
    import math as _m
    lx = _m.log(target_hz)
    for (f0, v0), (f1, v1) in zip(pts, pts[1:]):
        if f0 <= target_hz <= f1:
            t = (lx - _m.log(f0)) / (_m.log(f1) - _m.log(f0))
            return v0 + t * (v1 - v0)
    return pts[-1][1]


def resolve_core(core_material: dict[str, Any], temperature: float, frequency: float) -> CoreProps:
    name = core_material.get("name", "?")

    # Relative permeability: prefer frequency-dependent real part from
    # permeability.complex.real (ferrite resonance can shift μ by 30-100% in
    # the 100 kHz - 2 MHz range). Fall back to temperature-interpolated initial
    # μ_i if complex data is missing or target frequency is out of range.
    init = core_material["permeability"]["initial"]
    if isinstance(init, list):
        mu_r_dc = _nearest_value(init, "temperature", temperature)
    elif isinstance(init, dict):
        if "value" in init:
            mu_r_dc = float(init["value"])
        elif "magnitude" in init:
            mu_r_dc = float(init["magnitude"])
        else:
            raise ValueError(
                f"Core material {name!r} permeability.initial has neither "
                f"'value' nor 'magnitude': {init!r}. Refusing to default to "
                f"mu_r=0 (would silently collapse inductance to air).")
    else:
        mu_r_dc = float(init)
    complex_perm = (core_material.get("permeability") or {}).get("complex") or {}
    real_entries = complex_perm.get("real") or []
    mu_r_f = _interp_by_frequency(real_entries, frequency) if frequency > 0 and real_entries else None
    # Guards against unphysical / non-small-signal complex data:
    #
    # 1) μ' goes negative past the Snoek cutoff (e.g. 3C97 > 2.2 MHz).
    #    Magnetostatic FEM can't model negative μ, so fall back to DC μ_i.
    # 2) Some materials (notably powdered-iron / Kool Mu-style, e.g. material
    #    "98") ship complex.real entries that are ~20× smaller than the
    #    small-signal initial μ_i. Those are amplitude-dependent permeability
    #    curves, not small-signal μ(f), and using them collapses L by an
    #    order of magnitude. Reject complex data whose low-frequency endpoint
    #    disagrees with initial μ by more than 2×.
    mu_r = float(mu_r_dc)
    if mu_r_f is not None and mu_r_f >= 1.0 and real_entries:
        _low_f_val = float(sorted(real_entries, key=lambda e: float(e["frequency"]))[0]["value"])
        if 0.5 * mu_r_dc <= _low_f_val <= 2.0 * mu_r_dc:
            mu_r = float(mu_r_f)

    # Resistivity → conductivity
    res = core_material.get("resistivity")
    if isinstance(res, list):
        rho = _nearest_value(res, "temperature", temperature)
    elif isinstance(res, dict):
        rho = float(res.get("referenceValue", res.get("value")))
    else:
        rho = float(res)
    sigma = 1.0 / rho if rho > 0 else 0.0

    # Steinmetz range matching frequency (fall back to closest range if no exact match)
    vl = core_material["volumetricLosses"]["default"]
    steinmetz_entry = None
    best_dist = float("inf")
    best_fallback = None
    for entry in vl:
        if entry.get("method", "").lower() != "steinmetz":
            continue
        for rng in entry["ranges"]:
            fmin = float(rng["minimumFrequency"])
            fmax = float(rng["maximumFrequency"])
            if fmin <= frequency <= fmax:
                steinmetz_entry = rng
                break
            # Track closest range for fallback
            dist = min(abs(frequency - fmin), abs(frequency - fmax))
            if dist < best_dist:
                best_dist = dist
                best_fallback = rng
        if steinmetz_entry:
            break
    if steinmetz_entry is None:
        if best_fallback is None:
            import warnings
            warnings.warn(
                f"No Steinmetz data for material {name}; P_core (iGSE) will be 0."
            )
            return CoreProps(
                name=name,
                mu_r_initial=mu_r,
                sigma=sigma,
                steinmetz_k=0.0,
                steinmetz_alpha=2.0,
                steinmetz_beta=2.0,
                steinmetz_ct0=1.0,
                steinmetz_ct1=0.0,
                steinmetz_ct2=0.0,
            )
        import warnings
        warnings.warn(
            f"No Steinmetz range covers frequency={frequency} Hz for material {name}; "
            f"using nearest range (dist={best_dist:.0f} Hz)"
        )
        steinmetz_entry = best_fallback

    return CoreProps(
        name=name,
        mu_r_initial=mu_r,
        sigma=sigma,
        steinmetz_k=float(steinmetz_entry["k"]),
        steinmetz_alpha=float(steinmetz_entry["alpha"]),
        steinmetz_beta=float(steinmetz_entry["beta"]),
        steinmetz_ct0=float(steinmetz_entry["ct0"]),
        steinmetz_ct1=float(steinmetz_entry["ct1"]),
        steinmetz_ct2=float(steinmetz_entry["ct2"]),
    )


@dataclass
class WireProps:
    name: str
    sigma: float


def resolve_wire(wire_material: dict[str, Any], temperature: float) -> WireProps:
    name = wire_material.get("name", "?")
    res = wire_material.get("resistivity")
    if isinstance(res, list):
        rho = _interp_by_temperature(res, temperature)
    elif isinstance(res, dict):
        ref_rho = float(res["referenceValue"])
        tc = float(res.get("temperatureCoefficient", 0.0))
        t_ref = float(res.get("referenceTemperature", 20.0))
        rho = ref_rho * (1.0 + tc * (temperature - t_ref))
    else:
        rho = float(res)
    return WireProps(name=name, sigma=1.0 / rho)
