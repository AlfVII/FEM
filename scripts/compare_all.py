"""Run FEM + PyOM on every MAS test file and produce a comparison table.

For each MAS we try:
 - L_mag (flux linkage)
 - L_leak (multi-winding only)
 - P_cu (winding losses)
 - P_core (core losses)
 - C_matrix (self capacitance)

FEM values come from `scripts/solve_full.py`; PyOM values from the PyOM
calculate_* APIs. Anything that crashes or diverges wildly is flagged.
"""
from __future__ import annotations
import argparse
import json
import re
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = Path("/home/alf/OpenMagnetics/MKF/tests/testData")
OUT_TSV = ROOT / "scratch" / "compare_all.tsv"
OUT_MD = ROOT / "COMPARISON_REPORT.md"
CHECKPOINT = ROOT / "scratch" / "compare_all_checkpoint.json"


def classify(mas: dict) -> str:
    """Return 'toroid' / 'planar' / 'other' tag for the MAS."""
    fd = mas["magnetic"]["core"]["functionalDescription"]
    tp = (fd.get("type") or "").lower()
    if tp == "toroidal":
        return "toroid"
    coil = mas["magnetic"]["coil"].get("functionalDescription", [])
    for w in coil:
        wire = w.get("wire", {})
        if isinstance(wire, dict):
            if (wire.get("type") or "").lower() == "planar":
                return "planar"
    return "other"


def run_fem(mas_path: Path, timeout: int = 600) -> dict:
    work = ROOT / "scratch" / f"cmp_{mas_path.stem[:40]}"
    try:
        r = subprocess.run(
            [sys.executable, str(ROOT / "scripts" / "solve_full.py"), str(mas_path),
             "--work-dir", str(work), "--base-name", f"cmp_{mas_path.stem[:20]}"],
            capture_output=True, text=True, timeout=timeout,
        )
    except subprocess.TimeoutExpired:
        return {"status": "timeout"}
    out = r.stdout + r.stderr

    def grab(pat, default=None, cast=float):
        m = re.search(pat, out)
        if not m:
            return default
        try:
            return cast(m.group(1))
        except Exception:
            return default

    res = {
        "status": "ok" if r.returncode == 0 else "error",
        "returncode": r.returncode,
        "L_m_H": (grab(r"L_m \(flux-linkage\)\s+=\s+([0-9.eE+-]+)\s+nH") or 0) * 1e-9,
        "L_leak_H": (grab(r"^\s*L_leak\s+=\s+([0-9.eE+-]+)\s+nH", 0, float) or 0) * 1e-9
                    if "L_leak" in out else None,
        "P_cu_W": (grab(r"P_cu \(winding\)\s+=\s+([0-9.eE+-]+)\s+µW") or 0) * 1e-6,
        "P_core_iGSE_W": (grab(r"P_core \(iGSE\)\s+=\s+([0-9.eE+-]+)\s+µW") or 0) * 1e-6,
        "P_core_eddy_W": (grab(r"P_core \(eddy\)\s+=\s+([0-9.eE+-]+)\s+µW") or 0) * 1e-6,
        "B_peak_T": (grab(r"B_peak \(core max\)\s+=\s+([0-9.eE+-]+)\s+mT") or 0) * 1e-3,
    }
    if r.returncode != 0:
        tail = "\n".join(out.splitlines()[-6:])
        res["error_tail"] = tail
    return res


def run_pyom(mas_path: Path) -> dict:
    sys.path.insert(0, "/home/alf/OpenMagnetics/MVB/src")
    from PyOpenMagnetics import PyOpenMagnetics as POM
    out: dict = {"status": "ok"}
    try:
        mas = _load_mas(mas_path)
        mag = mas["magnetic"]
        inputs = mas["inputs"]
        op = inputs["operatingPoints"][0]
        T = float(op.get("conditions", {}).get("ambientTemperature", 25.0))

        try:
            wl = POM.calculate_winding_losses(mag, op, T)
            out["P_cu_W"] = float(wl.get("windingLosses", 0) or 0)
        except Exception as e:
            out["P_cu_err"] = str(e)[:80]

        try:
            cl = POM.calculate_core_losses(mag["core"], mag["coil"], inputs, {})
            out["P_core_W"] = float(cl.get("coreLosses", 0) or 0)
            out["B_peak_T"] = float(cl.get("magneticFluxDensityAcPeak", 0) or 0)
        except Exception as e:
            out["P_core_err"] = str(e)[:80]

        try:
            f = op["excitationsPerWinding"][0].get("frequency", 1e3)
            im = POM.calculate_inductance_matrix(mag, float(f), op)
            m = im["magnitude"]
            wnames = list(m.keys())
            if wnames:
                w0 = wnames[0]
                v = m[w0][w0]
                out["L_pp_H"] = float(v["nominal"] if isinstance(v, dict) else v)
                if len(wnames) > 1:
                    w1 = wnames[1]
                    v_off = m[w0][w1]
                    out["L_ps_H"] = float(v_off["nominal"] if isinstance(v_off, dict) else v_off)
        except Exception as e:
            out["L_err"] = str(e)[:80]
    except Exception as e:
        out["status"] = f"fatal: {str(e)[:80]}"
    return out


def fmt(val, unit="", scale=1.0, spec="{:.3g}"):
    if val is None or val == 0:
        return "—"
    try:
        return (spec.format(val * scale) + unit)
    except Exception:
        return str(val)


def ratio(fem, pyom):
    if not fem or not pyom:
        return "—"
    try:
        return f"{fem / pyom:.3f}"
    except Exception:
        return "—"


def pick_files(kind: str = "all") -> list[Path]:
    """Discover MAS files to test.

    kind="all": every .json in testData
    kind="toroid": toroid + bug_toroid only
    kind="planar": planar winding-loss tests only
    """
    if kind == "toroid":
        return sorted(DATA_DIR.glob("toroidal*.json")) + sorted(DATA_DIR.glob("bug_*toroid*.json"))
    if kind == "planar":
        return sorted(DATA_DIR.glob("Test_Winding_Losses_*Planar*.json"))
    return sorted(DATA_DIR.glob("*.json"))


def _load_mas(path: Path) -> dict:
    """Load MAS file, falling back to latin-1 for non-UTF8 content."""
    try:
        return json.load(open(path))
    except UnicodeDecodeError:
        return json.load(open(path, encoding="latin-1"))


KNOWN_SEGFAULT_FILES = {
    "magnetic_adviser_flyback_bug.json",
    "magnetic_adviser_inductor_bug.json",
    "process_converter_llc_segfault.json",
    "test_coiladviser_web_3_2049.json",  # PyOM hangs in calculate_*
}


def preflight(mas_path: Path) -> tuple[bool, str]:
    """Quick sanity check: does this MAS have the essential fields?"""
    if mas_path.name in KNOWN_SEGFAULT_FILES:
        return False, "known PyOM segfault — skipped"
    try:
        mas = _load_mas(mas_path)
    except Exception as e:
        return False, f"json parse error: {e}"
    if not isinstance(mas, dict):
        return False, f"not a MAS dict (got {type(mas).__name__})"
    mag = mas.get("magnetic")
    if not isinstance(mag, dict):
        return False, "no magnetic block"
    if not mag.get("core"):
        return False, "no core"
    coil = mag.get("coil", {}).get("functionalDescription")
    if not coil:
        return False, "no coil functionalDescription"
    ops = mas.get("inputs", {}).get("operatingPoints", [])
    if not ops:
        return False, "no operating points"
    exc = ops[0].get("excitationsPerWinding", [])
    if not exc:
        return False, "no excitations"
    if not exc[0].get("frequency"):
        return False, "no frequency"
    return True, ""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kind", default="all", choices=["all", "toroid", "planar"])
    ap.add_argument("--max", type=int, default=None, help="limit to first N files")
    ap.add_argument("--timeout", type=int, default=300, help="FEM per-case timeout (s)")
    ap.add_argument("--resume", action="store_true", help="resume from checkpoint")
    args = ap.parse_args()

    files = pick_files(args.kind)
    if args.max:
        files = files[: args.max]

    # Resume from checkpoint if requested
    rows: list = []
    done_names: set = set()
    if args.resume and CHECKPOINT.exists():
        try:
            rows = json.load(open(CHECKPOINT))
            done_names = {r["file"] for r in rows}
            print(f"Resuming from {len(rows)} cached results")
        except Exception:
            rows = []
            done_names = set()

    total = len(files)
    skipped = 0
    n_ok = 0
    n_err = 0
    print(f"Running {total} cases through FEM+PyOM (kind={args.kind}) ...")
    t_start = time.time()
    for i, f in enumerate(files, 1):
        if f.name in done_names:
            continue
        ok, reason = preflight(f)
        if not ok:
            skipped += 1
            print(f"[{i}/{total}] {f.name[:60]}: SKIP ({reason})")
            rows.append({"file": f.name, "fem": {"status": "skip", "reason": reason}, "pyom": {}, "dt": 0})
            continue
        elapsed = time.time() - t_start
        rate = (i - skipped) / max(elapsed, 1) if elapsed > 5 else 0
        eta = (total - i) / rate if rate > 0 else 0
        print(f"[{i}/{total}] {f.name[:60]} (elapsed {elapsed:.0f}s, eta {eta:.0f}s)")
        t0 = time.time()
        try:
            pyom = run_pyom(f)
        except Exception as e:
            pyom = {"status": f"error: {e}"}
        try:
            fem = run_fem(f, timeout=args.timeout)
        except Exception as e:
            fem = {"status": f"exception: {e}"}
        dt = time.time() - t0
        rows.append({"file": f.name, "fem": fem, "pyom": pyom, "dt": dt})
        status = fem.get("status", "?")
        if status == "ok":
            n_ok += 1
        else:
            n_err += 1
        print(f"  FEM={status} P_cu={fmt(fem.get('P_cu_W'),' W')} L_m={fmt(fem.get('L_m_H'),' H')} dt={dt:.1f}s")
        print(f"  PyOM P_cu={fmt(pyom.get('P_cu_W'),' W')} L_pp={fmt(pyom.get('L_pp_H'),' H')}")

        # Checkpoint every case to survive subprocess/PyOM crashes
        CHECKPOINT.parent.mkdir(parents=True, exist_ok=True)
        json.dump(rows, open(CHECKPOINT, "w"))

    print(f"\n=== DONE: {n_ok} ok, {n_err} err, {skipped} skipped of {total} ===")

    # Write TSV
    OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_TSV, "w") as fp:
        cols = ["file", "fem_status", "fem_L_m_H", "fem_L_leak_H",
                "fem_P_cu_W", "fem_P_core_iGSE_W", "fem_B_peak_T",
                "pyom_L_pp_H", "pyom_L_ps_H", "pyom_P_cu_W",
                "pyom_P_core_W", "pyom_B_peak_T", "dt_s"]
        fp.write("\t".join(cols) + "\n")
        for row in rows:
            f = row["fem"]; p = row["pyom"]
            vals = [row["file"], f.get("status", ""),
                    f.get("L_m_H", 0), f.get("L_leak_H") or 0,
                    f.get("P_cu_W", 0), f.get("P_core_iGSE_W", 0), f.get("B_peak_T", 0),
                    p.get("L_pp_H", 0), p.get("L_ps_H", 0), p.get("P_cu_W", 0),
                    p.get("P_core_W", 0), p.get("B_peak_T", 0),
                    round(row["dt"], 1)]
            fp.write("\t".join(str(v) for v in vals) + "\n")
    print(f"\nWrote {OUT_TSV}")

    # Markdown table
    def _collect_ratios(rows):
        import math
        L_ratios = []
        P_ratios = []
        for r in rows:
            f = r["fem"]; p = r["pyom"]
            Lf = f.get("L_m_H") or 0
            Lp = p.get("L_pp_H") or 0
            Pf = f.get("P_cu_W") or 0
            Pp = p.get("P_cu_W") or 0
            if Lf > 0 and Lp > 0 and math.isfinite(Lf) and math.isfinite(Lp):
                L_ratios.append(Lf / Lp)
            if Pf > 0 and Pp > 0 and math.isfinite(Pf) and math.isfinite(Pp):
                P_ratios.append(Pf / Pp)
        return L_ratios, P_ratios

    def _stats(vals):
        import statistics
        if not vals:
            return "no data"
        vals = sorted(vals)
        n = len(vals)
        med = vals[n // 2]
        geo_mean = math.exp(sum(math.log(v) for v in vals) / n) if all(v > 0 for v in vals) else med
        w20 = sum(1 for v in vals if 0.8 <= v <= 1.25)
        w50 = sum(1 for v in vals if 0.67 <= v <= 1.5)
        w2x = sum(1 for v in vals if 0.5 <= v <= 2.0)
        return (f"n={n}, median={med:.3f}, geo-mean={geo_mean:.3f}, "
                f"within 20%: {w20}/{n} ({100*w20/n:.0f}%), "
                f"within 50%: {w50}/{n}, within 2×: {w2x}/{n}")

    import math
    L_ratios, P_ratios = _collect_ratios(rows)

    with open(OUT_MD, "w") as fp:
        fp.write("# FEM vs PyOM comparison — all MAS test cases\n\n")
        fp.write(f"Generated by `scripts/compare_all.py` on {len(files)} MAS files "
                 f"({n_ok} ok, {n_err} err, {skipped} skipped).\n\n")
        fp.write("## Summary statistics\n\n")
        fp.write(f"**L ratio (FEM/PyOM):** {_stats(L_ratios)}\n\n")
        fp.write(f"**P_cu ratio (FEM/PyOM):** {_stats(P_ratios)}\n\n")
        fp.write("## Full table\n\n")
        fp.write("Ratio = FEM/PyOM. Values `—` mean missing or zero.\n\n")
        fp.write("| # | File | L_m FEM | L_pp PyOM | L ratio | P_cu FEM | P_cu PyOM | P_cu ratio | P_core FEM | P_core PyOM | B_peak FEM |\n")
        fp.write("|---|---|---|---|---|---|---|---|---|---|---|\n")
        for i, row in enumerate(rows, 1):
            f = row["fem"]; p = row["pyom"]
            fp.write(
                f"| {i} | `{row['file'][:48]}` "
                f"| {fmt(f.get('L_m_H'),' H')} "
                f"| {fmt(p.get('L_pp_H'),' H')} "
                f"| {ratio(f.get('L_m_H'), p.get('L_pp_H'))} "
                f"| {fmt(f.get('P_cu_W'),' W')} "
                f"| {fmt(p.get('P_cu_W'),' W')} "
                f"| {ratio(f.get('P_cu_W'), p.get('P_cu_W'))} "
                f"| {fmt(f.get('P_core_iGSE_W'),' W')} "
                f"| {fmt(p.get('P_core_W'),' W')} "
                f"| {fmt(f.get('B_peak_T'),' T')} |\n"
            )
        fp.write("\n## Errors / skips\n\n")
        for row in rows:
            f = row["fem"]; p = row["pyom"]
            issues = []
            if f.get("status") not in (None, "ok"):
                issues.append(f"FEM {f.get('status')}")
            if p.get("L_err"): issues.append(f"PyOM L err: {p['L_err'][:50]}")
            if p.get("P_core_err"): issues.append(f"PyOM core err: {p['P_core_err'][:50]}")
            if p.get("P_cu_err"): issues.append(f"PyOM pcu err: {p['P_cu_err'][:50]}")
            if issues:
                fp.write(f"- `{row['file']}`: {' | '.join(issues)}\n")
    print(f"Wrote {OUT_MD}")


if __name__ == "__main__":
    main()
