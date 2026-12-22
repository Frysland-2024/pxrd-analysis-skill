#!/usr/bin/env python3
"""Isolated FullProf.2k console runner with native convergence gate and dual R-factor checks."""

from __future__ import annotations

import argparse
import hashlib
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from pxrd_common import find_executable, write_json

NUM = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][-+]?\d+)?"
ROW = rf"Rp:\s*({NUM})\s+Rwp:\s*({NUM})\s+Rexp:\s*({NUM})\s+Chi2:\s*({NUM})"
CONV = r"Conventional Rietveld R-factors for Pattern:\s*1\s*\n\s*=> " + ROW
BLOCK = r"(?im)^[ \t]*==>\s+RELIABILITY FACTORS (WITH ALL NON-EXCLUDED POINTS|FOR POINTS WITH BRAGG CONTRIBUTIONS) FOR PATTERN:\s*(\d+)[ \t]*$"
CELL = r"(?im)^![ \t]+a[ \t]+b[ \t]+c[ \t]+alpha[^\n]*\n([^\n]+)"
KEYS = ("a_a", "b_a", "c_a", "alpha_deg", "beta_deg", "gamma_deg")
ARTIFACTS = {".out", ".sum", ".prf", ".new", ".pcr", ".cif", ".hkl", ".rpa", ".fst", ".cfl"}


def _numeric(s: str) -> float:
    return float(s.replace("D", "E").replace("d", "e"))


def _values(vals: tuple[str, ...] | list[str]) -> tuple[float, ...]:
    return tuple(_numeric(v) for v in vals)


def _stats(v: tuple[float, ...]) -> dict[str, float]:
    if len(v) != 4 or not all(math.isfinite(x) and x >= 0 for x in v):
        raise ValueError("Nonfinite or invalid R-factor output")
    return dict(zip(("rp_pct", "rwp_pct", "rexp_pct", "chi2"), v))


def _close(a: tuple[float, ...], b: tuple[float, ...], atol: float) -> bool:
    return len(a) == len(b) and all(abs(x - y) <= atol for x, y in zip(a, b))


def _read_latin1(p: Path) -> str:
    return p.read_text(encoding="latin1")


def _sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _validate_single_pattern_pcr(pcr: Path) -> None:
    active = "\n".join(
        line.split("!", 1)[0]
        for line in _read_latin1(pcr).splitlines()
        if not line.lstrip().upper().startswith("COMM ")
    )
    if re.search(r"(?i)(?:[A-Z]:[\\/]|\\\\|(?:^|[\s'\\])\.\.[\\/])", active):
        raise ValueError("External paths in PCR are not supported by this isolated runner")
    m = re.search(r"(?im)^[ \t]*NPATT[ \t]+(\d+)", active)
    if m and int(m[1]) != 1:
        raise ValueError("Only single-pattern PCR files are supported")


def _parse_metrics(summary: str, log: str, out: str) -> dict[str, Any]:
    blocks = list(re.finditer(BLOCK, summary))
    result: dict[str, Any] = {}
    if any(m[2] != "1" for m in blocks):
        raise ValueError("Unexpected multipattern output")
    for i, m in enumerate(blocks):
        text = summary[m.end() : blocks[i + 1].start() if i + 1 < len(blocks) else len(summary)]
        group = "whole_pattern" if m[1].upper().startswith("WITH") else "bragg_points_only"
        conventional = re.search(CONV, text, re.I)
        raw = re.search(r"R-factors \(not corrected for background\).*?\n\s*=> " + ROW, text, re.I)
        if conventional and raw:
            result[group] = {
                "conventional": _stats(_values(conventional.groups())),
                "uncorrected_background": _stats(_values(raw.groups())),
            }
    if set(result) != {"whole_pattern", "bragg_points_only"}:
        raise ValueError("Expected both whole_pattern and bragg_points_only R-factor blocks in .sum")

    actual = tuple(result["whole_pattern"]["conventional"].values())
    ls = re.findall(CONV, log, re.I)
    oo = re.findall(
        r"Conventional Rietveld Rp,Rwp,Re and Chi2:\s*" + rf"({NUM})[ \t]+({NUM})[ \t]+({NUM})[ \t]+({NUM})",
        out,
        re.I,
    )
    if not ls or not _close(actual, _values(ls[-1]), 0.08) or not any(_close(actual, _values(o), 0.08) for o in oo[-4:]):
        raise ValueError("Final whole-pattern R-factors disagree across .sum, stdout, and .out")
    return result


def _parse_cells(summary: str, parameters: str) -> list[dict[str, Any]]:
    pcr_cells = [_values(line.split()[:6]) for line in re.findall(CELL, parameters)]
    summary_cells = []
    for match in re.finditer(r"(?m)^[ \t]*=> Cell parameters[ \t]*:[ \t]*\n((?:[ \t]*[-+\d.].*\n){6})", summary):
        b = [line.split() for line in match[1].strip().splitlines()]
        if len(b) != 6 or any(len(p) < 2 for p in b):
            raise ValueError("Incomplete cell summary or ESD in .sum")
        summary_cells.append((_values([p[0] for p in b]), _values([p[1] for p in b])))
    if not pcr_cells or len(summary_cells) < len(pcr_cells):
        raise ValueError("Phase cell block missing")
    final = []
    for i, (v, (c, e)) in enumerate(zip(pcr_cells, summary_cells[-len(pcr_cells) :], strict=True), 1):
        if (
            not _close(v, c, 0.000015)
            or not all(math.isfinite(k) for k in (*v, *e))
            or min(v[:3]) <= 0
            or not all(0 < a < 180 for a in v[3:])
        ):
            raise ValueError(f"Cell parameters disagree or invalid in phase {i}")
        final.append({"phase_index": i, "cell": dict(zip(KEYS, v)), "esd_from_summary": dict(zip(KEYS, e))})
    return final


def plot_prf(prf_path: Path, out_png: Path, title: str) -> bool:
    """Parse a standard FullProf .prf file and plot Obs/Calc/Diff."""
    xs, yobs, ycalc, ydiff = [], [], [], []
    for line in prf_path.read_text(encoding="latin1", errors="replace").splitlines():
        parts = line.split()
        if len(parts) >= 4:
            try:
                x, yo, yc, yd = float(parts[0]), float(parts[1]), float(parts[2]), float(parts[3])
            except ValueError:
                continue
            if 0.0 <= x <= 180.0:
                xs.append(x)
                yobs.append(yo)
                ycalc.append(yc)
                ydiff.append(yd)
    if len(xs) < 10:
        return False

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(9.5, 5.5), dpi=160, sharex=True, gridspec_kw={"height_ratios": [3.2, 1.1]}
    )
    ax1.plot(xs, yobs, color="#1f2937", lw=0.8, label="Observed")
    ax1.plot(xs, ycalc, color="#dc2626", lw=0.95, alpha=0.9, label="Calculated")
    ax1.set_ylabel("Intensity")
    ax1.set_title(title)
    ax1.legend(frameon=False, fontsize=8.5)
    ax1.grid(True, alpha=0.22)

    ax2.axhline(0.0, color="#9ca3af", lw=0.7)
    ax2.plot(xs, ydiff, color="#2563eb", lw=0.75)
    ax2.set_xlabel(r"$2\theta$ (deg)")
    ax2.set_ylabel("Diff")
    ax2.grid(True, alpha=0.22)

    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png)
    plt.close(fig)
    return True


def run_fullprof(
    pcr: Path,
    data: Path,
    *,
    executable: Path | None = None,
    timeout: float = 60.0,
    keep_dir: Path | None = None,
    out_plot: Path | None = None,
) -> dict[str, Any]:
    """Execute FullProf fp2k on working copies inside a temporary directory."""
    pcr_res, data_res = Path(pcr).resolve(), Path(data).resolve()
    exe = find_executable(
        "fp2k.exe" if sys.platform.startswith("win") else "fp2k",
        env_var="PXRD_FULLPROF_EXE",
        override=executable,
        common_paths=[r"C:\FullProf_Suite\fp2k.exe", r"D:\FullProf_Suite\fp2k.exe"],
    )
    result: dict[str, Any] = {
        "status": "input_error",
        "executable": str(exe) if exe else None,
        "exit_code": None,
        "normal_end": False,
        "convergence_cycle": None,
        "metrics": {},
        "phases": [],
        "warnings": [],
        "final_parameter_source": None,
        "workdir_cleaned": True,
        "error": None,
    }
    try:
        if not pcr_res.is_file() or pcr_res.suffix.casefold() != ".pcr" or not pcr_res.stat().st_size:
            raise ValueError("A nonempty .pcr file is required")
        if not data_res.is_file() or not data_res.stat().st_size:
            raise ValueError("A nonempty FullProf data file (.dat) is required")
        if exe is None:
            result["status"] = "unavailable"
            raise ValueError("FullProf fp2k executable not found")
        if not math.isfinite(timeout) or timeout <= 0:
            raise ValueError("timeout must be positive and finite")
        _validate_single_pattern_pcr(pcr_res)
        result["input_sha256"] = {"pcr": _sha256(pcr_res), "data": _sha256(data_res)}
    except (ValueError, OSError) as exc:
        result["error"] = str(exc)
        return result

    d = None
    try:
        with tempfile.TemporaryDirectory(prefix="pxrd_fullprof_") as tmp:
            d = Path(tmp)
            shutil.copyfile(pcr_res, d / "job.pcr")
            shutil.copyfile(data_res, d / "scan.dat")
            args = [str(exe), "job", "scan"]
            started = time.perf_counter()
            try:
                proc = subprocess.run(
                    args,
                    cwd=d,
                    stdin=subprocess.DEVNULL,
                    capture_output=True,
                    timeout=timeout,
                    creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
                )
            except subprocess.TimeoutExpired:
                result.update(status="timeout", error=f"FullProf killed after {timeout}s timeout")
                return result
            finally:
                result["elapsed_s"] = round(time.perf_counter() - started, 4)

            stdout = proc.stdout.decode("latin1", errors="replace").replace("\r", "")
            stderr = proc.stderr.decode("latin1", errors="replace").replace("\r", "")
            result.update(exit_code=proc.returncode, normal_end="Normal end" in stdout)

            cycles = re.findall(r"CYCLE:\s*(\d+)", stdout)
            convergence = re.findall(r"Convergence reached.*?CYCLE No\.\s*(\d+)", stdout)
            result["cycles_completed"] = int(cycles[-1]) if cycles else None
            if convergence and cycles and convergence[-1] == cycles[-1]:
                result["convergence_cycle"] = int(convergence[-1])

            banner = re.search(r"PROGRAM FullProf\.2k\s*\((.*?)\)", stdout)
            result["engine_version"] = banner[1].strip() if banner else None
            result["stdout_tail"] = stdout.strip().splitlines()[-15:]
            if stderr.strip():
                result["stderr_tail"] = stderr.strip().splitlines()[-10:]

            fatal = re.search(
                r"(?im)^[^\n]*\b(?:error opening|fatal error|forrtl:\s*severe|singular matrix)\b[^\n]*",
                stdout + "\n" + stderr,
            )
            if proc.returncode or not result["normal_end"] or fatal:
                result.update(
                    status="failed",
                    error=fatal[0].strip() if fatal else "No successful FullProf termination",
                )
            else:
                result["status"] = "parse_error"
                try:
                    summary, out = _read_latin1(d / "job.sum"), _read_latin1(d / "job.out")
                    params = d / ("job.new" if (d / "job.new").is_file() else "job.pcr")
                    result["final_parameter_source"] = params.name
                    if params.suffix == ".new":
                        result["warnings"].append("parameters_written_to_new_file")
                    if re.search(r"TOO HIGH|the model should be improved", summary, re.I):
                        result["warnings"].append("high_misfit_warning_in_summary")
                    result["metrics"] = _parse_metrics(summary, stdout, out)
                    result["phases"] = _parse_cells(summary, _read_latin1(params))
                    prf = d / "job.prf"
                    if not prf.is_file() or prf.stat().st_size == 0:
                        raise ValueError("Missing nonempty .prf; enable profile output in the PCR")
                    if out_plot is not None:
                        rwp = result["metrics"]["whole_pattern"]["conventional"]["rwp_pct"]
                        result["plot_written"] = plot_prf(prf, out_plot, f"FullProf Fit — {pcr_res.name} (Rwp={rwp}%)")
                    result["status"] = "ok" if result["convergence_cycle"] is not None else "not_converged"
                    if result["status"] != "ok":
                        result["error"] = "Final cycle did not report convergence"
                except (OSError, ValueError) as exc:
                    result["error"] = str(exc)

            result["outputs"] = sorted(
                q.name for q in d.iterdir() if q.is_file() and q.suffix.lower() in ARTIFACTS
            )
            if keep_dir and result["status"] == "ok":
                keep_dir.mkdir(parents=True, exist_ok=True)
                for fname in result["outputs"]:
                    shutil.copyfile(d / fname, keep_dir / fname)
                result["outputs_kept_in"] = str(keep_dir)
    except OSError as exc:
        result.update(status="failed", error=str(exc))
    finally:
        if d is not None:
            result["workdir_cleaned"] = not d.exists()
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pcr", type=Path, help="Single-pattern FullProf .pcr file")
    parser.add_argument("data", type=Path, help="Compatible FullProf .dat file")
    parser.add_argument("--exe", type=Path, help="Override path to FullProf fp2k executable")
    parser.add_argument("--timeout", type=float, default=60.0)
    parser.add_argument("--keep-dir", type=Path, help="Optional directory to retain FullProf outputs on success")
    parser.add_argument("--out-plot", type=Path, help="Optional output PNG plot from .prf")
    parser.add_argument("--out-json", type=Path, help="Optional output JSON summary")
    args = parser.parse_args()

    res = run_fullprof(
        args.pcr,
        args.data,
        executable=args.exe,
        timeout=args.timeout,
        keep_dir=args.keep_dir,
        out_plot=args.out_plot,
    )
    print(write_json(res, args.out_json))
    code_map = {"ok": 0, "unavailable": 2, "input_error": 2, "failed": 3, "timeout": 4, "not_converged": 5, "parse_error": 6}
    return code_map.get(res["status"], 1)


if __name__ == "__main__":
    raise SystemExit(main())
