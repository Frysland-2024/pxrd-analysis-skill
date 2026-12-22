#!/usr/bin/env python3
"""Blind unit-cell indexing using installed GSAS-II (DoIndexPeaks) and/or TREOR90."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from pxrd_common import (
    find_executable,
    find_gsas2_installation,
    gsas2_subprocess_env,
    resolve_wavelength,
    two_theta_to_d,
    write_json,
)

# Bravais lattice order used by GSASIIindex.DoIndexPeaks (18 entries).
GSAS2_BRAVAIS_ORDER = [
    "cF", "cI", "cP", "hR", "hP", "tI", "tP",
    "oF", "oI", "oA", "oB", "oC", "oP",
    "mI", "mA", "mC", "mP", "aP",
]


def load_peak_list(path: str | Path, *, wavelength_a: float | None = None, max_peaks: int = 25) -> list[dict[str, float]]:
    """Load peaks from analyze_peaks.py JSON, CSV, or headerless two-column PRN/XY."""
    src = Path(path)
    if not src.is_file():
        raise FileNotFoundError(f"Peak file not found: {src}")

    peaks: list[dict[str, float]] = []
    if src.suffix.lower() == ".json":
        payload = json.loads(src.read_text(encoding="utf-8"))
        raw_list = payload.get("peaks", payload) if isinstance(payload, dict) else payload
        for item in raw_list:
            tt = float(item["two_theta_deg"])
            inten = float(item.get("raw_intensity", item.get("rel_intensity_pct", 100.0)))
            d_val = item.get("d_a")
            if d_val is None:
                if wavelength_a is None:
                    raise ValueError("Wavelength required when peak JSON lacks d_a")
                d_val = float(two_theta_to_d(tt, wavelength_a))
            peaks.append({"two_theta_deg": tt, "intensity": inten, "d_a": float(d_val)})
    elif src.suffix.lower() == ".csv":
        with src.open("r", encoding="utf-8", newline="") as fh:
            reader = csv.DictReader(fh)
            for row in reader:
                tt = float(row["two_theta_deg"])
                inten = float(row.get("raw_intensity") or row.get("rel_intensity_pct") or 100.0)
                d_raw = row.get("d_A") or row.get("d_a")
                if d_raw:
                    d_val = float(d_raw)
                else:
                    if wavelength_a is None:
                        raise ValueError("Wavelength required when CSV lacks d_A")
                    d_val = float(two_theta_to_d(tt, wavelength_a))
                peaks.append({"two_theta_deg": tt, "intensity": inten, "d_a": d_val})
    else:
        for line in src.read_text(encoding="utf-8", errors="replace").splitlines():
            s = line.strip()
            if not s or s[0] in {"#", "!", ";"}:
                continue
            parts = s.split()
            if len(parts) < 2:
                continue
            try:
                tt = float(parts[0])
                inten = float(parts[1])
            except ValueError:
                continue
            if wavelength_a is None:
                raise ValueError("Wavelength required for two-column peak files")
            peaks.append({"two_theta_deg": tt, "intensity": inten, "d_a": float(two_theta_to_d(tt, wavelength_a))})

    peaks.sort(key=lambda r: r["two_theta_deg"])
    if len(peaks) < 4:
        raise ValueError(f"At least 4 peaks are required for indexing; found {len(peaks)}")
    return peaks[:max_peaks]


def assess_candidate_plausibility(cand: dict[str, Any], n_obs: int) -> list[str]:
    """Flag physically suspicious or over-dense indexing candidates."""
    flags: list[str] = []
    axes = [cand["a_a"], cand["b_a"], cand["c_a"]]
    angles = [cand["alpha_deg"], cand["beta_deg"], cand["gamma_deg"]]
    vol = cand["volume_a3"]
    if min(axes) < 2.0:
        flags.append("very_short_axis_lt_2A")
    if max(axes) > 50.0:
        flags.append("very_long_axis_gt_50A")
    if vol < 15.0:
        flags.append("unphysically_small_volume")
    if any(a < 45.0 or a > 135.0 for a in angles):
        flags.append("extreme_interaxial_angle")
    nc = cand.get("n_calc_lines")
    if nc is not None and n_obs > 0 and nc > 4.0 * n_obs:
        flags.append("high_predicted_line_density")
    x20 = cand.get("unindexed_in_20", 0)
    if x20 and x20 > 2:
        flags.append("multiple_unindexed_peaks")
    return flags


def run_gsas2_indexing(
    peaks: list[dict[str, float]],
    *,
    gsas2_python: str | None = None,
    bravais_mask: list[bool] | None = None,
    controls: list[float] | None = None,
    timeout_per_family_s: float = 2.0,
    process_timeout_s: float = 90.0,
) -> dict[str, Any]:
    """Invoke installed GSAS-II GSASIIindex.DoIndexPeaks in an isolated subprocess."""
    found = find_gsas2_installation(override_python=gsas2_python)
    if not found["python_exe"]:
        return {"status": "unavailable", "engine": "gsas2", "error": "GSAS-II python interpreter not found"}

    mask = bravais_mask if bravais_mask is not None else [True] * 18
    ctrl = controls if controls is not None else [0, 0, 4, 25]
    payload = {
        "pkg_dir": found["package_dir"],
        "peaks": [[p["two_theta_deg"], p["intensity"], True, False, 0, 0, 0, p["d_a"], 0.0] for p in peaks],
        "controls": ctrl,
        "mask": mask,
        "timeout": float(timeout_per_family_s),
    }

    worker = (
        "import json, sys\n"
        "cfg = json.loads(sys.stdin.read())\n"
        "if cfg['pkg_dir'] and cfg['pkg_dir'] not in sys.path:\n"
        "    sys.path.insert(0, cfg['pkg_dir'])\n"
        "from GSASII import GSASIIindex as g2i\n"
        "ok, dmin, cells = g2i.DoIndexPeaks(cfg['peaks'], cfg['controls'], cfg['mask'], None, timeout=cfg['timeout'], return_Nc=True)\n"
        "out = {'ok': bool(ok), 'dmin': float(dmin) if dmin is not None else None, 'cells': cells or []}\n"
        "print('GSAS2_INDEX_JSON:' + json.dumps(out))\n"
    )
    try:
        proc = subprocess.run(
            [found["python_exe"], "-B", "-c", worker],
            input=json.dumps(payload),
            env=gsas2_subprocess_env(found["dll_dir"]),
            capture_output=True,
            text=True,
            timeout=process_timeout_s,
            creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
        )
    except subprocess.TimeoutExpired:
        return {"status": "timeout", "engine": "gsas2", "error": f"GSAS-II indexing timed out after {process_timeout_s}s"}
    except OSError as exc:
        return {"status": "failed", "engine": "gsas2", "error": str(exc)}

    marker = "GSAS2_INDEX_JSON:"
    parsed = None
    for line in (proc.stdout or "").splitlines():
        if line.startswith(marker):
            parsed = json.loads(line[len(marker) :])
            break

    if proc.returncode != 0 or parsed is None:
        return {
            "status": "failed",
            "engine": "gsas2",
            "exit_code": proc.returncode,
            "stderr_tail": (proc.stderr or "").strip().splitlines()[-10:],
        }

    candidates: list[dict[str, Any]] = []
    seen_keys: set[tuple[str, float, float, float]] = set()
    for row in parsed.get("cells", []):
        if len(row) < 10:
            continue
        bravais_idx = int(row[2])
        bravais = GSAS2_BRAVAIS_ORDER[bravais_idx] if 0 <= bravais_idx < len(GSAS2_BRAVAIS_ORDER) else f"idx_{bravais_idx}"
        a, b, c = float(row[3]), float(row[4]), float(row[5])
        alpha, beta, gamma = float(row[6]), float(row[7]), float(row[8])
        vol = float(row[9])
        nc = int(row[12]) if len(row) >= 13 else None
        dedup = (bravais, round(a, 3), round(b, 3), round(c, 3))
        if dedup in seen_keys:
            continue
        seen_keys.add(dedup)
        cand = {
            "bravais": bravais,
            "m20": round(float(row[0]), 3),
            "unindexed_in_20": int(row[1]),
            "a_a": round(a, 5),
            "b_a": round(b, 5),
            "c_a": round(c, 5),
            "alpha_deg": round(alpha, 3),
            "beta_deg": round(beta, 3),
            "gamma_deg": round(gamma, 3),
            "volume_a3": round(vol, 3),
            "n_calc_lines": nc,
        }
        cand["plausibility_flags"] = assess_candidate_plausibility(cand, len(peaks))
        candidates.append(cand)

    # Sort by: no plausibility flags first, fewer unindexed peaks, lower predicted-line excess, higher M20
    candidates.sort(
        key=lambda c: (
            len(c["plausibility_flags"]),
            c["unindexed_in_20"],
            c["n_calc_lines"] if c["n_calc_lines"] is not None else 9999,
            -c["m20"],
        )
    )

    return {
        "status": "ok" if (parsed.get("ok") and candidates) else "no_solution",
        "engine": "gsas2",
        "dmin_a": parsed.get("dmin"),
        "n_candidates": len(candidates),
        "candidates": candidates[:20],
    }


def run_treor90_indexing(
    peaks: list[dict[str, float]],
    *,
    treor90_exe: str | None = None,
    max_volume: float = 2000.0,
    min_merit: int = 10,
    timeout_s: float = 60.0,
) -> dict[str, Any]:
    """Run installed TREOR90 in d-spacing mode inside an isolated temporary directory."""
    exe = find_executable(
        "treor90.exe" if sys.platform.startswith("win") else "treor90",
        env_var="PXRD_TREOR90_EXE",
        override=treor90_exe,
        common_paths=[r"C:\FullProf_Suite\treor90.exe", r"D:\FullProf_Suite\treor90.exe"],
    )
    if not exe:
        return {"status": "unavailable", "engine": "treor90", "error": "treor90 executable not found"}

    with tempfile.TemporaryDirectory(prefix="pxrd_treor90_") as tmp:
        d = Path(tmp)
        lines = ["PXRD blind indexing"]
        for p in peaks[:25]:
            lines.append(f"{p['d_a']:16.6f}")
        lines.append("")
        lines.append(f"CHOICE=4,VOL=-{int(round(max_volume))},IQ={int(min_merit)},END*")
        (d / "scan.inp").write_text("\n".join(lines) + "\n", encoding="ascii", newline="\n")

        try:
            proc = subprocess.run(
                [str(exe)],
                cwd=d,
                input="scan.inp\n",
                capture_output=True,
                text=True,
                timeout=timeout_s,
                creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
            )
        except subprocess.TimeoutExpired:
            return {"status": "timeout", "engine": "treor90", "error": f"TREOR90 timed out after {timeout_s}s"}
        except OSError as exc:
            return {"status": "failed", "engine": "treor90", "error": str(exc)}

        cnd_files = sorted(d.glob("*.cnd"))
        cnd_text = cnd_files[0].read_text(encoding="latin1", errors="replace") if cnd_files else ""
        if not cnd_text:
            return {
                "status": "failed",
                "engine": "treor90",
                "exit_code": proc.returncode,
                "error": "TREOR90 did not produce a .cnd output file",
            }

        # Parse cell parameters, volume, M20, F20, and unindexed lines from .cnd
        a_m = re.search(r"A\s*=\s*([0-9.]+).*?ALFA\s*=\s*([0-9.]+)", cnd_text)
        b_m = re.search(r"B\s*=\s*([0-9.]+).*?BETA\s*=\s*([0-9.]+)", cnd_text)
        c_m = re.search(r"C\s*=\s*([0-9.]+).*?GAMMA\s*=\s*([0-9.]+)", cnd_text)
        v_m = re.search(r"UNIT CELL VOLUME\s*=\s*([0-9.]+)", cnd_text)
        m20_m = re.search(r"M\(\s*\d+\)\s*=\s*([0-9.]+)", cnd_text)
        f20_m = re.search(r"F\s*\d+\s*=\s*([0-9.]+)", cnd_text)
        unidx_m = re.search(r"(\d+)\s+LINES ARE UNINDEXED", cnd_text)
        ncalc_m = re.search(r"NUMBER OF CALC\. LINES\s*=\s*(\d+)", cnd_text)
        conv_sym = re.search(r"\*\*\*\s*CONVENTIONAL CELL.*?\n\s*([A-Z ]+)\n", cnd_text)

        candidates: list[dict[str, Any]] = []
        if a_m and b_m and c_m and v_m:
            cand = {
                "bravais": conv_sym.group(1).strip() if conv_sym else "unspecified",
                "m20": float(m20_m.group(1)) if m20_m else 0.0,
                "f20": float(f20_m.group(1)) if f20_m else None,
                "unindexed_in_20": int(unidx_m.group(1)) if unidx_m else 0,
                "a_a": round(float(a_m.group(1)), 5),
                "b_a": round(float(b_m.group(1)), 5),
                "c_a": round(float(c_m.group(1)), 5),
                "alpha_deg": round(float(a_m.group(2)), 3),
                "beta_deg": round(float(b_m.group(2)), 3),
                "gamma_deg": round(float(c_m.group(2)), 3),
                "volume_a3": round(float(v_m.group(1)), 3),
                "n_calc_lines": int(ncalc_m.group(1)) if ncalc_m else None,
            }
            cand["plausibility_flags"] = assess_candidate_plausibility(cand, len(peaks))
            candidates.append(cand)

        return {
            "status": "ok" if candidates else "no_solution",
            "engine": "treor90",
            "exit_code": proc.returncode,
            "n_candidates": len(candidates),
            "candidates": candidates,
            "note": "TREOR90 2theta columns in .cnd use its internal wavelength; compare against observations using measured wavelength.",
        }


def compare_to_reference_cell(candidates: list[dict[str, Any]], ref_cif: Path) -> dict[str, Any]:
    """Post-indexing comparison only: compare already-found blind cells against a reference CIF."""
    from pymatgen.io.cif import CifParser

    struct = CifParser(str(ref_cif)).parse_structures(primitive=False, check_occu=True, on_error="raise")[0]
    lat = struct.lattice
    ref_axes = sorted([float(lat.a), float(lat.b), float(lat.c)])
    ref_vol = float(lat.volume)

    comparisons = []
    for idx, c in enumerate(candidates):
        cand_axes = sorted([c["a_a"], c["b_a"], c["c_a"]])
        rel_axis_diffs = [abs(x - y) / y for x, y in zip(cand_axes, ref_axes)]
        rel_vol_diff = abs(c["volume_a3"] - ref_vol) / ref_vol
        comparisons.append(
            {
                "candidate_rank": idx + 1,
                "bravais": c["bravais"],
                "max_rel_axis_diff_pct": round(100.0 * max(rel_axis_diffs), 3),
                "rel_volume_diff_pct": round(100.0 * rel_vol_diff, 3),
                "within_2pct_axes_and_5pct_vol": max(rel_axis_diffs) <= 0.02 and rel_vol_diff <= 0.05,
            }
        )
    return {
        "reference_cif": str(ref_cif),
        "reference_formula": struct.composition.reduced_formula,
        "reference_lattice": {
            "a_a": round(float(lat.a), 5),
            "b_a": round(float(lat.b), 5),
            "c_a": round(float(lat.c), 5),
            "volume_a3": round(ref_vol, 3),
        },
        "candidate_comparisons": comparisons,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("peaks", type=Path, help="Input peak table (JSON/CSV from analyze_peaks.py or 2-col PRN)")
    parser.add_argument("--wavelength", required=True, help="Measured wavelength in Angstrom or alias")
    parser.add_argument("--engine", choices=["gsas2", "treor90", "both"], default="gsas2")
    parser.add_argument("--max-peaks", type=int, default=22)
    parser.add_argument("--gsas2-python", help="Override GSAS-II python path")
    parser.add_argument("--treor90-exe", help="Override TREOR90 exe path")
    parser.add_argument("--timeout", type=float, default=2.0, help="GSAS-II per-family timeout (s)")
    parser.add_argument("--max-volume", type=float, default=2000.0, help="TREOR90 max volume (A^3)")
    parser.add_argument("--post-compare-cif", type=Path, help="Optional reference CIF compared ONLY after blind indexing completes")
    parser.add_argument("--out-json", type=Path, help="Optional JSON output path")
    args = parser.parse_args()

    lam_a, lam_label = resolve_wavelength(args.wavelength)
    peaks = load_peak_list(args.peaks, wavelength_a=lam_a, max_peaks=args.max_peaks)

    engines_run: dict[str, Any] = {}
    if args.engine in {"gsas2", "both"}:
        engines_run["gsas2"] = run_gsas2_indexing(
            peaks, gsas2_python=args.gsas2_python, timeout_per_family_s=args.timeout
        )
    if args.engine in {"treor90", "both"}:
        engines_run["treor90"] = run_treor90_indexing(
            peaks, treor90_exe=args.treor90_exe, max_volume=args.max_volume
        )

    post_comparison = None
    if args.post_compare_cif:
        post_comparison = {}
        for eng_name, eng_res in engines_run.items():
            if eng_res.get("candidates"):
                post_comparison[eng_name] = compare_to_reference_cell(eng_res["candidates"], args.post_compare_cif)

    result = {
        "indexing_mode": "blind_cell_search",
        "wavelength_a": lam_a,
        "wavelength_label": lam_label,
        "n_input_peaks": len(peaks),
        "input_peaks_2theta_deg": [round(p["two_theta_deg"], 5) for p in peaks],
        "results": engines_run,
        "post_indexing_reference_comparison": post_comparison,
        "scientific_caution": "Do not select a unique unit cell from highest M20 alone; inspect missed peaks, predicted line density (Nc), and cell simplicity.",
    }
    text = write_json(result, args.out_json)
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
