#!/usr/bin/env python3
"""Read experimental PXRD text data (read-only) and extract traceable peak tables."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path
import sys
from typing import Any

import numpy as np
from scipy.signal import find_peaks, peak_widths, savgol_filter

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from pxrd_common import (
    DOUBLET_PRESETS,
    d_to_two_theta,
    load_pattern_file,
    resolve_wavelength,
    two_theta_to_d,
    write_json,
)


def extract_peaks(
    two_theta_deg: np.ndarray,
    intensity: np.ndarray,
    *,
    wavelength_a: float | None = None,
    min_two_theta: float | None = None,
    max_two_theta: float | None = None,
    min_distance_deg: float = 0.20,
    min_prominence_rel: float = 0.02,
    min_height_rel: float = 0.01,
    smooth_window: int = 0,
    smooth_polyorder: int = 2,
    ka_doublet_element: str | None = None,
    doublet_tol_deg: float = 0.06,
) -> dict[str, Any]:
    """Extract peaks from raw counts, optionally using smoothing only as a peak-finding aid."""
    x = np.asarray(two_theta_deg, dtype=np.float64)
    y_raw = np.asarray(intensity, dtype=np.float64)
    if x.size != y_raw.size or x.size < 5:
        raise ValueError("Pattern must contain at least 5 paired (x, y) points")

    mask = np.ones(x.shape, dtype=bool)
    if min_two_theta is not None:
        mask &= x >= min_two_theta
    if max_two_theta is not None:
        mask &= x <= max_two_theta
    x = x[mask]
    y_raw = y_raw[mask]
    if x.size < 5:
        raise ValueError("Fewer than 5 points remain in the requested 2theta range")

    diffs = np.diff(x)
    pos_diffs = diffs[diffs > 0]
    step_deg = float(np.median(pos_diffs)) if pos_diffs.size else 0.01
    min_dist_pts = max(1, int(round(min_distance_deg / max(step_deg, 1e-6))))

    y_search = y_raw.copy()
    smoothing_applied = False
    if smooth_window and smooth_window >= 5:
        win = int(smooth_window)
        if win % 2 == 0:
            win += 1
        if win < x.size and smooth_polyorder < win:
            y_search = savgol_filter(y_raw, window_length=win, polyorder=smooth_polyorder)
            smoothing_applied = True

    baseline = float(np.percentile(y_raw, 10))
    span = max(float(np.max(y_raw) - baseline), 1e-9)
    prom_abs = min_prominence_rel * span
    height_abs = baseline + min_height_rel * span

    indices, props = find_peaks(
        y_search,
        distance=min_dist_pts,
        prominence=prom_abs,
        height=height_abs,
    )
    widths_pts, _, _, _ = peak_widths(y_raw, indices, rel_height=0.5) if indices.size else (np.array([]), None, None, None)

    y_max = float(np.max(y_raw)) if y_raw.size else 1.0
    peaks: list[dict[str, Any]] = []
    for k, idx in enumerate(indices.tolist()):
        # Parabolic sub-step refinement on raw counts when interior point is a local max
        pos = float(x[idx])
        if 0 < idx < x.size - 1:
            y0, y1, y2 = float(y_raw[idx - 1]), float(y_raw[idx]), float(y_raw[idx + 1])
            denom = y0 + y2 - 2.0 * y1
            if denom < 0 and y1 >= y0 and y1 >= y2:
                delta = 0.5 * (y0 - y2) / denom
                if abs(delta) <= 0.5:
                    local_step = 0.5 * (float(x[idx + 1]) - float(x[idx - 1]))
                    pos = float(x[idx]) + delta * local_step

        raw_h = float(y_raw[idx])
        rel_h = (raw_h / y_max) * 100.0 if y_max > 0 else 0.0
        fwhm_est = float(widths_pts[k]) * step_deg if k < len(widths_pts) else 0.0
        prom_val = float(props["prominences"][k])
        d_val = float(two_theta_to_d(pos, wavelength_a)) if wavelength_a else None

        flags: list[str] = []
        if rel_h < 5.0:
            flags.append("weak_peak")
        if fwhm_est > max(0.35, 3.0 * min_distance_deg):
            flags.append("broad_or_overlapping_envelope")

        peaks.append(
            {
                "peak_id": k + 1,
                "two_theta_deg": round(pos, 5),
                "d_a": round(d_val, 5) if d_val is not None else None,
                "raw_intensity": round(raw_h, 4),
                "rel_intensity_pct": round(rel_h, 3),
                "prominence": round(prom_val, 4),
                "fwhm_est_deg": round(fwhm_est, 4),
                "flags": flags,
            }
        )

    # Flag close neighbors / shoulders and potential Ka2 duplicates
    for i in range(len(peaks)):
        if i > 0:
            gap = peaks[i]["two_theta_deg"] - peaks[i - 1]["two_theta_deg"]
            if gap < max(0.30, 1.5 * peaks[i - 1]["fwhm_est_deg"]):
                peaks[i]["flags"].append("close_neighbor_or_shoulder")
                if "close_neighbor_or_shoulder" not in peaks[i - 1]["flags"]:
                    peaks[i - 1]["flags"].append("close_neighbor_or_shoulder")

    if ka_doublet_element and ka_doublet_element.lower() in DOUBLET_PRESETS:
        l1, l2, _ = DOUBLET_PRESETS[ka_doublet_element.lower()]
        for i, p_main in enumerate(peaks):
            d1 = two_theta_to_d(p_main["two_theta_deg"], l1)
            try:
                expected_ka2 = d_to_two_theta(d1, l2)
            except ValueError:
                continue
            for j in range(i + 1, len(peaks)):
                cand = peaks[j]
                if abs(cand["two_theta_deg"] - expected_ka2) <= doublet_tol_deg:
                    ratio = cand["raw_intensity"] / max(p_main["raw_intensity"], 1e-9)
                    if 0.15 <= ratio <= 0.75:
                        if "possible_ka2_duplicate" not in cand["flags"]:
                            cand["flags"].append("possible_ka2_duplicate")
                        cand["possible_ka1_parent_id"] = p_main["peak_id"]

    return {
        "n_peaks": len(peaks),
        "smoothing_aid_used": smoothing_applied,
        "raw_counts_preserved": True,
        "parameters": {
            "min_distance_deg": min_distance_deg,
            "min_prominence_rel": min_prominence_rel,
            "min_height_rel": min_height_rel,
            "smooth_window": smooth_window if smoothing_applied else 0,
            "ka_doublet_check": ka_doublet_element,
        },
        "peaks": peaks,
    }


def save_annotated_plot(
    out_png: Path,
    two_theta: np.ndarray,
    intensity: np.ndarray,
    peaks: list[dict[str, Any]],
    title: str,
) -> None:
    """Save an annotated plot of the raw trace with picked peak markers."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(9.5, 4.6), dpi=160)
    ax.plot(two_theta, intensity, color="#1f2937", lw=0.9, label="Raw pattern")
    if peaks:
        px = [p["two_theta_deg"] for p in peaks]
        py = [p["raw_intensity"] for p in peaks]
        ax.scatter(px, py, color="#dc2626", s=18, zorder=4, label=f"Picked peaks (n={len(peaks)})")
    ax.set_xlabel(r"$2\theta$ (deg)")
    ax.set_ylabel("Intensity (raw units)")
    ax.set_title(title)
    ax.legend(frameon=False, fontsize=8.5)
    ax.grid(True, alpha=0.22)
    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png)
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pattern", type=Path, help="Input PXRD pattern file (.xy, .x_y, .xye, .dat, .csv)")
    parser.add_argument("--x-unit", default="2theta", choices=["2theta", "d", "q_inv_a", "q_inv_nm"])
    parser.add_argument("--wavelength", help="Wavelength in Angstrom or alias (required for d-spacing or d/Q conversion)")
    parser.add_argument("--two-theta-min", type=float, default=None)
    parser.add_argument("--two-theta-max", type=float, default=None)
    parser.add_argument("--min-distance-deg", type=float, default=0.20)
    parser.add_argument("--min-prominence-rel", type=float, default=0.02)
    parser.add_argument("--min-height-rel", type=float, default=0.01)
    parser.add_argument("--smooth-window", type=int, default=0, help="Optional odd Savitzky-Golay window used only as peak-finding aid")
    parser.add_argument("--ka-doublet-check", choices=sorted(DOUBLET_PRESETS), default=None, help="Flag potential Ka2 duplicates (e.g. cu)")
    parser.add_argument("--out-json", type=Path, help="Optional JSON output")
    parser.add_argument("--out-csv", type=Path, help="Optional CSV peak table")
    parser.add_argument("--out-prn", type=Path, help="Optional headerless 2-column PRN for Chekcell")
    parser.add_argument("--out-plot", type=Path, help="Optional annotated PNG plot")
    args = parser.parse_args()

    lam_a = None
    lam_label = None
    if args.wavelength:
        lam_a, lam_label = resolve_wavelength(args.wavelength)

    loaded = load_pattern_file(args.pattern, x_unit=args.x_unit, wavelength_a=lam_a)
    analysis = extract_peaks(
        loaded["two_theta_deg"],
        loaded["intensity"],
        wavelength_a=lam_a,
        min_two_theta=args.two_theta_min,
        max_two_theta=args.two_theta_max,
        min_distance_deg=args.min_distance_deg,
        min_prominence_rel=args.min_prominence_rel,
        min_height_rel=args.min_height_rel,
        smooth_window=args.smooth_window,
        ka_doublet_element=args.ka_doublet_check,
    )

    if args.out_csv:
        args.out_csv.parent.mkdir(parents=True, exist_ok=True)
        with args.out_csv.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh)
            writer.writerow(["peak_id", "two_theta_deg", "d_A", "raw_intensity", "rel_intensity_pct", "fwhm_est_deg", "flags"])
            for p in analysis["peaks"]:
                writer.writerow([
                    p["peak_id"],
                    p["two_theta_deg"],
                    "" if p["d_a"] is None else p["d_a"],
                    p["raw_intensity"],
                    p["rel_intensity_pct"],
                    p["fwhm_est_deg"],
                    ";".join(p["flags"]),
                ])

    if args.out_prn:
        args.out_prn.parent.mkdir(parents=True, exist_ok=True)
        prn_lines = [f"{p['two_theta_deg']:10.4f} {p['rel_intensity_pct']:10.3f}" for p in analysis["peaks"]]
        args.out_prn.write_text("\n".join(prn_lines) + "\n", encoding="ascii")

    if args.out_plot:
        save_annotated_plot(
            args.out_plot,
            loaded["two_theta_deg"],
            loaded["intensity"],
            analysis["peaks"],
            title=f"Peak Analysis: {args.pattern.name}",
        )

    result = {
        "source_path": loaded["source_path"],
        "x_unit_input": loaded["x_unit_input"],
        "n_points": loaded["n_points"],
        "range_deg": loaded["range_deg"],
        "median_step_deg": loaded["median_step_deg"],
        "header_wavelength_hint_a": loaded["header_wavelength_hint_a"],
        "wavelength_a": lam_a,
        "wavelength_label": lam_label,
        **analysis,
        "note": "Automated peak picking requires visual/scientific review for shoulders, weak reflections, and Ka2 doublets.",
    }
    text = write_json(result, args.out_json)
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
