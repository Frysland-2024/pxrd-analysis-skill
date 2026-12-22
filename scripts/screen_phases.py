#!/usr/bin/env python3
"""Screen candidate CIF phases (single-phase and two-phase mixtures) against observed peaks."""

from __future__ import annotations

import argparse
from itertools import combinations
import json
from pathlib import Path
import sys
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from analyze_peaks import extract_peaks
from pxrd_common import load_pattern_file, resolve_wavelength, write_json
from simulate_pattern import compute_ideal_reflections, inspect_cif


def load_observed_peaks(
    input_path: Path,
    *,
    wavelength_a: float,
    two_theta_min: float,
    two_theta_max: float,
    min_prominence_rel: float = 0.02,
    min_distance_deg: float = 0.20,
) -> list[dict[str, Any]]:
    """Accept either an analyze_peaks.py JSON or a raw pattern (.xy/.dat)."""
    if input_path.suffix.lower() == ".json":
        payload = json.loads(input_path.read_text(encoding="utf-8"))
        peaks = payload.get("peaks", payload)
        return [
            p for p in peaks
            if two_theta_min <= float(p["two_theta_deg"]) <= two_theta_max
        ]
    loaded = load_pattern_file(input_path, wavelength_a=wavelength_a)
    extracted = extract_peaks(
        loaded["two_theta_deg"],
        loaded["intensity"],
        wavelength_a=wavelength_a,
        min_two_theta=two_theta_min,
        max_two_theta=two_theta_max,
        min_distance_deg=min_distance_deg,
        min_prominence_rel=min_prominence_rel,
    )
    return extracted["peaks"]


def evaluate_candidate(
    obs_peaks: list[dict[str, Any]],
    reflections: list[dict[str, Any]],
    *,
    tol_deg: float,
    strong_threshold_rel: float = 10.0,
) -> dict[str, Any]:
    """Match observed peaks against one candidate's ideal reflections."""
    matched_obs_indices: set[int] = set()
    residuals: list[float] = []
    matched_details: list[dict[str, Any]] = []

    for i, op in enumerate(obs_peaks):
        o_pos = float(op["two_theta_deg"])
        best_r = None
        best_diff = tol_deg + 1.0
        for r in reflections:
            diff = abs(o_pos - float(r["two_theta_deg"]))
            if diff <= tol_deg and diff < best_diff:
                best_diff = diff
                best_r = r
        if best_r is not None:
            matched_obs_indices.add(i)
            residuals.append(o_pos - float(best_r["two_theta_deg"]))
            matched_details.append(
                {
                    "obs_2theta_deg": round(o_pos, 4),
                    "calc_2theta_deg": round(float(best_r["two_theta_deg"]), 4),
                    "delta_deg": round(o_pos - float(best_r["two_theta_deg"]), 4),
                    "calc_rel_intensity": best_r["intensity"],
                    "hkls": [f["hkl"] for f in best_r["hkls"]],
                }
            )

    missing_strong = []
    for r in reflections:
        if float(r["intensity"]) < strong_threshold_rel:
            continue
        r_pos = float(r["two_theta_deg"])
        if not any(abs(float(op["two_theta_deg"]) - r_pos) <= tol_deg for op in obs_peaks):
            missing_strong.append(
                {
                    "calc_2theta_deg": round(r_pos, 4),
                    "calc_rel_intensity": r["intensity"],
                    "hkls": [f["hkl"] for f in r["hkls"]],
                }
            )

    unmatched_obs = [
        {
            "obs_2theta_deg": round(float(obs_peaks[i]["two_theta_deg"]), 4),
            "rel_intensity_pct": obs_peaks[i].get("rel_intensity_pct"),
        }
        for i in range(len(obs_peaks))
        if i not in matched_obs_indices
    ]

    mean_abs_err = sum(abs(x) for x in residuals) / len(residuals) if residuals else None
    return {
        "matched_obs_indices": sorted(matched_obs_indices),
        "n_obs_matched": len(matched_obs_indices),
        "n_obs_total": len(obs_peaks),
        "obs_coverage_pct": round(100.0 * len(matched_obs_indices) / max(len(obs_peaks), 1), 2),
        "mean_abs_delta_2theta_deg": round(mean_abs_err, 5) if mean_abs_err is not None else None,
        "n_expected_strong_missing": len(missing_strong),
        "expected_strong_missing": missing_strong[:15],
        "unmatched_obs_peaks": unmatched_obs[:20],
        "matched_peaks": matched_details[:25],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("observed", type=Path, help="Observed pattern (.xy/.dat) or peak JSON from analyze_peaks.py")
    parser.add_argument("--candidates", nargs="+", type=Path, required=True, help="Candidate CIF files to screen")
    parser.add_argument("--wavelength", required=True, help="Measured wavelength in Angstrom or alias")
    parser.add_argument("--two-theta-min", type=float, default=10.0)
    parser.add_argument("--two-theta-max", type=float, default=80.0)
    parser.add_argument("--tolerance-deg", type=float, default=0.15, help="2theta matching tolerance (deg)")
    parser.add_argument("--min-calc-intensity", type=float, default=1.0, help="Ignore calculated sticks below this relative intensity")
    parser.add_argument("--strong-threshold", type=float, default=10.0, help="Relative intensity threshold for missing-strong-peak check")
    parser.add_argument("--allow-cif-warnings", action="store_true")
    parser.add_argument("--out-json", type=Path, help="Optional JSON output path")
    args = parser.parse_args()

    lam_a, lam_label = resolve_wavelength(args.wavelength)
    obs_peaks = load_observed_peaks(
        args.observed,
        wavelength_a=lam_a,
        two_theta_min=args.two_theta_min,
        two_theta_max=args.two_theta_max,
    )
    if not obs_peaks:
        raise ValueError("No observed peaks found in the requested 2theta range")

    candidate_records: list[dict[str, Any]] = []
    for cif in args.candidates:
        struct, s_info = inspect_cif(cif, allow_warnings=args.allow_cif_warnings)
        refls = compute_ideal_reflections(
            struct,
            wavelength_a=lam_a,
            two_theta_min=args.two_theta_min,
            two_theta_max=args.two_theta_max,
            min_rel_intensity=args.min_calc_intensity,
            scaled=True,
        )
        ev = evaluate_candidate(
            obs_peaks,
            refls,
            tol_deg=args.tolerance_deg,
            strong_threshold_rel=args.strong_threshold,
        )
        candidate_records.append(
            {
                "name": cif.stem,
                "cif_path": str(cif),
                "formula": s_info["formula"],
                "spacegroup": s_info["spacegroup_symbol"],
                "crystal_system": s_info["crystal_system"],
                "n_calc_reflections": len(refls),
                **ev,
            }
        )

    # Identify diagnostic observed peaks uniquely explained by a single candidate
    for idx, rec in enumerate(candidate_records):
        other_matched: set[int] = set()
        for j, other in enumerate(candidate_records):
            if j != idx:
                other_matched.update(other["matched_obs_indices"])
        unique_indices = sorted(set(rec["matched_obs_indices"]) - other_matched)
        rec["diagnostic_unique_obs_2theta_deg"] = [
            round(float(obs_peaks[i]["two_theta_deg"]), 4) for i in unique_indices
        ]
        rec["n_diagnostic_unique_peaks"] = len(unique_indices)

    candidate_records.sort(
        key=lambda r: (
            -r["n_obs_matched"],
            r["n_expected_strong_missing"],
            r["mean_abs_delta_2theta_deg"] if r["mean_abs_delta_2theta_deg"] is not None else 999.0,
        )
    )

    # Evaluate two-phase combinations when >= 2 candidates are supplied
    two_phase_hypotheses: list[dict[str, Any]] = []
    if len(candidate_records) >= 2:
        best_single = candidate_records[0]["n_obs_matched"]
        for a, b in combinations(candidate_records, 2):
            set_a = set(a["matched_obs_indices"])
            set_b = set(b["matched_obs_indices"])
            union = set_a | set_b
            overlap = set_a & set_b
            only_a = set_a - set_b
            only_b = set_b - set_a
            gain = len(union) - best_single
            two_phase_hypotheses.append(
                {
                    "phases": [a["name"], b["name"]],
                    "formulas": [a["formula"], b["formula"]],
                    "combined_obs_matched": len(union),
                    "n_obs_total": len(obs_peaks),
                    "combined_coverage_pct": round(100.0 * len(union) / len(obs_peaks), 2),
                    "gain_over_best_single": gain,
                    "overlapping_obs_peaks": len(overlap),
                    "exclusive_to_first": len(only_a),
                    "exclusive_to_second": len(only_b),
                    "unmatched_obs_count": len(obs_peaks) - len(union),
                }
            )
        two_phase_hypotheses.sort(
            key=lambda h: (-h["combined_obs_matched"], -min(h["exclusive_to_first"], h["exclusive_to_second"]))
        )

    # Assess ambiguity honestly
    ambiguity_notes: list[str] = []
    best = candidate_records[0]
    if best["obs_coverage_pct"] < 80.0:
        ambiguity_notes.append(
            f"Best single-phase candidate ({best['name']}) explains only {best['obs_coverage_pct']}% of observed peaks; check wavelength, zero shift, missing phases, or impurity lines."
        )
    if len(candidate_records) >= 2:
        second = candidate_records[1]
        if abs(best["n_obs_matched"] - second["n_obs_matched"]) <= 1 and best["n_obs_matched"] > 0:
            ambiguity_notes.append(
                f"Top single-phase candidates ({best['name']} vs {second['name']}) are close in peak coverage; check diagnostic unique lines and chemical constraints."
            )
    if two_phase_hypotheses and two_phase_hypotheses[0]["gain_over_best_single"] >= 2:
        top_mix = two_phase_hypotheses[0]
        if top_mix["exclusive_to_first"] >= 2 and top_mix["exclusive_to_second"] >= 2:
            ambiguity_notes.append(
                f"Two-phase mixture {top_mix['phases']} increases matched peaks by +{top_mix['gain_over_best_single']} with exclusive lines for both phases."
            )

    # Drop internal index sets from output
    for rec in candidate_records:
        rec.pop("matched_obs_indices", None)

    result = {
        "wavelength_a": lam_a,
        "wavelength_label": lam_label,
        "two_theta_range_deg": [args.two_theta_min, args.two_theta_max],
        "tolerance_deg": args.tolerance_deg,
        "n_observed_peaks": len(obs_peaks),
        "single_phase_candidates": candidate_records,
        "two_phase_hypotheses": two_phase_hypotheses[:10],
        "ambiguity_and_cautions": ambiguity_notes,
        "scientific_caution": "Peak-position screening alone is not compositional proof or quantitative phase analysis; do not convert peak heights into mass fractions.",
    }
    text = write_json(result, args.out_json)
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
