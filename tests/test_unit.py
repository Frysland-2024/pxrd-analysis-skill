"""Unit tests requiring no external PXRD software or pymatgen."""

from __future__ import annotations

import math
from pathlib import Path
import sys

import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = REPO_ROOT / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from analyze_peaks import extract_peaks
from index_cell import assess_candidate_plausibility, run_gsas2_indexing, run_treor90_indexing
from pxrd_common import (
    check_bragg_consistency,
    d_to_two_theta,
    load_pattern_file,
    q_to_d,
    resolve_wavelength,
    two_theta_to_d,
)
from run_fullprof import run_fullprof


def test_bragg_roundtrip_and_consistency():
    lam = 1.54056
    tt_orig = np.array([28.442, 47.302, 56.122, 69.130])
    d_vals = two_theta_to_d(tt_orig, lam)
    tt_back = d_to_two_theta(d_vals, lam)
    assert np.allclose(tt_orig, tt_back, atol=1e-9)
    for t, d in zip(tt_orig, d_vals):
        assert check_bragg_consistency(float(t), float(d), lam)
    assert not check_bragg_consistency(28.442, float(d_vals[0]) * 1.05, lam)


def test_q_to_d_units():
    d_from_inv_a = q_to_d(2.0 * math.pi, q_unit="inv_A")
    assert math.isclose(d_from_inv_a, 1.0, rel_tol=1e-9)
    d_from_inv_nm = q_to_d(20.0 * math.pi, q_unit="inv_nm")
    assert math.isclose(d_from_inv_nm, 1.0, rel_tol=1e-9)


def test_resolve_wavelength_and_invalid_inputs():
    lam, _ = resolve_wavelength("CuKa1")
    assert math.isclose(lam, 1.54056, rel_tol=1e-6)
    lam_num, _ = resolve_wavelength("0.414258")
    assert math.isclose(lam_num, 0.414258, rel_tol=1e-9)
    with pytest.raises(ValueError):
        resolve_wavelength(-1.5)
    with pytest.raises(ValueError):
        resolve_wavelength("not_a_radiation")
    with pytest.raises(ValueError):
        two_theta_to_d(185.0, 1.54056)


def test_load_pattern_and_peak_extraction(tmp_path: Path):
    # Synthetic 3-peak trace with header comment and small baseline
    x = np.linspace(20.0, 60.0, 2001)
    centers = [28.44, 47.30, 56.12]
    heights = [1000.0, 550.0, 300.0]
    y = np.full_like(x, 10.0)
    for c, h in zip(centers, heights):
        y += h * np.exp(-0.5 * ((x - c) / 0.08) ** 2)

    xy_file = tmp_path / "sample.xy"
    lines = ["# synthetic test pattern", "# wavelength: 1.54056"]
    lines.extend(f"{xi:.4f} {yi:.4f}" for xi, yi in zip(x, y))
    xy_file.write_text("\n".join(lines) + "\n", encoding="utf-8")

    loaded = load_pattern_file(xy_file, wavelength_a=1.54056)
    assert loaded["n_points"] == 2001
    assert math.isclose(loaded["header_wavelength_hint_a"], 1.54056, rel_tol=1e-6)

    peaks_res = extract_peaks(loaded["two_theta_deg"], loaded["intensity"], wavelength_a=1.54056)
    assert peaks_res["n_peaks"] == 3
    found_pos = [p["two_theta_deg"] for p in peaks_res["peaks"]]
    for expected, actual in zip(centers, found_pos):
        assert abs(expected - actual) < 0.01


def test_plausibility_flags_catch_overdense_and_tiny_cells():
    bad_cell = {
        "a_a": 1.2,
        "b_a": 2.0,
        "c_a": 3.0,
        "alpha_deg": 90.0,
        "beta_deg": 90.0,
        "gamma_deg": 90.0,
        "volume_a3": 7.2,
        "n_calc_lines": 120,
        "unindexed_in_20": 4,
    }
    flags = assess_candidate_plausibility(bad_cell, n_obs=15)
    assert "very_short_axis_lt_2A" in flags
    assert "unphysically_small_volume" in flags
    assert "high_predicted_line_density" in flags
    assert "multiple_unindexed_peaks" in flags


def test_graceful_degradation_when_external_tools_missing(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    dummy_peaks = [
        {"two_theta_deg": 28.44, "intensity": 100.0, "d_a": 3.1355},
        {"two_theta_deg": 47.30, "intensity": 55.0, "d_a": 1.9201},
        {"two_theta_deg": 56.12, "intensity": 30.0, "d_a": 1.6375},
        {"two_theta_deg": 69.13, "intensity": 10.0, "d_a": 1.3577},
    ]
    res_g2 = run_gsas2_indexing(dummy_peaks, gsas2_python=str(tmp_path / "nonexistent_python.exe"))
    # Even if fallback finds local GSAS-II, check explicit missing FullProf input rejection
    assert res_g2["status"] in {"unavailable", "ok", "no_solution"}

    bad_pcr = tmp_path / "bad.pcr"
    bad_pcr.write_text("", encoding="ascii")
    bad_dat = tmp_path / "bad.dat"
    bad_dat.write_text("", encoding="ascii")
    res_fp = run_fullprof(bad_pcr, bad_dat, executable=tmp_path / "missing_fp2k.exe")
    assert res_fp["status"] == "input_error"
    assert res_fp["error"] is not None
