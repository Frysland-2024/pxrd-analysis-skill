"""Integration tests depending on pymatgen, numpy, scipy, and public example CIFs."""

from __future__ import annotations

import json
import math
from pathlib import Path
import subprocess
import sys

import pytest

pymatgen = pytest.importorskip("pymatgen")

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = REPO_ROOT / "scripts"
STRUCT_DIR = REPO_ROOT / "examples" / "structures"
DATA_DIR = REPO_ROOT / "examples" / "data"

if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from simulate_pattern import (
    apply_march_dollase_to_reflections,
    compute_ideal_reflections,
    inspect_cif,
    render_exploratory_profile,
)


def test_si_diamond_reflections_and_bragg():
    struct, info = inspect_cif(STRUCT_DIR / "si_diamond.cif")
    assert info["formula"] == "Si"
    assert info["spacegroup_symbol"] == "Fd-3m"
    assert info["parser_warnings"] == []

    refls = compute_ideal_reflections(struct, wavelength_a=1.54056, two_theta_min=20.0, two_theta_max=90.0)
    assert len(refls) >= 6
    assert all(r["bragg_verified"] for r in refls)
    # Si (111) at Cu Ka1 (1.54056 A, a=5.4310 A) is ~28.442 deg
    assert math.isclose(refls[0]["two_theta_deg"], 28.442, abs_tol=0.02)
    assert math.isclose(refls[0]["d_a"], 3.1356, abs_tol=0.002)


def test_march_dollase_modifies_reflection_intensities_physically():
    struct, _ = inspect_cif(STRUCT_DIR / "tio2_rutile.cif")
    refls = compute_ideal_reflections(struct, wavelength_a=1.54056, two_theta_min=20.0, two_theta_max=70.0)
    textured = apply_march_dollase_to_reflections(struct, refls, (1, 1, 0), r=0.6)
    # (110) aligned with preferred axis (cos_alpha=1) should be enhanced when r < 1 (P = r^-3 > 1)
    assert textured[0]["march_dollase_factor"] > 1.0
    assert textured[0]["intensity"] > refls[0]["intensity"]


def test_exploratory_doublet_and_cli_simulation(tmp_path: Path):
    out_json = tmp_path / "si_sim.json"
    out_xy = tmp_path / "si_sim.xy"
    out_plot = tmp_path / "si_sim.png"
    proc = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS_DIR / "simulate_pattern.py"),
            str(STRUCT_DIR / "si_diamond.cif"),
            "--wavelength",
            "CuKa1",
            "--mode",
            "exploratory",
            "--doublet",
            "cu",
            "--two-theta-min",
            "20",
            "--two-theta-max",
            "80",
            "--out-json",
            str(out_json),
            "--out-xy",
            str(out_xy),
            "--out-plot",
            str(out_plot),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    data = json.loads(out_json.read_text(encoding="utf-8"))
    assert data["simulation_grade"] == "exploratory_uncalibrated_profile"
    assert data["calibrated_for_specific_instrument"] is False
    assert data["all_bragg_verified"] is True
    assert out_xy.is_file() and out_xy.stat().st_size > 100
    assert out_plot.is_file() and out_plot.stat().st_size > 1000


def test_phase_screening_distinguishes_two_phase_tio2_mixture(tmp_path: Path):
    mix_xy = DATA_DIR / "synthetic_tio2_mixture_rutile_anatase.xy"
    assert mix_xy.is_file(), "Run examples/generate_examples.py first"

    out_json = tmp_path / "screen_mix.json"
    subprocess.run(
        [
            sys.executable,
            str(SCRIPTS_DIR / "screen_phases.py"),
            str(mix_xy),
            "--candidates",
            str(STRUCT_DIR / "tio2_rutile.cif"),
            str(STRUCT_DIR / "tio2_anatase.cif"),
            str(STRUCT_DIR / "si_diamond.cif"),
            str(STRUCT_DIR / "nacl_rocksalt.cif"),
            "--wavelength",
            "CuKa1",
            "--two-theta-min",
            "20",
            "--two-theta-max",
            "80",
            "--tolerance-deg",
            "0.12",
            "--out-json",
            str(out_json),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    res = json.loads(out_json.read_text(encoding="utf-8"))
    top_mix = res["two_phase_hypotheses"][0]
    assert set(top_mix["phases"]) == {"tio2_rutile", "tio2_anatase"}
    assert top_mix["combined_coverage_pct"] >= 90.0
    assert top_mix["gain_over_best_single"] >= 3


def test_wrong_wavelength_detection_in_phase_screening(tmp_path: Path):
    # synthetic_nacl_moka1.xy was generated at Mo Ka1 (0.70930 A).
    # Screening it under Cu Ka1 (1.54056 A) should yield poor coverage & an ambiguity warning.
    mo_xy = DATA_DIR / "synthetic_nacl_moka1.xy"
    assert mo_xy.is_file()

    out_json = tmp_path / "wrong_lam.json"
    subprocess.run(
        [
            sys.executable,
            str(SCRIPTS_DIR / "screen_phases.py"),
            str(mo_xy),
            "--candidates",
            str(STRUCT_DIR / "nacl_rocksalt.cif"),
            "--wavelength",
            "CuKa1",
            "--two-theta-min",
            "10",
            "--two-theta-max",
            "50",
            "--tolerance-deg",
            "0.15",
            "--out-json",
            str(out_json),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    res = json.loads(out_json.read_text(encoding="utf-8"))
    assert res["single_phase_candidates"][0]["obs_coverage_pct"] < 50.0
    assert len(res["ambiguity_and_cautions"]) >= 1
