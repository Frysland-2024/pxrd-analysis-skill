"""Live tests against locally installed GSAS-II, TREOR90, and FullProf.

These tests run real crystallographic executables (never mocked) and skip cleanly
when a given external program is not installed (e.g. on GitHub Actions).
"""

from __future__ import annotations

import json
import math
from pathlib import Path
import subprocess
import sys

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = REPO_ROOT / "scripts"
STRUCT_DIR = REPO_ROOT / "examples" / "structures"
DATA_DIR = REPO_ROOT / "examples" / "data"

if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from pxrd_common import find_executable, find_gsas2_installation

GSAS2_INFO = find_gsas2_installation()
FP2K_EXE = find_executable("fp2k.exe", env_var="PXRD_FULLPROF_EXE", common_paths=[r"C:\FullProf_Suite\fp2k.exe"])
TREOR90_EXE = find_executable("treor90.exe", env_var="PXRD_TREOR90_EXE", common_paths=[r"C:\FullProf_Suite\treor90.exe"])


@pytest.mark.external
@pytest.mark.skipif(not GSAS2_INFO["python_exe"], reason="GSAS-II not installed")
def test_gsas2_blind_indexing_on_synthetic_rutile(tmp_path: Path):
    peaks_json = tmp_path / "rutile_peaks.json"
    subprocess.run(
        [
            sys.executable,
            str(SCRIPTS_DIR / "analyze_peaks.py"),
            str(DATA_DIR / "synthetic_tio2_rutile_cuka1.xy"),
            "--wavelength",
            "CuKa1",
            "--min-prominence-rel",
            "0.01",
            "--out-json",
            str(peaks_json),
        ],
        capture_output=True,
        text=True,
        check=True,
    )

    idx_json = tmp_path / "rutile_index.json"
    subprocess.run(
        [
            sys.executable,
            str(SCRIPTS_DIR / "index_cell.py"),
            str(peaks_json),
            "--wavelength",
            "CuKa1",
            "--engine",
            "gsas2",
            "--post-compare-cif",
            str(STRUCT_DIR / "tio2_rutile.cif"),
            "--out-json",
            str(idx_json),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    res = json.loads(idx_json.read_text(encoding="utf-8"))
    g2 = res["results"]["gsas2"]
    assert g2["status"] == "ok"
    assert g2["n_candidates"] >= 1
    post = res["post_indexing_reference_comparison"]["gsas2"]["candidate_comparisons"]
    assert any(item["within_2pct_axes_and_5pct_vol"] for item in post), f"No blind cell matched rutile: {g2['candidates'][:5]}"


@pytest.mark.external
@pytest.mark.skipif(not TREOR90_EXE, reason="TREOR90 not installed")
def test_treor90_blind_indexing_on_synthetic_rutile(tmp_path: Path):
    peaks_json = tmp_path / "rutile_peaks.json"
    subprocess.run(
        [
            sys.executable,
            str(SCRIPTS_DIR / "analyze_peaks.py"),
            str(DATA_DIR / "synthetic_tio2_rutile_cuka1.xy"),
            "--wavelength",
            "CuKa1",
            "--min-prominence-rel",
            "0.01",
            "--out-json",
            str(peaks_json),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    idx_json = tmp_path / "rutile_treor.json"
    subprocess.run(
        [
            sys.executable,
            str(SCRIPTS_DIR / "index_cell.py"),
            str(peaks_json),
            "--wavelength",
            "CuKa1",
            "--engine",
            "treor90",
            "--post-compare-cif",
            str(STRUCT_DIR / "tio2_rutile.cif"),
            "--out-json",
            str(idx_json),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    res = json.loads(idx_json.read_text(encoding="utf-8"))
    tr = res["results"]["treor90"]
    assert tr["status"] == "ok"
    assert tr["n_candidates"] >= 1
    post = res["post_indexing_reference_comparison"]["treor90"]["candidate_comparisons"]
    assert any(item["within_2pct_axes_and_5pct_vol"] for item in post), f"TREOR90 cell did not match rutile: {tr['candidates']}"


@pytest.mark.external
@pytest.mark.skipif(not GSAS2_INFO["python_exe"], reason="GSAS-II not installed")
def test_gsas2_staged_lebail_on_synthetic_si(tmp_path: Path):
    out_json = tmp_path / "si_lebail.json"
    out_plot = tmp_path / "si_lebail.png"
    keep_dir = tmp_path / "kept"
    proc = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS_DIR / "run_gsas2_fit.py"),
            str(DATA_DIR / "synthetic_si_cuka1.xy"),
            "--cifs",
            str(STRUCT_DIR / "si_diamond.cif"),
            "--wavelength",
            "CuKa1",
            "--mode",
            "lebail",
            "--refine-cell",
            "--refine-zero",
            "--refine-profile",
            "--keep-dir",
            str(keep_dir),
            "--out-json",
            str(out_json),
            "--out-plot",
            str(out_plot),
        ],
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0, f"GSAS-II Le Bail failed: {proc.stdout}\n{proc.stderr}"
    res = json.loads(out_json.read_text(encoding="utf-8"))
    assert res["status"] == "ok"
    st = res["final_state"]
    assert st["physical_ok"] is True
    assert st["aborted"] is False
    assert st["rwp_pct"] is not None and st["rwp_pct"] < 15.0
    assert math.isclose(st["phases"][0]["a_a"], 5.431, abs_tol=0.02)
    assert out_plot.is_file() and out_plot.stat().st_size > 1000
    assert (keep_dir / "accepted.gpx").is_file()


@pytest.mark.external
@pytest.mark.skipif(not FP2K_EXE, reason="FullProf fp2k not installed")
def test_fullprof_local_examples_and_bad_input_rejection(tmp_path: Path):
    examples_dir = FP2K_EXE.parent / "Examples"
    pcr = examples_dir / "pbso.pcr"
    dat = examples_dir / "pbsox.dat"
    if not (pcr.is_file() and dat.is_file()):
        pytest.skip("FullProf PbSO4 example pair not present in local FullProf_Suite/Examples")

    out_json = tmp_path / "fp_pbso.json"
    out_plot = tmp_path / "fp_pbso.png"
    proc = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS_DIR / "run_fullprof.py"),
            str(pcr),
            str(dat),
            "--out-json",
            str(out_json),
            "--out-plot",
            str(out_plot),
        ],
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0, f"FullProf run failed: {proc.stdout}\n{proc.stderr}"
    res = json.loads(out_json.read_text(encoding="utf-8"))
    assert res["status"] == "ok"
    assert res["normal_end"] is True
    assert res["convergence_cycle"] is not None
    assert "whole_pattern" in res["metrics"]
    assert "bragg_points_only" in res["metrics"]
    assert out_plot.is_file() and out_plot.stat().st_size > 1000

    # Also verify bad/truncated data is rejected cleanly (never misreported as ok)
    bad_dat = tmp_path / "corrupt.dat"
    bad_dat.write_text("NOT A VALID FULLPROF DATA FILE\n", encoding="ascii")
    bad_proc = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS_DIR / "run_fullprof.py"),
            str(pcr),
            str(bad_dat),
        ],
        capture_output=True,
        text=True,
    )
    assert bad_proc.returncode != 0
    bad_res = json.loads(bad_proc.stdout)
    assert bad_res["status"] != "ok"
