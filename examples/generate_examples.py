#!/usr/bin/env python3
"""Generate small, deterministic, explicitly labeled synthetic PXRD examples."""

from __future__ import annotations

from pathlib import Path
import sys

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = REPO_ROOT / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from simulate_pattern import compute_ideal_reflections, inspect_cif, render_exploratory_profile


def write_xy(path: Path, header: list[str], x: np.ndarray, y: np.ndarray) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = [f"# {h}" for h in header]
    for xi, yi in zip(x, y):
        lines.append(f"{float(xi):.4f} {float(yi):.4f}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> int:
    struct_dir = REPO_ROOT / "examples" / "structures"
    data_dir = REPO_ROOT / "examples" / "data"

    # 1. Synthetic Si (Cu Ka1, 1.54056 A, small zero shift +0.03 deg, exploratory profile)
    si_struct, _ = inspect_cif(struct_dir / "si_diamond.cif")
    si_refls = compute_ideal_reflections(si_struct, wavelength_a=1.54056, two_theta_min=18.0, two_theta_max=102.0, scaled=False)
    x_si, y_si = render_exploratory_profile(
        [(si_refls, 1.0, 1.54056)],
        two_theta_min=20.0,
        two_theta_max=100.0,
        step_deg=0.02,
        fwhm_deg=0.14,
        eta=0.35,
        zero_shift_deg=0.03,
        background_level=2.0,
        noise_std=0.25,
        seed=42,
        normalize_max=1000.0,
    )
    write_xy(
        data_dir / "synthetic_si_cuka1.xy",
        [
            "SYNTHETIC PXRD EXAMPLE (not experimental measurement)",
            "source_cif: examples/structures/si_diamond.cif (a=5.4310 A, Fd-3m)",
            "wavelength: 1.54056 A (Cu Ka1), zero_shift_deg: +0.03, fwhm_deg: 0.14",
        ],
        x_si,
        y_si,
    )

    # 2. Synthetic two-phase TiO2 mixture (rutile + anatase, Cu Ka1)
    rut_struct, _ = inspect_cif(struct_dir / "tio2_rutile.cif")
    ana_struct, _ = inspect_cif(struct_dir / "tio2_anatase.cif")
    rut_refls = compute_ideal_reflections(rut_struct, wavelength_a=1.54056, two_theta_min=18.0, two_theta_max=82.0, scaled=False)
    ana_refls = compute_ideal_reflections(ana_struct, wavelength_a=1.54056, two_theta_min=18.0, two_theta_max=82.0, scaled=False)
    x_mix, y_mix = render_exploratory_profile(
        [(rut_refls, 0.6, 1.54056), (ana_refls, 0.4, 1.54056)],
        two_theta_min=20.0,
        two_theta_max=80.0,
        step_deg=0.02,
        fwhm_deg=0.16,
        eta=0.30,
        zero_shift_deg=0.0,
        background_level=2.5,
        noise_std=0.35,
        seed=7,
        normalize_max=1000.0,
    )
    write_xy(
        data_dir / "synthetic_tio2_mixture_rutile_anatase.xy",
        [
            "SYNTHETIC TWO-PHASE PXRD EXAMPLE (not experimental measurement)",
            "components: TiO2 rutile (0.6 scale) + TiO2 anatase (0.4 scale)",
            "wavelength: 1.54056 A (Cu Ka1), fwhm_deg: 0.16",
        ],
        x_mix,
        y_mix,
    )

    # 3. Synthetic NaCl at Mo Ka1 (0.70930 A) for wrong-wavelength mismatch testing
    nacl_struct, _ = inspect_cif(struct_dir / "nacl_rocksalt.cif")
    nacl_refls = compute_ideal_reflections(nacl_struct, wavelength_a=0.70930, two_theta_min=8.0, two_theta_max=52.0, scaled=False)
    x_mo, y_mo = render_exploratory_profile(
        [(nacl_refls, 1.0, 0.70930)],
        two_theta_min=10.0,
        two_theta_max=50.0,
        step_deg=0.02,
        fwhm_deg=0.10,
        eta=0.25,
        zero_shift_deg=0.0,
        background_level=1.5,
        noise_std=0.20,
        seed=99,
        normalize_max=1000.0,
    )
    write_xy(
        data_dir / "synthetic_nacl_moka1.xy",
        [
            "SYNTHETIC PXRD EXAMPLE (not experimental measurement)",
            "source_cif: examples/structures/nacl_rocksalt.cif (a=5.6402 A, Fm-3m)",
            "wavelength: 0.70930 A (Mo Ka1) — useful for testing wrong-wavelength rejection",
        ],
        x_mo,
        y_mo,
    )

    # 4. Synthetic TiO2 rutile (Cu Ka1, 20-105 deg, ~18+ clean peaks for blind indexing)
    rut_idx_refls = compute_ideal_reflections(rut_struct, wavelength_a=1.54056, two_theta_min=20.0, two_theta_max=108.0, scaled=False)
    x_rut, y_rut = render_exploratory_profile(
        [(rut_idx_refls, 1.0, 1.54056)],
        two_theta_min=24.0,
        two_theta_max=105.0,
        step_deg=0.01,
        fwhm_deg=0.10,
        eta=0.25,
        zero_shift_deg=0.0,
        background_level=1.5,
        noise_std=0.15,
        seed=12,
        normalize_max=1000.0,
    )
    write_xy(
        data_dir / "synthetic_tio2_rutile_cuka1.xy",
        [
            "SYNTHETIC PXRD EXAMPLE (not experimental measurement)",
            "source_cif: examples/structures/tio2_rutile.cif (a=4.5937 A, c=2.9587 A, P42/mnm)",
            "wavelength: 1.54056 A (Cu Ka1), fwhm_deg: 0.10 — suitable for blind cell indexing (15+ peaks)",
        ],
        x_rut,
        y_rut,
    )

    print("Generated 4 synthetic PXRD examples in", data_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
