#!/usr/bin/env python3
"""Forward PXRD calculation from a CIF: ideal Bragg table, exploratory profile, and overlay."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path
import sys
from typing import Any

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from pxrd_common import (
    DOUBLET_PRESETS,
    check_bragg_consistency,
    load_pattern_file,
    resolve_wavelength,
    write_json,
)


def _three_index_hkl(value: Any) -> tuple[int, int, int]:
    hkl = tuple(int(v) for v in value)
    if len(hkl) == 3:
        return hkl
    if len(hkl) == 4:
        return hkl[0], hkl[1], hkl[3]
    raise ValueError(f"Unsupported HKL rank: {hkl}")


def march_dollase_factor(cos_alpha: np.ndarray, r: float) -> np.ndarray:
    """Return March-Dollase preferred-orientation factor P(alpha; r)."""
    if not math.isfinite(r) or r <= 0:
        raise ValueError("March-Dollase parameter r must be positive and finite")
    c = np.clip(np.abs(np.asarray(cos_alpha, dtype=np.float64)), 0.0, 1.0)
    return ((r * r * c * c) + ((1.0 / r) * (1.0 - c * c))) ** (-1.5)


def inspect_cif(
    cif_path: str | Path,
    *,
    structure_index: int = 0,
    allow_warnings: bool = False,
    symprec: float = 0.01,
) -> tuple[Any, dict[str, Any]]:
    """Parse and inspect a CIF structure before computing diffraction peaks."""
    from pymatgen.io.cif import CifParser
    from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

    src = Path(cif_path)
    if not src.is_file():
        raise FileNotFoundError(f"CIF file not found: {src}")

    parser = CifParser(str(src))
    structures = parser.parse_structures(primitive=False, check_occu=True, on_error="raise")
    warnings_list = list(parser.warnings)
    if warnings_list and not allow_warnings:
        raise ValueError(
            f"CIF parser reported warnings (pass --allow-cif-warnings only after review): {warnings_list}"
        )
    if not 0 <= structure_index < len(structures):
        raise ValueError(f"structure_index={structure_index} out of range for {len(structures)} blocks")

    structure = structures[structure_index]
    sga = SpacegroupAnalyzer(structure, symprec=symprec)
    lat = structure.lattice
    occupancies = []
    for idx, site in enumerate(structure.sites):
        comp_dict = {str(el): round(float(amt), 6) for el, amt in site.species.items()}
        occupancies.append(
            {
                "site_index": idx,
                "species": comp_dict,
                "total_occupancy": round(float(sum(site.species.values())), 6),
                "frac_coords": [round(float(c), 6) for c in site.frac_coords],
            }
        )

    summary = {
        "cif_path": str(src),
        "structure_block_index": structure_index,
        "num_blocks_in_cif": len(structures),
        "parser_warnings": warnings_list,
        "formula": structure.composition.reduced_formula,
        "full_formula": structure.composition.formula,
        "num_sites": len(structure),
        "spacegroup_symbol": sga.get_space_group_symbol(),
        "spacegroup_number": int(sga.get_space_group_number()),
        "crystal_system": sga.get_crystal_system(),
        "symprec": symprec,
        "lattice": {
            "a_a": round(float(lat.a), 6),
            "b_a": round(float(lat.b), 6),
            "c_a": round(float(lat.c), 6),
            "alpha_deg": round(float(lat.alpha), 4),
            "beta_deg": round(float(lat.beta), 4),
            "gamma_deg": round(float(lat.gamma), 4),
            "volume_a3": round(float(lat.volume), 4),
        },
        "is_ordered": bool(structure.is_ordered),
        "sites": occupancies,
    }
    return structure, summary


def compute_ideal_reflections(
    structure: Any,
    *,
    wavelength_a: float,
    two_theta_min: float = 5.0,
    two_theta_max: float = 90.0,
    min_rel_intensity: float = 0.0,
    scaled: bool = True,
) -> list[dict[str, Any]]:
    """Compute ideal Bragg reflection table with independent Bragg's law verification."""
    from pymatgen.analysis.diffraction.xrd import XRDCalculator

    if not (0.0 < two_theta_min < two_theta_max < 180.0):
        raise ValueError("two_theta_range must satisfy 0 < min < max < 180 degrees")

    calc = XRDCalculator(wavelength=wavelength_a, symprec=0)
    pattern = calc.get_pattern(
        structure,
        scaled=scaled,
        two_theta_range=(two_theta_min, two_theta_max),
    )

    rows: list[dict[str, Any]] = []
    for angle, intensity, d_val, families in zip(
        pattern.x, pattern.y, pattern.d_hkls, pattern.hkls, strict=True
    ):
        angle_f = float(angle)
        int_f = float(intensity)
        d_f = float(d_val)
        if not math.isfinite(int_f) or int_f < min_rel_intensity:
            continue
        if not families:
            raise ValueError("pymatgen returned a reflection without HKL family metadata")
        bragg_ok = check_bragg_consistency(angle_f, d_f, wavelength_a, rel_tol=1e-4)
        if not bragg_ok:
            raise ValueError(
                f"Bragg consistency check failed at 2theta={angle_f:.5f} deg, d={d_f:.5f} A, lambda={wavelength_a:.6f} A"
            )
        formatted_families = [
            {"hkl": [int(x) for x in fam["hkl"]], "multiplicity": int(fam.get("multiplicity", 1))}
            for fam in families
        ]
        rows.append(
            {
                "two_theta_deg": round(angle_f, 5),
                "d_a": round(d_f, 5),
                "intensity": round(int_f, 4),
                "hkls": formatted_families,
                "overlapping_families": len(formatted_families) > 1,
                "bragg_verified": True,
            }
        )
    return rows


def apply_march_dollase_to_reflections(
    structure: Any,
    reflections: list[dict[str, Any]],
    preferred_hkl: tuple[int, int, int],
    r: float,
) -> list[dict[str, Any]]:
    """Apply reflection-aware March-Dollase preferred orientation to stick intensities."""
    recip = structure.lattice.reciprocal_lattice_crystallographic
    axis_vec = np.asarray(recip.get_cartesian_coords(preferred_hkl), dtype=np.float64)
    norm_axis = float(np.linalg.norm(axis_vec))
    if norm_axis <= 0:
        raise ValueError(f"Invalid preferred HKL {preferred_hkl}")
    axis_unit = axis_vec / norm_axis

    out: list[dict[str, Any]] = []
    for row in reflections:
        fams = row["hkls"]
        factors = []
        weights = []
        for fam in fams:
            hkl3 = _three_index_hkl(fam["hkl"])
            vec = np.asarray(recip.get_cartesian_coords(hkl3), dtype=np.float64)
            n = float(np.linalg.norm(vec))
            cos_a = float(abs(np.dot(vec / n, axis_unit))) if n > 0 else 0.0
            factors.append(float(march_dollase_factor(np.array([cos_a]), r)[0]))
            weights.append(float(fam["multiplicity"]))
        mult_factor = float(np.average(factors, weights=weights))
        updated = dict(row)
        updated["intensity"] = round(float(row["intensity"]) * mult_factor, 4)
        updated["march_dollase_factor"] = round(mult_factor, 5)
        out.append(updated)
    return out


def _fwhm_at_angle(
    two_theta_deg: float,
    *,
    base_fwhm_deg: float,
    wavelength_a: float,
    caglioti: tuple[float, float, float] | None = None,
    crystallite_size_nm: float | None = None,
    microstrain: float | None = None,
) -> float:
    """Compute effective FWHM (deg) from instrumental + optional size/strain terms."""
    theta_rad = math.radians(two_theta_deg / 2.0)
    if caglioti is not None:
        u, v, w = caglioti
        t = math.tan(theta_rad)
        var_inst = max(u * t * t + v * t + w, 1e-6)
        fwhm_inst = math.sqrt(var_inst)
    else:
        fwhm_inst = base_fwhm_deg

    fwhm_size = 0.0
    if crystallite_size_nm is not None and crystallite_size_nm > 0:
        # Scherrer: beta_rad = K * lambda / (D * cos(theta)), K=0.9, D in Angstrom
        d_a = crystallite_size_nm * 10.0
        fwhm_size = math.degrees((0.9 * wavelength_a) / (d_a * max(math.cos(theta_rad), 1e-4)))

    fwhm_strain = 0.0
    if microstrain is not None and microstrain > 0:
        # Stokes-Wilson / Williamson-Hall: beta_rad = 4 * epsilon * tan(theta)
        fwhm_strain = math.degrees(4.0 * microstrain * math.tan(theta_rad))

    return max(math.sqrt(fwhm_inst**2 + fwhm_size**2 + fwhm_strain**2), 1e-4)


def render_exploratory_profile(
    reflections_by_component: list[tuple[list[dict[str, Any]], float, float]],
    *,
    two_theta_min: float,
    two_theta_max: float,
    step_deg: float = 0.02,
    fwhm_deg: float = 0.12,
    eta: float = 0.3,
    zero_shift_deg: float = 0.0,
    caglioti: tuple[float, float, float] | None = None,
    crystallite_size_nm: float | None = None,
    microstrain: float | None = None,
    background_level: float = 0.0,
    noise_std: float = 0.0,
    seed: int = 0,
    normalize_max: float = 100.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Render an area-normalized pseudo-Voigt exploratory profile on a regular 2theta grid.

    reflections_by_component: list of (reflection_rows, component_weight, wavelength_a).
    Note: exploratory uncalibrated rendering, not a calibrated instrument model.
    """
    if not (0.0 <= eta <= 1.0):
        raise ValueError("Pseudo-Voigt mixing parameter eta must be in [0, 1]")
    if step_deg <= 0 or fwhm_deg <= 0:
        raise ValueError("step_deg and fwhm_deg must be positive")

    n_pts = int(round((two_theta_max - two_theta_min) / step_deg)) + 1
    grid = two_theta_min + np.arange(n_pts, dtype=np.float64) * step_deg
    grid[-1] = two_theta_max
    y = np.zeros_like(grid)

    ln2 = math.log(2.0)
    sqrt_ln2_pi = math.sqrt(ln2 / math.pi)

    for rows, weight, lam in reflections_by_component:
        if weight <= 0:
            continue
        for row in rows:
            center = float(row["two_theta_deg"]) + zero_shift_deg
            amp = float(row["intensity"]) * weight
            if amp <= 0:
                continue
            fwhm = _fwhm_at_angle(
                max(min(center, 179.0), 1.0),
                base_fwhm_deg=fwhm_deg,
                wavelength_a=lam,
                caglioti=caglioti,
                crystallite_size_nm=crystallite_size_nm,
                microstrain=microstrain,
            )
            half_w = fwhm / 2.0
            radius = max(8.0 * fwhm, 1.5)
            lo = max(0, int(math.floor((center - radius - grid[0]) / step_deg)))
            hi = min(len(grid), int(math.ceil((center + radius - grid[0]) / step_deg)) + 1)
            if lo >= hi:
                continue
            dx = grid[lo:hi] - center
            gauss = (sqrt_ln2_pi / half_w) * np.exp(-ln2 * (dx / half_w) ** 2)
            lorentz = (1.0 / (math.pi * half_w)) / (1.0 + (dx / half_w) ** 2)
            y[lo:hi] += amp * ((1.0 - eta) * gauss + eta * lorentz)

    max_val = float(np.max(y)) if y.size else 0.0
    if max_val > 0 and normalize_max > 0:
        y = y * (normalize_max / max_val)

    if background_level > 0:
        # Smooth gently decaying background across 2theta
        t = (grid - grid[0]) / max(grid[-1] - grid[0], 1e-6)
        y = y + background_level * (1.0 + 0.35 * np.exp(-3.0 * t))

    if noise_std > 0:
        rng = np.random.default_rng(seed)
        y = np.clip(y + rng.normal(0.0, noise_std, size=y.shape), 0.0, None)

    return grid, y


def plot_overlay(
    out_png: str | Path,
    *,
    title: str,
    calc_x: np.ndarray | None,
    calc_y: np.ndarray | None,
    sticks: list[dict[str, Any]],
    exp_pattern: dict[str, Any] | None = None,
) -> None:
    """Save an overlay plot of calculated sticks/profile and optional experimental trace."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(9.5, 4.8), dpi=160)
    if exp_pattern is not None:
        ex = exp_pattern["two_theta_deg"]
        ey = exp_pattern["intensity"]
        ey_max = float(np.max(ey)) if ey.size else 1.0
        ey_norm = (ey / ey_max) * 100.0 if ey_max > 0 else ey
        ax.plot(ex, ey_norm, color="#1f2937", lw=1.0, label="Experimental (max-normalized for overlay)")

    if calc_x is not None and calc_y is not None:
        cy_max = float(np.max(calc_y)) if calc_y.size else 1.0
        cy_norm = (calc_y / cy_max) * 100.0 if cy_max > 0 else calc_y
        ax.plot(calc_x, cy_norm, color="#dc2626", lw=1.1, alpha=0.85, label="Exploratory simulated profile")

    if sticks:
        sx = [r["two_theta_deg"] for r in sticks]
        sy = [r["intensity"] for r in sticks]
        s_max = max(sy) if sy else 1.0
        sy_norm = [(v / s_max) * 100.0 for v in sy] if s_max > 0 else sy
        ax.vlines(sx, 0.0, sy_norm, color="#2563eb", lw=0.9, alpha=0.65, label="Ideal Bragg sticks")

    ax.set_xlabel(r"$2\theta$ (deg)")
    ax.set_ylabel("Relative Intensity (a.u.)")
    ax.set_title(title)
    ax.legend(frameon=False, fontsize=8.5)
    ax.grid(True, alpha=0.22)
    fig.tight_layout()
    out = Path(out_png)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out)
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cif", type=Path, help="Input CIF file")
    parser.add_argument("--wavelength", default="CuKa1", help="Wavelength in Angstrom or alias (e.g. CuKa1, CuKa, MoKa1)")
    parser.add_argument("--two-theta-min", type=float, default=10.0)
    parser.add_argument("--two-theta-max", type=float, default=80.0)
    parser.add_argument("--mode", choices=["ideal", "exploratory"], default="ideal")
    parser.add_argument("--doublet", choices=sorted(DOUBLET_PRESETS), help="Optional K-alpha1/K-alpha2 doublet preset (exploratory mode)")
    parser.add_argument("--doublet-ratio", type=float, default=None, help="Override I(Ka2)/I(Ka1) ratio (default 0.5)")
    parser.add_argument("--step", type=float, default=0.02, help="2theta step for exploratory profile")
    parser.add_argument("--fwhm", type=float, default=0.12, help="Constant FWHM (deg) for exploratory profile")
    parser.add_argument("--eta", type=float, default=0.3, help="Pseudo-Voigt Lorentzian fraction [0, 1]")
    parser.add_argument("--zero-shift", type=float, default=0.0, help="Global 2theta zero shift (deg)")
    parser.add_argument("--caglioti", nargs=3, type=float, metavar=("U", "V", "W"), help="Optional Caglioti U V W (deg^2)")
    parser.add_argument("--crystallite-size-nm", type=float, default=None, help="Optional Scherrer crystallite size (nm)")
    parser.add_argument("--microstrain", type=float, default=None, help="Optional dimensionless microstrain epsilon")
    parser.add_argument("--preferred-hkl", nargs=3, type=int, metavar=("H", "K", "L"), help="Optional March-Dollase preferred orientation HKL")
    parser.add_argument("--march-r", type=float, default=1.0, help="March-Dollase parameter r (1.0 = isotropic)")
    parser.add_argument("--background", type=float, default=0.0, help="Exploratory background level relative to max=100")
    parser.add_argument("--noise-std", type=float, default=0.0, help="Exploratory Gaussian noise std relative to max=100")
    parser.add_argument("--seed", type=int, default=0, help="RNG seed for exploratory noise")
    parser.add_argument("--structure-index", type=int, default=0)
    parser.add_argument("--allow-cif-warnings", action="store_true")
    parser.add_argument("--experimental", type=Path, help="Optional experimental .xy/.dat file for visual overlay")
    parser.add_argument("--out-json", type=Path, help="Optional output JSON summary")
    parser.add_argument("--out-table", type=Path, help="Optional output CSV reflection table")
    parser.add_argument("--out-xy", type=Path, help="Optional output two-column exploratory profile (.xy)")
    parser.add_argument("--out-plot", type=Path, help="Optional output PNG overlay plot")
    args = parser.parse_args()

    lam_a, lam_label = resolve_wavelength(args.wavelength)
    structure, struct_info = inspect_cif(
        args.cif,
        structure_index=args.structure_index,
        allow_warnings=args.allow_cif_warnings,
    )

    reflections = compute_ideal_reflections(
        structure,
        wavelength_a=lam_a,
        two_theta_min=args.two_theta_min,
        two_theta_max=args.two_theta_max,
        scaled=True,
    )

    if args.preferred_hkl is not None and abs(args.march_r - 1.0) > 1e-9:
        reflections = apply_march_dollase_to_reflections(
            structure, reflections, tuple(args.preferred_hkl), args.march_r
        )
        max_i = max((r["intensity"] for r in reflections), default=1.0)
        if max_i > 0:
            for r in reflections:
                r["intensity"] = round((r["intensity"] / max_i) * 100.0, 4)

    calc_x = None
    calc_y = None
    simulation_grade = "ideal_bragg_sticks"

    if args.mode == "exploratory":
        simulation_grade = "exploratory_uncalibrated_profile"
        # Include a small angular margin when computing unscaled sticks before cropping
        pad_lo = max(0.5, args.two_theta_min - 2.0)
        pad_hi = min(179.5, args.two_theta_max + 2.0)
        components: list[tuple[list[dict[str, Any]], float, float]] = []
        if args.doublet:
            l1, l2, default_ratio = DOUBLET_PRESETS[args.doublet]
            ratio = default_ratio if args.doublet_ratio is None else args.doublet_ratio
            r1 = compute_ideal_reflections(structure, wavelength_a=l1, two_theta_min=pad_lo, two_theta_max=pad_hi, scaled=False)
            r2 = compute_ideal_reflections(structure, wavelength_a=l2, two_theta_min=pad_lo, two_theta_max=pad_hi, scaled=False)
            if args.preferred_hkl is not None and abs(args.march_r - 1.0) > 1e-9:
                r1 = apply_march_dollase_to_reflections(structure, r1, tuple(args.preferred_hkl), args.march_r)
                r2 = apply_march_dollase_to_reflections(structure, r2, tuple(args.preferred_hkl), args.march_r)
            components.append((r1, 1.0, l1))
            components.append((r2, ratio, l2))
        else:
            r1 = compute_ideal_reflections(structure, wavelength_a=lam_a, two_theta_min=pad_lo, two_theta_max=pad_hi, scaled=False)
            if args.preferred_hkl is not None and abs(args.march_r - 1.0) > 1e-9:
                r1 = apply_march_dollase_to_reflections(structure, r1, tuple(args.preferred_hkl), args.march_r)
            components.append((r1, 1.0, lam_a))

        calc_x, calc_y = render_exploratory_profile(
            components,
            two_theta_min=args.two_theta_min,
            two_theta_max=args.two_theta_max,
            step_deg=args.step,
            fwhm_deg=args.fwhm,
            eta=args.eta,
            zero_shift_deg=args.zero_shift,
            caglioti=tuple(args.caglioti) if args.caglioti else None,
            crystallite_size_nm=args.crystallite_size_nm,
            microstrain=args.microstrain,
            background_level=args.background,
            noise_std=args.noise_std,
            seed=args.seed,
        )
        if args.out_xy:
            args.out_xy.parent.mkdir(parents=True, exist_ok=True)
            lines = [
                f"# synthetic exploratory PXRD profile (uncalibrated) from {args.cif.name}",
                f"# wavelength_A={lam_a:.6f} doublet={args.doublet or 'none'} fwhm_deg={args.fwhm} zero_shift_deg={args.zero_shift}",
            ]
            for xi, yi in zip(calc_x, calc_y):
                lines.append(f"{xi:.4f} {yi:.4f}")
            args.out_xy.write_text("\n".join(lines) + "\n", encoding="utf-8")

    if args.out_table:
        args.out_table.parent.mkdir(parents=True, exist_ok=True)
        with args.out_table.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh)
            writer.writerow(["two_theta_deg", "d_A", "I_rel", "hkls", "overlapping_families"])
            for row in reflections:
                hkl_str = "; ".join(f"{tuple(f['hkl'])}x{f['multiplicity']}" for f in row["hkls"])
                writer.writerow([row["two_theta_deg"], row["d_a"], row["intensity"], hkl_str, row["overlapping_families"]])

    exp_pat = None
    if args.experimental:
        exp_pat = load_pattern_file(args.experimental, wavelength_a=lam_a)

    if args.out_plot:
        plot_overlay(
            args.out_plot,
            title=f"{struct_info['formula']} ({struct_info['spacegroup_symbol']}) — {simulation_grade}",
            calc_x=calc_x,
            calc_y=calc_y,
            sticks=reflections,
            exp_pattern=exp_pat,
        )

    result = {
        "simulation_grade": simulation_grade,
        "calibrated_for_specific_instrument": False,
        "wavelength_a": lam_a,
        "wavelength_label": lam_label,
        "two_theta_range_deg": [args.two_theta_min, args.two_theta_max],
        "structure": struct_info,
        "n_reflections": len(reflections),
        "all_bragg_verified": all(r["bragg_verified"] for r in reflections),
        "reflections": reflections,
        "outputs": {
            "table_csv": str(args.out_table) if args.out_table else None,
            "profile_xy": str(args.out_xy) if args.out_xy else None,
            "overlay_plot": str(args.out_plot) if args.out_plot else None,
        },
    }
    text = write_json(result, args.out_json)
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
