"""Shared crystallographic constants, unit conversions, I/O, and tool discovery."""

from __future__ import annotations

import json
import math
import os
from pathlib import Path
import re
import shutil
import sys
from typing import Any

import numpy as np

# Standard X-ray wavelengths in Angstrom (international tables / common lab sources).
WAVELENGTH_ALIASES: dict[str, float] = {
    "cuka": 1.54184,
    "cuka1": 1.54056,
    "cuka2": 1.54439,
    "moka": 0.71073,
    "moka1": 0.70930,
    "moka2": 0.71359,
    "coka": 1.79026,
    "coka1": 1.78897,
    "coka2": 1.79285,
    "feka": 1.93735,
    "feka1": 1.93604,
    "crka": 2.29100,
    "crka1": 2.28970,
    "agka": 0.56087,
    "agka1": 0.55941,
}

# Verified K-alpha doublet pairs: (lambda_1_A, lambda_2_A, default_i2_over_i1).
DOUBLET_PRESETS: dict[str, tuple[float, float, float]] = {
    "cu": (1.54056, 1.54439, 0.5),
    "mo": (0.70930, 0.71359, 0.5),
    "co": (1.78897, 1.79285, 0.5),
    "fe": (1.93604, 1.93998, 0.5),
    "cr": (2.28970, 2.29361, 0.5),
}

_FLOAT_TOKEN = re.compile(r"^[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][-+]?\d+)?$")


def resolve_wavelength(value: str | float) -> tuple[float, str]:
    """Resolve a numeric wavelength (Angstrom) or standard alias into (lambda_A, label)."""
    if isinstance(value, (int, float)):
        lam = float(value)
        if not math.isfinite(lam) or lam <= 0:
            raise ValueError(f"Wavelength must be positive and finite, got {value!r}")
        return lam, f"{lam:.6f} A"
    text = str(value).strip()
    if not text:
        raise ValueError("Wavelength cannot be empty")
    key = re.sub(r"[\s_\-]+", "", text).lower()
    if key in WAVELENGTH_ALIASES:
        return WAVELENGTH_ALIASES[key], text
    try:
        lam = float(text)
    except ValueError as exc:
        valid = ", ".join(sorted(WAVELENGTH_ALIASES))
        raise ValueError(f"Unknown wavelength {value!r}. Use Angstrom float or one of: {valid}") from exc
    if not math.isfinite(lam) or lam <= 0:
        raise ValueError(f"Wavelength must be positive and finite, got {value!r}")
    return lam, f"{lam:.6f} A"


def two_theta_to_d(two_theta_deg: np.ndarray | float, wavelength_a: float) -> np.ndarray | float:
    """Convert 2theta (degrees) to d-spacing (Angstrom) via Bragg's law."""
    if not math.isfinite(wavelength_a) or wavelength_a <= 0:
        raise ValueError("wavelength_a must be positive and finite")
    arr = np.asarray(two_theta_deg, dtype=np.float64)
    if np.any((arr <= 0.0) | (arr >= 180.0)):
        raise ValueError("2theta values must lie strictly in (0, 180) degrees")
    d_vals = wavelength_a / (2.0 * np.sin(np.deg2rad(arr / 2.0)))
    return float(d_vals) if np.ndim(two_theta_deg) == 0 else d_vals


def d_to_two_theta(d_a: np.ndarray | float, wavelength_a: float) -> np.ndarray | float:
    """Convert d-spacing (Angstrom) to 2theta (degrees) via Bragg's law."""
    if not math.isfinite(wavelength_a) or wavelength_a <= 0:
        raise ValueError("wavelength_a must be positive and finite")
    arr = np.asarray(d_a, dtype=np.float64)
    if np.any(arr <= 0.0):
        raise ValueError("d-spacing values must be strictly positive")
    sin_theta = wavelength_a / (2.0 * arr)
    if np.any(sin_theta >= 1.0):
        raise ValueError("d-spacing too small for the specified wavelength (sin(theta) >= 1)")
    tt = 2.0 * np.rad2deg(np.arcsin(sin_theta))
    return float(tt) if np.ndim(d_a) == 0 else tt


def q_to_d(q_inv_a: np.ndarray | float, *, q_unit: str = "inv_A") -> np.ndarray | float:
    """Convert scattering vector magnitude Q to d-spacing (Angstrom) using d = 2*pi/Q."""
    arr = np.asarray(q_inv_a, dtype=np.float64)
    if np.any(arr <= 0.0):
        raise ValueError("Q values must be strictly positive")
    unit = q_unit.strip().lower()
    if unit in {"inv_a", "1/a", "a-1", "angstrom-1"}:
        d_vals = (2.0 * math.pi) / arr
    elif unit in {"inv_nm", "1/nm", "nm-1"}:
        d_vals = (20.0 * math.pi) / arr
    else:
        raise ValueError(f"Unsupported Q unit {q_unit!r}; use 'inv_A' or 'inv_nm'")
    return float(d_vals) if np.ndim(q_inv_a) == 0 else d_vals


def check_bragg_consistency(
    two_theta_deg: float,
    d_a: float,
    wavelength_a: float,
    *,
    rel_tol: float = 1e-4,
) -> bool:
    """Independently verify 2 * d * sin(theta) == lambda within relative tolerance."""
    if not (math.isfinite(two_theta_deg) and math.isfinite(d_a) and math.isfinite(wavelength_a)):
        return False
    if not (0.0 < two_theta_deg < 180.0 and d_a > 0.0 and wavelength_a > 0.0):
        return False
    lhs = 2.0 * d_a * math.sin(math.radians(two_theta_deg / 2.0))
    return math.isclose(lhs, wavelength_a, rel_tol=rel_tol)


def _is_float(token: str) -> bool:
    return bool(_FLOAT_TOKEN.match(token))


def load_pattern_file(
    path: str | Path,
    *,
    x_unit: str = "2theta",
    wavelength_a: float | None = None,
) -> dict[str, Any]:
    """Read a two- or three-column PXRD text file without modifying the source.

    Supports whitespace- or comma-separated .xy, .x_y, .xye, .dat, .csv, .txt, .prn
    with optional header/comment lines (#, !, //, ;, *, or non-numeric headers).
    """
    src = Path(path)
    if not src.is_file():
        raise FileNotFoundError(f"Pattern file not found: {src}")
    if src.stat().st_size == 0:
        raise ValueError(f"Pattern file is empty: {src}")

    raw_text = src.read_text(encoding="utf-8", errors="replace")
    header_lines: list[str] = []
    xs: list[float] = []
    ys: list[float] = []
    es: list[float] = []

    for line in raw_text.splitlines():
        stripped = line.strip()
        if not stripped:
            continue
        if stripped[0] in {"#", "!", ";", "*"} or stripped.startswith("//"):
            header_lines.append(stripped)
            continue
        tokens = [t for t in re.split(r"[\s,;]+", stripped) if t]
        if len(tokens) < 2 or not (_is_float(tokens[0]) and _is_float(tokens[1])):
            if not xs:
                header_lines.append(stripped)
                continue
            # Ignore trailing footer notes after numeric block
            continue
        x_val = float(tokens[0].replace("D", "E").replace("d", "e"))
        y_val = float(tokens[1].replace("D", "E").replace("d", "e"))
        if not (math.isfinite(x_val) and math.isfinite(y_val)):
            continue
        xs.append(x_val)
        ys.append(y_val)
        if len(tokens) >= 3 and _is_float(tokens[2]):
            e_val = float(tokens[2].replace("D", "E").replace("d", "e"))
            if math.isfinite(e_val) and e_val > 0:
                es.append(e_val)

    if len(xs) < 2:
        raise ValueError(f"Could not parse at least 2 numeric (x, y) rows from {src}")

    x_arr = np.asarray(xs, dtype=np.float64)
    y_arr = np.asarray(ys, dtype=np.float64)
    sigma_arr = np.asarray(es, dtype=np.float64) if len(es) == len(xs) else None

    # Detect header wavelength hint if present (informational only; never silently overrides explicit arg)
    header_wavelength = None
    for hline in header_lines:
        m = re.search(r"(?:wavelength|lambda)\s*[:=]\s*([0-9]*\.?[0-9]+)", hline, re.I)
        if m:
            cand = float(m.group(1))
            if 0.05 < cand < 10.0:
                header_wavelength = cand
                break

    unit = x_unit.strip().lower()
    if unit in {"2theta", "2theta_deg", "deg"}:
        order = np.argsort(x_arr, kind="mergesort")
        two_theta = x_arr[order]
        intensity = y_arr[order]
        sigma = sigma_arr[order] if sigma_arr is not None else None
        d_spacing = two_theta_to_d(two_theta, wavelength_a) if wavelength_a else None
    elif unit in {"d", "d_a", "angstrom"}:
        if wavelength_a is None:
            raise ValueError("Converting d-spacing axis to 2theta requires an explicit wavelength")
        tt = d_to_two_theta(x_arr, wavelength_a)
        order = np.argsort(tt, kind="mergesort")
        two_theta = tt[order]
        intensity = y_arr[order]
        sigma = sigma_arr[order] if sigma_arr is not None else None
        d_spacing = x_arr[order]
    elif unit in {"q", "q_inv_a", "q_inv_nm"}:
        if wavelength_a is None:
            raise ValueError("Converting Q axis to 2theta requires an explicit wavelength")
        q_u = "inv_nm" if unit == "q_inv_nm" else "inv_A"
        d_vals = q_to_d(x_arr, q_unit=q_u)
        tt = d_to_two_theta(d_vals, wavelength_a)
        order = np.argsort(tt, kind="mergesort")
        two_theta = tt[order]
        intensity = y_arr[order]
        sigma = sigma_arr[order] if sigma_arr is not None else None
        d_spacing = d_vals[order]
    else:
        raise ValueError(f"Unsupported x_unit {x_unit!r}; use '2theta', 'd', 'q_inv_a', or 'q_inv_nm'")

    diffs = np.diff(two_theta)
    positive_diffs = diffs[diffs > 0]
    median_step = float(np.median(positive_diffs)) if positive_diffs.size else 0.0

    return {
        "source_path": str(src),
        "x_unit_input": unit,
        "n_points": int(two_theta.size),
        "two_theta_deg": two_theta,
        "intensity": intensity,
        "sigma": sigma,
        "d_spacing_a": d_spacing,
        "range_deg": [float(two_theta[0]), float(two_theta[-1])],
        "median_step_deg": round(median_step, 6),
        "header_lines": header_lines[:20],
        "header_wavelength_hint_a": header_wavelength,
    }


def _first_existing(candidates: list[Path]) -> Path | None:
    for cand in candidates:
        if cand and cand.is_file():
            return cand.resolve()
    return None


def find_gsas2_installation(override_python: str | Path | None = None) -> dict[str, Any]:
    """Locate GSAS-II Python interpreter, package root, and Windows DLL directory."""
    py_candidates: list[Path] = []
    if override_python:
        py_candidates.append(Path(override_python))
    env_py = os.environ.get("PXRD_GSAS2_PYTHON")
    if env_py:
        py_candidates.append(Path(env_py))

    home = Path.home()
    common_roots = [
        Path("E:/GSASII"),
        Path("C:/GSASII"),
        Path("C:/g2full"),
        home / "g2full",
        home / "gsas2full",
        home / "GSAS-II",
    ]
    for root in common_roots:
        py_candidates.append(root / "python.exe")
        py_candidates.append(root / "bin" / "python")

    python_exe = _first_existing(py_candidates)
    pkg_dir: Path | None = None
    dll_dir: Path | None = None

    if python_exe is not None:
        base = python_exe.parent
        for rel in ("GSAS-II", "GSASII", "../GSAS-II"):
            cand = (base / rel).resolve()
            if (cand / "GSASII").is_dir() or (cand / "GSASIIscriptable.py").is_file():
                pkg_dir = cand
                break
        lib_bin = base / "Library" / "bin"
        if lib_bin.is_dir():
            dll_dir = lib_bin.resolve()

    return {
        "python_exe": str(python_exe) if python_exe else None,
        "package_dir": str(pkg_dir) if pkg_dir else None,
        "dll_dir": str(dll_dir) if dll_dir else None,
    }


def find_executable(
    name: str,
    *,
    env_var: str,
    override: str | Path | None = None,
    common_paths: list[str] | None = None,
) -> Path | None:
    """Resolve an external executable via CLI override, env var, PATH, or common install paths."""
    candidates: list[Path] = []
    if override:
        candidates.append(Path(override))
    env_val = os.environ.get(env_var)
    if env_val:
        candidates.append(Path(env_val))
    which_hit = shutil.which(name)
    if which_hit:
        candidates.append(Path(which_hit))
    for item in common_paths or []:
        candidates.append(Path(item))
    return _first_existing(candidates)


def gsas2_subprocess_env(dll_dir: str | None) -> dict[str, str]:
    """Return child-process environment with GSAS-II native DLL directory prepended."""
    env = os.environ.copy()
    if dll_dir:
        existing = env.get("PATH", "")
        env["PATH"] = f"{dll_dir}{os.pathsep}{existing}" if existing else dll_dir
    return env


def write_json(data: Any, path: str | Path | None = None) -> str:
    """Serialize JSON cleanly (rejecting NaN/Inf) and optionally write to disk."""
    text = json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False)
    if path is not None:
        out = Path(path)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(text + "\n", encoding="utf-8")
    return text


def active_python_info() -> dict[str, Any]:
    """Return interpreter version and path."""
    return {
        "executable": sys.executable,
        "version": sys.version.split()[0],
        "platform": sys.platform,
    }
