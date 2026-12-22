#!/usr/bin/env python3
"""Check local Python packages, PXRD software interfaces, and desktop availability."""

from __future__ import annotations

import argparse
import ctypes
import importlib
import importlib.metadata
import os
from pathlib import Path
import platform
import subprocess
import sys
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from pxrd_common import (
    active_python_info,
    find_executable,
    find_gsas2_installation,
    gsas2_subprocess_env,
    write_json,
)


def check_python_package(module_name: str, dist_name: str | None = None) -> dict[str, Any]:
    """Verify both importability and installed version of a Python dependency."""
    dist = dist_name or module_name
    try:
        mod = importlib.import_module(module_name)
        try:
            version = importlib.metadata.version(dist)
        except importlib.metadata.PackageNotFoundError:
            version = getattr(mod, "__version__", "unknown")
        return {"available": True, "version": str(version), "module": module_name}
    except Exception as exc:
        return {"available": False, "error": f"{type(exc).__name__}: {exc}"}


def check_pymatgen_xrd() -> dict[str, Any]:
    """Verify pymatgen XRDCalculator and CifParser are actually importable and usable."""
    info = check_python_package("pymatgen")
    if not info["available"]:
        return info
    try:
        from pymatgen.analysis.diffraction.xrd import XRDCalculator
        from pymatgen.core import Lattice, Structure

        struct = Structure(Lattice.cubic(5.431), ["Si", "Si"], [[0, 0, 0], [0.25, 0.25, 0.25]])
        pat = XRDCalculator(wavelength=1.54056).get_pattern(struct, two_theta_range=(20.0, 60.0))
        info["xrd_smoke_ok"] = len(pat.x) >= 2
        info["smoke_reflection_count"] = int(len(pat.x))
    except Exception as exc:
        info["xrd_smoke_ok"] = False
        info["error"] = f"{type(exc).__name__}: {exc}"
    return info


def check_gsas2(override_python: str | None = None, timeout_s: float = 20.0) -> dict[str, Any]:
    """Verify GSAS-II interpreter and real imports of GSASIIindex & GSASIIscriptable."""
    found = find_gsas2_installation(override_python=override_python)
    if not found["python_exe"]:
        return {"available": False, "reason": "GSAS-II python interpreter not found", **found}

    pkg_dir = found["package_dir"]
    probe = (
        "import json, sys\n"
        f"pkg = {pkg_dir!r}\n"
        "if pkg and pkg not in sys.path: sys.path.insert(0, pkg)\n"
        "from GSASII import GSASIIindex as g2i, GSASIIscriptable as g2s\n"
        "info = {\n"
        "  'python_version': sys.version.split()[0],\n"
        "  'has_DoIndexPeaks': hasattr(g2i, 'DoIndexPeaks'),\n"
        "  'has_G2Project': hasattr(g2s, 'G2Project'),\n"
        "  'module_path': getattr(g2s, '__file__', None),\n"
        "}\n"
        "print('GSAS2_PROBE_JSON:' + json.dumps(info))\n"
    )
    try:
        proc = subprocess.run(
            [found["python_exe"], "-B", "-c", probe],
            env=gsas2_subprocess_env(found["dll_dir"]),
            capture_output=True,
            text=True,
            timeout=timeout_s,
            creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
        )
        stdout = proc.stdout or ""
        stderr = proc.stderr or ""
        marker = "GSAS2_PROBE_JSON:"
        parsed = None
        for line in stdout.splitlines():
            if line.startswith(marker):
                import json

                parsed = json.loads(line[len(marker) :])
                break
        if proc.returncode == 0 and parsed and parsed.get("has_DoIndexPeaks") and parsed.get("has_G2Project"):
            return {
                "available": True,
                "interface_verified": True,
                **found,
                **parsed,
            }
        return {
            "available": False,
            "interface_verified": False,
            "exit_code": proc.returncode,
            "stderr_tail": stderr.strip().splitlines()[-8:],
            **found,
        }
    except subprocess.TimeoutExpired:
        return {"available": False, "interface_verified": False, "error": "probe timed out", **found}
    except OSError as exc:
        return {"available": False, "interface_verified": False, "error": str(exc), **found}


def check_fullprof(override_exe: str | None = None, timeout_s: float = 10.0) -> dict[str, Any]:
    """Verify FullProf fp2k executable exists and responds when invoked."""
    exe = find_executable(
        "fp2k.exe" if os.name == "nt" else "fp2k",
        env_var="PXRD_FULLPROF_EXE",
        override=override_exe,
        common_paths=[
            r"C:\FullProf_Suite\fp2k.exe",
            r"D:\FullProf_Suite\fp2k.exe",
            r"E:\FullProf_Suite\fp2k.exe",
        ],
    )
    if not exe:
        return {"available": False, "path": None, "reason": "fp2k executable not found"}
    try:
        proc = subprocess.run(
            [str(exe)],
            stdin=subprocess.DEVNULL,
            capture_output=True,
            timeout=timeout_s,
            creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
        )
        text = proc.stdout.decode("latin1", errors="replace")
        banner = next((ln.strip() for ln in text.splitlines() if "FullProf" in ln), None)
        return {
            "available": True,
            "interface_verified": bool(banner),
            "path": str(exe),
            "version_banner": banner,
        }
    except Exception as exc:
        return {"available": False, "path": str(exe), "error": str(exc)}


def check_treor90(override_exe: str | None = None) -> dict[str, Any]:
    """Verify TREOR90 executable availability."""
    exe = find_executable(
        "treor90.exe" if os.name == "nt" else "treor90",
        env_var="PXRD_TREOR90_EXE",
        override=override_exe,
        common_paths=[
            r"C:\FullProf_Suite\treor90.exe",
            r"D:\FullProf_Suite\treor90.exe",
            r"E:\FullProf_Suite\treor90.exe",
        ],
    )
    if not exe:
        return {"available": False, "path": None, "reason": "treor90 executable not found"}
    return {
        "available": True,
        "path": str(exe),
        "invocation": "stdin filename prompt in isolated working directory",
    }


def check_gui_binary(
    name: str,
    env_var: str,
    common_paths: list[str],
    override_exe: str | None = None,
) -> dict[str, Any]:
    """Check presence of a legacy Windows GUI binary without launching it."""
    exe = find_executable(name, env_var=env_var, override=override_exe, common_paths=common_paths)
    return {
        "available": exe is not None,
        "path": str(exe) if exe else None,
        "mode": "interactive_windows_gui_only",
    }


def check_interactive_windows_desktop() -> dict[str, Any]:
    """Detect whether an interactive Windows desktop session appears accessible."""
    if os.name != "nt":
        return {"available": False, "reason": f"non-Windows OS ({platform.system()})"}
    try:
        user32 = ctypes.windll.user32
        h_winsta = user32.GetProcessWindowStation()
        session_name = os.environ.get("SESSIONNAME", "")
        desktop_ok = bool(h_winsta)
        return {
            "available": desktop_ok,
            "session_name": session_name or "unknown",
            "note": "Desktop presence does not by itself authorize GUI automation; verify user authorization.",
        }
    except Exception as exc:
        return {"available": False, "error": str(exc)}


def collect_environment_report(args: argparse.Namespace) -> dict[str, Any]:
    """Run all lightweight environment checks and summarize available routes."""
    py_pkgs = {
        "numpy": check_python_package("numpy"),
        "scipy": check_python_package("scipy"),
        "matplotlib": check_python_package("matplotlib"),
        "pymatgen": check_pymatgen_xrd(),
    }
    gsas2 = check_gsas2(override_python=args.gsas2_python)
    fullprof = check_fullprof(override_exe=args.fullprof_exe)
    treor90 = check_treor90(override_exe=args.treor90_exe)
    chekcell = check_gui_binary(
        "chekcell.exe",
        "PXRD_CHEKCELL_EXE",
        [r"E:\Workshop\Checkcell\chekcell.exe", r"C:\Checkcell\chekcell.exe"],
        override_exe=args.chekcell_exe,
    )
    powdercell = check_gui_binary(
        "PCW.EXE",
        "PXRD_POWDERCELL_EXE",
        [r"E:\Workshop\pcw\PCW.EXE", r"C:\PowderCell\PCW.EXE"],
        override_exe=args.powdercell_exe,
    )
    desktop = check_interactive_windows_desktop()

    routes = {
        "forward_simulation": bool(py_pkgs["pymatgen"].get("xrd_smoke_ok")),
        "peak_analysis": bool(py_pkgs["numpy"]["available"] and py_pkgs["scipy"]["available"]),
        "blind_indexing_gsas2": bool(gsas2.get("available")),
        "blind_indexing_treor90": bool(treor90.get("available")),
        "phase_screening": bool(py_pkgs["pymatgen"].get("xrd_smoke_ok") and py_pkgs["scipy"]["available"]),
        "lebail_or_rietveld_gsas2": bool(gsas2.get("available")),
        "lebail_or_rietveld_fullprof": bool(fullprof.get("available")),
        "gui_chekcell": bool(chekcell.get("available") and desktop.get("available")),
        "gui_powdercell": bool(powdercell.get("available") and desktop.get("available")),
    }

    return {
        "python": active_python_info(),
        "os": {"system": platform.system(), "release": platform.release(), "machine": platform.machine()},
        "python_packages": py_pkgs,
        "external_software": {
            "gsas2": gsas2,
            "fullprof": fullprof,
            "treor90": treor90,
            "chekcell": chekcell,
            "powdercell": powdercell,
        },
        "interactive_windows_desktop": desktop,
        "available_routes": routes,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gsas2-python", help="Override path to GSAS-II python executable")
    parser.add_argument("--fullprof-exe", help="Override path to FullProf fp2k executable")
    parser.add_argument("--treor90-exe", help="Override path to TREOR90 executable")
    parser.add_argument("--chekcell-exe", help="Override path to Chekcell executable")
    parser.add_argument("--powdercell-exe", help="Override path to PowderCell executable")
    parser.add_argument("--output", help="Optional path to save JSON report")
    parser.add_argument("--json", action="store_true", help="Print JSON output (default)")
    args = parser.parse_args()

    report = collect_environment_report(args)
    text = write_json(report, args.output)
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
