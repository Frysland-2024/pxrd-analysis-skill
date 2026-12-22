#!/usr/bin/env python3
"""Isolated GSAS-II staged Le Bail (or optional Rietveld) runner with rollback and native checks."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from pxrd_common import (
    DOUBLET_PRESETS,
    find_gsas2_installation,
    gsas2_subprocess_env,
    load_pattern_file,
    resolve_wavelength,
    write_json,
)


def write_default_instprm(
    dest: Path,
    *,
    wavelength_a: float,
    doublet: str | None = None,
    doublet_ratio: float = 0.5,
) -> None:
    """Write a clean GSAS-II PXC instrument parameter file (explicitly exploratory unless user supplies calibrated .instprm)."""
    lines = [
        "#GSAS-II instrument parameter file; do not add/delete items!",
        "Type:PXC",
        "Bank:1.0",
    ]
    if doublet and doublet.lower() in DOUBLET_PRESETS:
        l1, l2, default_r = DOUBLET_PRESETS[doublet.lower()]
        r = doublet_ratio if doublet_ratio is not None else default_r
        lines.extend([f"Lam1:{l1:.6f}", f"Lam2:{l2:.6f}", f"I(L2)/I(L1):{r:.4f}"])
    else:
        lines.append(f"Lam:{wavelength_a:.6f}")
    lines.extend([
        "Zero:0.0",
        "Polariz.:0.5",
        "Azimuth:0.0",
        "U:2.0",
        "V:-2.0",
        "W:5.0",
        "X:1.0",
        "Y:1.0",
        "Z:0.0",
        "SH/L:0.002",
        "",
    ])
    dest.write_text("\n".join(lines), encoding="ascii")


def write_xye_working_copy(pattern_path: Path, dest_xye: Path) -> tuple[float, float, int]:
    """Convert a 2- or 3-column text pattern into Topas-style XYE without altering the original."""
    loaded = load_pattern_file(pattern_path)
    xs = loaded["two_theta_deg"]
    ys = loaded["intensity"]
    es = loaded["sigma"]
    rows = []
    for idx in range(len(xs)):
        x = float(xs[idx])
        y = float(ys[idx])
        e = float(es[idx]) if es is not None else math.sqrt(max(y, 1.0))
        rows.append(f"{x:.5f} {y:.5f} {e:.5f}\n")
    dest_xye.write_text("".join(rows), encoding="ascii")
    return float(xs[0]), float(xs[-1]), int(len(xs))


def plot_fit_residual(profile_csv: Path, out_png: Path, title: str) -> None:
    """Plot observed, calculated, background, and difference curves from profile CSV."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    xs, yobs, ycalc, ybkg, ydiff = [], [], [], [], []
    with profile_csv.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            xs.append(float(row["two_theta_deg"]))
            yobs.append(float(row["y_obs"]))
            ycalc.append(float(row["y_calc"]))
            ybkg.append(float(row["y_bkg"]))
            ydiff.append(float(row["y_diff"]))

    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(9.5, 5.6), dpi=160, sharex=True, gridspec_kw={"height_ratios": [3.2, 1.1]}
    )
    ax1.plot(xs, yobs, color="#1f2937", lw=0.85, label="Observed")
    ax1.plot(xs, ycalc, color="#dc2626", lw=1.0, alpha=0.9, label="Calculated")
    ax1.plot(xs, ybkg, color="#6b7280", lw=0.8, ls="--", label="Background")
    ax1.set_ylabel("Intensity")
    ax1.set_title(title)
    ax1.legend(frameon=False, fontsize=8.5)
    ax1.grid(True, alpha=0.22)

    ax2.axhline(0.0, color="#9ca3af", lw=0.7)
    ax2.plot(xs, ydiff, color="#2563eb", lw=0.8, label="Obs - Calc")
    ax2.set_xlabel(r"$2\theta$ (deg)")
    ax2.set_ylabel("Diff")
    ax2.grid(True, alpha=0.22)

    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png)
    plt.close(fig)


GSAS2_WORKER_SCRIPT = r'''
import csv
import json
import math
from pathlib import Path
import shutil
import sys

cfg = json.loads(sys.stdin.read())
pkg_dir = cfg["pkg_dir"]
if pkg_dir and pkg_dir not in sys.path:
    sys.path.insert(0, pkg_dir)

from GSASII import GSASIIscriptable as G2sc

work = Path(cfg["work_dir"])
accepted_gpx = work / "accepted.gpx"
trial_gpx = work / "trial.gpx"

def read_state(gpx_file):
    proj = G2sc.G2Project(gpxfile=str(gpx_file))
    hist = proj.histograms()[0]
    cov = proj.data.get("Covariance", {}).get("data", {})
    rvals = cov.get("Rvals", {})
    converged = bool(rvals.get("converged", False))
    aborted = bool(rvals.get("Aborted", False))
    rwp = float(rvals.get("Rwp", hist.get_wR()))
    rf = float(rvals.get("RF", float("nan"))) if "RF" in rvals else None
    gof = float(rvals.get("GOF", float("nan"))) if "GOF" in rvals else None
    inst = hist.getHistEntryValue(["Instrument Parameters"])[0]
    zero_deg = float(inst["Zero"][1]) if "Zero" in inst else 0.0
    phases_info = []
    phys_ok = math.isfinite(rwp) and rwp >= 0 and abs(zero_deg) < 2.0
    refl_dict = hist.reflections()
    for ph in proj.phases():
        cell = ph.get_cell()
        refls = refl_dict.get(ph.name, {}).get("RefList", [])
        a, b, c = float(cell["length_a"]), float(cell["length_b"]), float(cell["length_c"])
        al = float(cell.get("angle_alpha", cell.get("alpha", 90.0)))
        be = float(cell.get("angle_beta", cell.get("beta", 90.0)))
        ga = float(cell.get("angle_gamma", cell.get("gamma", 90.0)))
        vol = float(cell["volume"])
        if min(a, b, c) <= 1.0 or vol <= 5.0 or not all(20.0 < ang < 160.0 for ang in (al, be, ga)):
            phys_ok = False
        phases_info.append({
            "name": ph.name,
            "a_a": round(a, 6), "b_a": round(b, 6), "c_a": round(c, 6),
            "alpha_deg": round(al, 4), "beta_deg": round(be, 4), "gamma_deg": round(ga, 4),
            "volume_a3": round(vol, 4),
            "n_reflections": len(refls),
            "lebail_enabled": bool(ph.data["Histograms"][hist.name].get("LeBail", False)),
        })
    return {
        "converged": converged,
        "aborted": aborted,
        "rwp_pct": round(rwp, 4) if math.isfinite(rwp) else None,
        "gof": round(gof, 4) if (gof is not None and math.isfinite(gof)) else None,
        "zero_deg": round(zero_deg, 5),
        "W": round(float(inst["W"][1]), 5) if "W" in inst else None,
        "X": round(float(inst["X"][1]), 5) if "X" in inst else None,
        "Y": round(float(inst["Y"][1]), 5) if "Y" in inst else None,
        "SH_L": round(float(inst["SH/L"][1]), 5) if "SH/L" in inst else None,
        "physical_ok": phys_ok,
        "phases": phases_info,
    }

# Stage 0: Create project, add histogram & phases, run 1-cycle init to populate RefList
proj = G2sc.G2Project(newgpx=str(accepted_gpx))
hist = proj.add_powder_histogram(cfg["xye_path"], cfg["instprm_path"], fmthint="Topas xye")
hist.set_refinements({"Limits": [cfg["lo"], cfg["hi"]]})
for idx, cif_path in enumerate(cfg["cifs"]):
    ph = proj.add_phase(cif_path, phasename=f"phase_{idx+1}_{Path(cif_path).stem}", histograms=[hist])
    ph.set_refinements({"LeBail": False, "Cell": False})

hist.set_refinements({"Background": {"type": "chebyschev-1", "no. coeffs": 4, "refine": True}})
proj.set_Controls("cycles", 1)
proj.save()
proj.do_refinements([{}])
proj.save()

stages_log = []
s0 = read_state(accepted_gpx)
stages_log.append({"stage": "init_reflist", "accepted": True, **s0})
if any(p["n_reflections"] == 0 for p in s0["phases"]):
    print("GSAS2_FIT_JSON:" + json.dumps({"status": "failed", "error": "Empty RefList after initialization", "stages": stages_log}))
    raise SystemExit(0)

def run_trial_stage(name, configure_fn, cycles, allow_worse_rwp=False):
    shutil.copy2(accepted_gpx, trial_gpx)
    tproj = G2sc.G2Project(gpxfile=str(trial_gpx))
    thist = tproj.histograms()[0]
    tphases = tproj.phases()
    configure_fn(tproj, thist, tphases)
    tproj.set_Controls("cycles", cycles)
    tproj.save()
    try:
        tproj.do_refinements([{}])
        tproj.save()
        st = read_state(trial_gpx)
    except Exception as exc:
        stages_log.append({"stage": name, "accepted": False, "error": f"{type(exc).__name__}: {exc}"})
        return False

    prev_rwp = stages_log[-1].get("rwp_pct")
    ok = (not st["aborted"]) and st["physical_ok"] and (st["rwp_pct"] is not None)
    if not allow_worse_rwp and prev_rwp is not None and st["rwp_pct"] is not None:
        if st["rwp_pct"] > prev_rwp * 1.15 + 1.0:
            ok = False
            st["rejection_reason"] = "rwp_degraded_beyond_tolerance"
    if ok:
        shutil.copy2(trial_gpx, accepted_gpx)
    stages_log.append({"stage": name, "accepted": ok, **st})
    return ok

mode = cfg["mode"]
if mode == "lebail":
    def cfg_lb_fixed(p, h, phs):
        for ph in phs:
            ph.data["Histograms"][h.name]["LeBail"] = True
            ph.set_refinements({"Cell": False})
        h.set_refinements({"Background": {"type": "chebyschev-1", "no. coeffs": 4, "refine": True}})
    run_trial_stage("lebail_fixed_cell", cfg_lb_fixed, cycles=4, allow_worse_rwp=True)

    if cfg["refine_cell"] or cfg["refine_zero"]:
        def cfg_cell_zero(p, h, phs):
            for ph in phs:
                ph.set_refinements({"Cell": bool(cfg["refine_cell"])})
            if cfg["refine_zero"]:
                h.set_refinements({"Instrument Parameters": ["Zero"]})
        run_trial_stage("lebail_cell_and_zero", cfg_cell_zero, cycles=6)

    if cfg["refine_profile"]:
        def cfg_profile(p, h, phs):
            params = ["W", "X", "Y"]
            if cfg["refine_zero"]:
                params.insert(0, "Zero")
            h.set_refinements({"Instrument Parameters": params})
        run_trial_stage("lebail_profile_WXY", cfg_profile, cycles=8)
else:
    # Rietveld mode: scale + background, then optional cell/zero, then bounded W
    def cfg_riet_scale(p, h, phs):
        for ph in phs:
            ph.data["Histograms"][h.name]["LeBail"] = False
            ph.set_refinements({"Cell": False})
        h.set_refinements({"Background": {"type": "chebyschev-1", "no. coeffs": 4, "refine": True}, "Sample Parameters": ["Scale"]})
    run_trial_stage("rietveld_scale_bkg", cfg_riet_scale, cycles=4, allow_worse_rwp=True)

    if cfg["refine_cell"] or cfg["refine_zero"]:
        def cfg_riet_cell(p, h, phs):
            for ph in phs:
                ph.set_refinements({"Cell": bool(cfg["refine_cell"])})
            if cfg["refine_zero"]:
                h.set_refinements({"Instrument Parameters": ["Zero"]})
        run_trial_stage("rietveld_cell_zero", cfg_riet_cell, cycles=6)

    if cfg["refine_profile"]:
        def cfg_riet_prof(p, h, phs):
            params = ["W"]
            if cfg["refine_zero"]:
                params.insert(0, "Zero")
            h.set_refinements({"Instrument Parameters": params})
        run_trial_stage("rietveld_profile_W", cfg_riet_prof, cycles=6)

# Export final accepted profile & reflections
final_proj = G2sc.G2Project(gpxfile=str(accepted_gpx))
final_hist = final_proj.histograms()[0]
final_state = read_state(accepted_gpx)

profile_csv = work / "profile.csv"
x = final_hist.getdata("x")
yobs = final_hist.getdata("yobs")
ycalc = final_hist.getdata("ycalc")
ybkg = final_hist.getdata("background")
ydiff = final_hist.getdata("residual")
with profile_csv.open("w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["two_theta_deg", "y_obs", "y_calc", "y_bkg", "y_diff"])
    for xi, yo, yc, yb, yd in zip(x, yobs, ycalc, ybkg, ydiff):
        w.writerow([f"{float(xi):.5f}", f"{float(yo):.5f}", f"{float(yc):.5f}", f"{float(yb):.5f}", f"{float(yd):.5f}"])

any_stage_ok = any(s.get("accepted") for s in stages_log[1:])
status = "ok" if (any_stage_ok and final_state["physical_ok"] and not final_state["aborted"]) else "failed"
out = {
    "status": status,
    "mode": mode,
    "n_points": int(len(x)),
    "final_state": final_state,
    "stages": stages_log,
}
print("GSAS2_FIT_JSON:" + json.dumps(out))
'''


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pattern", type=Path, help="Input experimental/synthetic pattern (.xy/.x_y/.xye/.dat)")
    parser.add_argument("--cifs", nargs="+", type=Path, required=True, help="One or more candidate CIF files")
    parser.add_argument("--wavelength", default="CuKa1", help="Wavelength in Angstrom or alias (ignored if --instprm supplied)")
    parser.add_argument("--doublet", choices=sorted(DOUBLET_PRESETS), default=None, help="Optional Ka1/Ka2 doublet in generated .instprm")
    parser.add_argument("--instprm", type=Path, default=None, help="Optional calibrated GSAS-II .instprm file")
    parser.add_argument("--mode", choices=["lebail", "rietveld"], default="lebail")
    parser.add_argument("--two-theta-min", type=float, default=None)
    parser.add_argument("--two-theta-max", type=float, default=None)
    parser.add_argument("--refine-cell", action="store_true", help="Allow lattice parameter refinement in staged release")
    parser.add_argument("--refine-zero", action="store_true", help="Allow Zero shift refinement in staged release")
    parser.add_argument("--refine-profile", action="store_true", help="Allow bounded profile width refinement")
    parser.add_argument("--gsas2-python", help="Override GSAS-II python path")
    parser.add_argument("--timeout", type=float, default=180.0)
    parser.add_argument("--keep-dir", type=Path, help="Optional directory to save accepted.gpx, profile.csv, and plot")
    parser.add_argument("--out-json", type=Path, help="Optional output JSON summary")
    parser.add_argument("--out-plot", type=Path, help="Optional output PNG obs/calc/diff plot")
    args = parser.parse_args()

    found = find_gsas2_installation(override_python=args.gsas2_python)
    if not found["python_exe"]:
        err = {"status": "unavailable", "error": "GSAS-II python interpreter not found"}
        print(write_json(err, args.out_json))
        return 2

    for cif in args.cifs:
        if not cif.is_file():
            raise FileNotFoundError(f"CIF not found: {cif}")

    lam_a, lam_label = resolve_wavelength(args.wavelength)

    with tempfile.TemporaryDirectory(prefix="pxrd_gsas2_") as tmp:
        work = Path(tmp)
        xye = work / "scan.xye"
        lo_data, hi_data, _ = write_xye_working_copy(args.pattern, xye)
        lo = args.two_theta_min if args.two_theta_min is not None else lo_data
        hi = args.two_theta_max if args.two_theta_max is not None else hi_data

        instprm = work / "instrument.instprm"
        calibrated_instprm = False
        if args.instprm:
            if not args.instprm.is_file():
                raise FileNotFoundError(f"instprm not found: {args.instprm}")
            shutil.copy2(args.instprm, instprm)
            calibrated_instprm = True
        else:
            write_default_instprm(instprm, wavelength_a=lam_a, doublet=args.doublet)

        staged_cifs = []
        for idx, cif in enumerate(args.cifs):
            dst = work / f"phase_{idx+1}_{cif.name}"
            shutil.copy2(cif, dst)
            staged_cifs.append(str(dst))

        payload = {
            "pkg_dir": found["package_dir"],
            "work_dir": str(work),
            "xye_path": str(xye),
            "instprm_path": str(instprm),
            "cifs": staged_cifs,
            "lo": lo,
            "hi": hi,
            "mode": args.mode,
            "refine_cell": args.refine_cell,
            "refine_zero": args.refine_zero,
            "refine_profile": args.refine_profile,
        }

        try:
            proc = subprocess.run(
                [found["python_exe"], "-B", "-c", GSAS2_WORKER_SCRIPT],
                input=json.dumps(payload),
                env=gsas2_subprocess_env(found["dll_dir"]),
                capture_output=True,
                text=True,
                timeout=args.timeout,
                creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
            )
        except subprocess.TimeoutExpired:
            res = {"status": "timeout", "error": f"GSAS-II refinement timed out after {args.timeout}s"}
            print(write_json(res, args.out_json))
            return 4

        marker = "GSAS2_FIT_JSON:"
        parsed = None
        for line in (proc.stdout or "").splitlines():
            if line.startswith(marker):
                parsed = json.loads(line[len(marker) :])
                break

        if proc.returncode != 0 or parsed is None:
            res = {
                "status": "failed",
                "exit_code": proc.returncode,
                "stderr_tail": (proc.stderr or "").strip().splitlines()[-12:],
            }
            print(write_json(res, args.out_json))
            return 3

        profile_csv = work / "profile.csv"
        if args.out_plot and profile_csv.is_file():
            rwp = parsed.get("final_state", {}).get("rwp_pct")
            title = f"GSAS-II {args.mode.title()} Fit — {args.pattern.name} (Rwp={rwp}%)"
            plot_fit_residual(profile_csv, args.out_plot, title)

        kept_files = []
        if args.keep_dir:
            args.keep_dir.mkdir(parents=True, exist_ok=True)
            for fname in ("accepted.gpx", "profile.csv", "instrument.instprm"):
                src = work / fname
                if src.is_file():
                    shutil.copy2(src, args.keep_dir / fname)
                    kept_files.append(str(args.keep_dir / fname))

        parsed["wavelength_label"] = lam_label if not calibrated_instprm else f"from {args.instprm.name}"
        parsed["calibrated_instprm_supplied"] = calibrated_instprm
        parsed["kept_files"] = kept_files
        parsed["scientific_caution"] = (
            "Le Bail extracts intensities and does not validate atomic positions or yield weight fractions."
            if args.mode == "lebail"
            else "Rietveld parameters require calibrated instrument settings, credible atomic models, and visual residual inspection."
        )
        print(write_json(parsed, args.out_json))
        return 0 if parsed.get("status") == "ok" else 5


if __name__ == "__main__":
    raise SystemExit(main())
