# PXRD execution recipes

Redacted extracts of workflows that actually ran; placeholders and shortened examples below were not replayed. They are not a package, installer, or universal input generator. Use authorized local working copies and trusted inputs. Effectiveness against an unguided agent and cross-version compatibility are deferred to future use.

## 1. GSAS-II native cell indexing

The inspected indexing interface is GSAS-II snapshot `5849-1-g46b3d7b` on Windows (Python 3.13 build). Use the interpreter paired with the installation and make its package and native libraries available to that process. Inputs below: a sorted, reviewed list `picked` of (2θ in degrees, intensity), measured `wavelength_A` in Å, and a fresh peak table for each call. Do not use angle-domain conversion for TOF. For calibrated d data populate d-observed directly according to the installed interface.

~~~python
from math import radians, sin
from GSASII import GSASIIindex as index

# Row: position, intensity, use, indexed, h, k, l, d_obs, d_calc.
peaks = [
    [t, intensity, True, False, 0, 0, 0,
     wavelength_A / (2 * sin(radians(t / 2))), 0.0]
    for t, intensity in picked
]
controls = [0, 0, 4, 25]  # historical run settings, not universal defaults
ok, dmin, cells = index.DoIndexPeaks(
    peaks, controls, [True] * 18, None, timeout=2, return_Nc=True
)
~~~

This build uses `controls[1:3]` for zero and maximum calculated/observed line ratio, and `controls[3]` to start its volume search. The 18 flags are in the installed module's Bravais order; do not reuse the mask blindly across versions. With `return_Nc=True`, a candidate row reads `M20, X20, Bravais index, a, b, c, alpha, beta, gamma, V, two GUI flags, Nc`. A false result or empty list is not a cell; a nonempty list is not confirmation. `timeout` is checked inside the search, not a whole-process deadline. Rank physically plausible cells using observed matches and extra calculated lines, not M20 alone.

## 2. GSAS-II project and Le Bail bootstrap

The archived Windows runs used the matched GSAS-II Python 3.13 / NumPy 2.2 binary family; the archive does not pin a source revision for these runs. The field names below are therefore version-sensitive. The input is trusted Topas-style XYE (2θ, intensity, sigma) with a compatible `.instprm` and one or more trusted CIFs. Provisional sigma or instrument parameters make the fit exploratory. Start from a new file in an isolated work directory.

~~~python
from GSASII import GSASIIscriptable as G2sc

project = G2sc.G2Project(newgpx="working.gpx")
hist = project.add_powder_histogram(
    str(xye), str(instprm), fmthint="Topas xye"
)
phases = []
for cif in cifs:  # one CIF for single phase; multiple for a justified mixture
    phase = project.add_phase(str(cif), histograms=[hist])
    phase.set_refinements({"LeBail": False, "Cell": False})
    phases.append(phase)
project.save()
project.refine()  # fixed-cell initial calculation before enabling Le Bail

# Proceed only after the calculated profile and each phase's RefList are populated.
for phase in phases:
    phase.set_refinements({"LeBail": True})
project.save()
project.refine()  # first Le Bail pass: keep cell and instrument flags fixed

check = G2sc.G2Project(gpxfile="working.gpx")
h = check.histograms()[0]
x, observed, calculated = (h.getdata(k) for k in ("x", "yobs", "ycalc"))
~~~

Inspect the native status and compare against the last accepted state before using this GPX for the next stage. The proven bootstrap populated the reflection lists before enabling intensity extraction. Merely saving and reopening does not prove convergence. GPX is only for trusted local inputs.

## 3. GSAS-II bounded Le Bail stage

Start from an accepted **already initialized Le Bail GPX** with a single linked histogram and the instrument/background keys used below. This is the one-parameter-class width step distilled from runs that copied the accepted file before each stage. Select a suitable parameter for the actual instrument model. Do not transpose these slots to another profile type or enable all phase/cell/profile terms at once.

~~~python
from shutil import copy2

copy2("accepted.gpx", "trial.gpx")
trial = G2sc.G2Project(gpxfile="trial.gpx")
h = trial.histograms()[0]
h.data["Background"][0][1] = False
inst = h.data["Instrument Parameters"][0]
for key in ("Zero", "U", "V", "W", "X", "Y", "Z"):
    inst[key][2] = False
for phase in trial.phases():
    phase.set_refinements({"Cell": False})
inst["W"][2] = True
trial.save()
trial.refine()

checked = G2sc.G2Project(gpxfile="trial.gpx")
rvals = checked.data["Covariance"]["data"]["Rvals"]
native_ok = bool(rvals.get("converged", False)) and not rvals.get("Aborted", False)
rwp = float(rvals["Rwp"])
~~~

An absent covariance block or a false native gate is not acceptance. Keep the prior GPX unless convergence, physical bounds, comparable Rwp, correlations and diagnostic peaks all support the trial. If an additional background, zero or cell stage is justified, copy the last accepted state and freeze the other parameter classes again. The bounded width stage had a successful historical example; unconstrained cell stages did not reliably converge. No Le Bail intensity or scale is a phase fraction.

## 4. FullProf console call and native termination gate

Validated engine: FullProf.2k 8.00 (Jan 2024), Windows April 2024 64-bit suite. `fp2k` below is the resolved local executable; `pcr` and `dat` are a trusted, compatible single-pattern pair with profile output enabled. This two-stem invocation applied to self-contained templates, not multi-pattern PCRs or jobs with unstaged companion files. It is not a sandbox for unknown PCRs or binaries.

~~~python
import re
import shutil
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

with TemporaryDirectory() as scratch:
    d = Path(scratch)
    shutil.copyfile(pcr, d / "job.pcr")
    shutil.copyfile(dat, d / "scan.dat")
    proc = subprocess.run(
        [str(fp2k), "job", "scan"], cwd=d, stdin=subprocess.DEVNULL,
        capture_output=True, timeout=timeout_s,
        creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
    )
    log = proc.stdout.decode("latin1").replace("\r", "")
    stderr = proc.stderr.decode("latin1", errors="replace")
    fatal = re.search(
        r"(?im)^.*\b(?:error opening|fatal error|forrtl:\s*severe|singular matrix)\b",
        log + "\n" + stderr,
    )
    cycles = re.findall(r"CYCLE:\s*(\d+)", log)
    convergence = re.findall(r"Convergence reached.*?CYCLE No\.\s*(\d+)", log)
    native_end = proc.returncode == 0 and "Normal end" in log and not fatal
    final_cycle_converged = bool(native_end and cycles and convergence
                                 and cycles[-1] == convergence[-1])
    final_params = d / ("job.new" if (d / "job.new").is_file() else "job.pcr")
    # Before leaving this scope, inspect current .sum/.out/.prf and final_params;
    # retain only authorized outputs. No convergence marker means unconfirmed.
~~~

On timeout report it separately. A native gate still does not validate the model: verify nonempty current-run files, finite metrics, physical phase parameters and the profile difference curve. A missing data file has returned exit 0 in practice. Native markers/parser are tied to the stated engine; verify them rather than assuming they carry across releases.

## 5. pymatgen: from a trusted CIF to a checked reflection table

**Scope.** The structure-to-stick and HKL workflow has run in local comparisons and simulation checks. The signatures and wavelength aliases below were checked against the installed pymatgen 2026.5.4 source; this edited example was not replayed. See the official [CIF parser](https://pymatgen.org/pymatgen.io.html#pymatgen.io.cif.CifParser) and [XRD calculator](https://pymatgen.org/pymatgen.analysis.diffraction.html#pymatgen.analysis.diffraction.xrd.XRDCalculator) documentation. Use a known local installation (Python 3.10+ syntax) and a bounded, trusted CIF.

~~~python
from math import isclose, isfinite, radians, sin
from pymatgen.io.cif import CifParser
from pymatgen.analysis.diffraction.xrd import XRDCalculator

def reflection_rows(cif_path, wavelength_A, scan_range_deg, index=None):
    """Return ideal (2theta_deg, Irel, d_A, families) rows, not a profile."""
    if not isfinite(wavelength_A) or wavelength_A <= 0:
        raise ValueError("Supply a confirmed or explicitly assumed wavelength in Å")
    lo, hi = scan_range_deg
    if not 0 < lo < hi < 180:
        raise ValueError("Expected an increasing 2theta interval in degrees")
    parser = CifParser(cif_path)
    structures = parser.parse_structures(
        primitive=False, check_occu=True, on_error="raise"
    )
    if parser.warnings:
        raise ValueError(f"Review CIF parser warnings before proceeding: {parser.warnings}")
    if index is None and len(structures) == 1:
        index = 0
    if index is None or not 0 <= index < len(structures):
        raise ValueError("Inspect the CIF blocks and select the intended structure")
    calc = XRDCalculator(wavelength=wavelength_A, symprec=0)
    pattern = calc.get_pattern(structures[index], scaled=True, two_theta_range=(lo, hi))
    rows = list(zip(pattern.x, pattern.y, pattern.d_hkls, pattern.hkls, strict=True))
    if not rows:
        raise ValueError("No retained reflections in the requested range")
    for angle, intensity, d_A, families in rows:
        if not families or not isfinite(intensity) or not isclose(
            2 * d_A * sin(radians(angle / 2)), wavelength_A, rel_tol=1e-5
        ):
            raise ValueError("Check wavelength, angle units and reflection grouping")
    return rows
~~~

**Inspect before standardizing.** Preserve the source CIF and record the selected block, parser messages, composition, occupancies, cell and space-group setting. A readable file can still contain rounded coordinates, suspect occupancies or the wrong polymorph. Do not suppress occupancy checks or silently substitute a prototype to make it parse. Where a conventional setting is needed, use `SpacegroupAnalyzer(structure, symprec=...).get_conventional_standard_structure()` on a copy. Record tolerances and compare composition per formula unit, volume per formula unit, and corresponding d spacings. Conventional and primitive cells have different volumes and index labels. Keep the original as the default when weak distortions matter; if changing tolerance merges a split or changes symmetry, report that sensitivity rather than treating the standardized cell as truth. Each stick can contain several HKL families: keep multiplicities and the whole family list, and retain four-index notation if returned. Do not assign the first family as a unique measured reflection. Bragg consistency checks units and calculation, not sample identity.

**Radiation and scale.** `CuKa` is a *single effective wavelength*, not an explicit Kα doublet. Use the measured radiation (or label an assumption); do not add Kα2 to monochromated or stripped data. For a justified doublet, use measured or documented component wavelengths/weights and render each line on the same grid. If generating separate stick runs, use `scaled=False` for both, weight and sum them before applying a common normalization. This avoids independently setting each component's strongest line to 100; it does not make raw output absolute counts or remove the calculator's weak-stick cutoff. For example, Cu Kα1/α2 are 1.54056/1.54439 Å in the inspected installation, not universal instrument settings. Do not confuse relative peak heights, profile areas, and phase mass fractions.

**Add profile effects separately.** Keep ideal sticks independent of rendering. If stick intensity is used as area, use area-normalized Gaussian, Voigt or pseudo-Voigt kernels; sample sufficiently finely and include off-window tails before cropping. Use a constant FWHM only as a simple display or sensitivity check. An angle-dependent width (e.g. Caglioti), size and strain require a documented convention, consistent degrees/radians and length units, and calibration for quantitative use. Do not add size/strain again on top of a width that already includes them. Model a calibrated zero shift as a shared angular offset; for structural perturbations, preserve intended lattice symmetry and recompute structure factors if claiming a structure change. Moving d spacings while keeping intensities fixed is only a geometric stress test. Texture alters reflection intensities; indiscriminate per-peak jitter is not a texture model. Background and count/readout noise belong to the measurement model, not the stick generator. Record rendering, crop, background and normalization order; a normalized trace has no direct counting-statistics interpretation.

**Compare and qualify.** Use the same radiation, angular support and sampling for alternatives, retain original measured counts and compare diagnostic, unmatched and overlapping lines before optimizing intensity agreement. Compare positions with an explicit tolerance tied to calibration and resolution. A weak line that disappears under convolution is not a verified extinction; a shoulder is not proof of a second phase. Historical controlled comparisons found broader profiles could suppress weak or split features even when strong-line positions stayed matched. Half-prominence width of an unresolved feature describes its envelope, not intrinsic instrumental FWHM. Use same-structure, one-factor changes to understand a mismatch before adding fit parameters.

| Evidence | What to claim |
| --- | --- |
| Demonstrated | Ideal stick/HKL generation and independent Bragg checks for tested references; numerical checks for line-area handling and reflection-aware texture. |
| Limited | Parser/standardization logic is version- and CIF-dependent. Profile, texture, shift, baseline and noise components are useful for controlled sensitivity checks; matching numerical trends is not calibration to an instrument. The doublet recipe is an integration recommendation, not verified instrument parity. |
| Not validated | Default profile parameters that transfer across instruments; inferring unique phases, phase fractions, crystallite size or microstrain from a generic overlay. |
