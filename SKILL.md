---
name: pxrd-analysis-skill
description: Analyze powder X-ray diffraction (PXRD) patterns and crystal structures using executable Python scripts and installed crystallographic software (pymatgen, GSAS-II, FullProf, TREOR90, and optional Windows GUIs Chekcell/PowderCell). Use when asked to check PXRD tools, simulate Bragg peaks or exploratory profiles from CIFs, extract experimental peaks, blindly index an unknown unit cell, screen single- or multi-phase candidates, or run staged Le Bail or Rietveld fitting.
license: MIT
compatibility: Python 3.10+ (numpy, scipy, matplotlib, pymatgen). Optional local installations of GSAS-II, FullProf Suite (fp2k, treor90), and Windows GUIs (Chekcell, PowderCell) for indexing, fitting, and visual checks.
metadata:
  version: "0.2.0"
  primary_verified_os: windows
---

# PXRD Analysis Skill

Use the shortest defensible workflow that answers the scientific question. Preserve original measurement files (operate only on working copies), verify tool availability before running a route, and never treat a zero exit code or a lower residual as proof of phase identity or structural correctness.

## Division of Responsibility

1. **Deterministic computation (`scripts/`)**: Unit conversions, Bragg's law checks, CIF parsing, ideal stick calculation, exploratory profile rendering, peak extraction, and isolated software execution. Run these scripts instead of rewriting crystallographic math from scratch.
2. **External crystallographic software**: Use installed **GSAS-II** (`DoIndexPeaks`, `G2Project`), **TREOR90**, and **FullProf** (`fp2k`) for blind indexing, Le Bail fitting, and Rietveld refinement. Use **Chekcell** and **PowderCell** only in an authorized interactive Windows desktop session.
3. **Agent scientific judgment**: Route the task, verify radiation/unit consistency, evaluate peak-picking artifacts (shoulders, weak lines, Kα₂ doublets), rank indexing cells by coverage and predicted line density rather than M20 alone, distinguish single-phase from mixture hypotheses, and enforce refinement stop/rollback conditions.
4. **Human confirmation required**: Confirm missing experimental wavelength, x-axis units/calibration (2θ, d, Q, TOF), sample provenance, chemical composition constraints, or instrument calibration files (`.instprm`) before making quantitative claims.

## 1. Preflight Environment Check

Run `scripts/check_environment.py` before choosing an execution route:

```bash
python scripts/check_environment.py
```

- It verifies Python dependencies (`numpy`, `scipy`, `matplotlib`, `pymatgen` with an XRD smoke check), real GSAS-II imports (`GSASIIindex.DoIndexPeaks`, `GSASIIscriptable.G2Project`), FullProf `fp2k`, `treor90`, optional Windows GUI binaries, and Windows desktop presence.
- Override tool locations with CLI flags or environment variables (`PXRD_GSAS2_PYTHON`, `PXRD_FULLPROF_EXE`, `PXRD_TREOR90_EXE`, `PXRD_CHEKCELL_EXE`, `PXRD_POWDERCELL_EXE`).
- Do **not** install large Python/Conda/CUDA environments, modify system `PATH`, or fabricate results when a tool is missing. If a tool is unavailable, report it and use an available fallback route (or mark the step unperformed).

## 2. Route the Task

| Task | Primary Script | Key Scientific Constraints |
| --- | --- | --- |
| Known structure / forward check | `scripts/simulate_pattern.py` | Inspect CIF warnings, space group, occupancies, and Bragg consistency. Distinguish `ideal` sticks from `exploratory` uncalibrated profiles. |
| Experimental peak extraction | `scripts/analyze_peaks.py` | Confirm x-axis units (`2theta`, `d`, `q_inv_a`, `q_inv_nm`) and wavelength. Never overwrite raw counts; review shoulders, weak lines, and Kα₂ flags. |
| Unknown unit-cell indexing | `scripts/index_cell.py` | Run blind search (`gsas2` or `treor90`) **before** any reference comparison. Never select a unique cell from highest M20 alone; inspect missed peaks and predicted line count (`Nc`). |
| Phase / mixture screening | `scripts/screen_phases.py` | Compare candidates on identical wavelength, range, and tolerance. Track diagnostic unique lines, unmatched observed peaks, and missing strong peaks; retain ambiguity when evidence is insufficient. |
| Le Bail or Rietveld fitting | `scripts/run_gsas2_fit.py` or `scripts/run_fullprof.py` | Run in isolated working directories. Verify native convergence, physical bounds, and difference curves—never exit code alone. Roll back diverged stages. |
| Legacy Windows GUI checks | [GUI workflows](references/gui_workflows.md) | Only when an authorized interactive Windows desktop is available and GUI verification (Chekcell extinctions, PowderCell overlay) is needed. |

For detailed CLI flags, GSAS-II/FullProf/TREOR90 conventions, and native convergence criteria, load [the execution reference](references/execution.md).

## 3. Non-Negotiable Scientific Rules

- **Wavelength and units**: Never apply angle-domain Bragg conversion to TOF or Q without explicit unit conversion (`d = 2π/Q`). Never silently assume Cu Kα when the measurement wavelength is unknown; label any assumption explicitly.
- **Simulation grades**: Always label output as (a) **ideal Bragg sticks**, (b) **exploratory uncalibrated profile**, or (c) **instrument-calibrated quantitative model** (which requires a measured standard/instrument file). Never present default broadening/texture parameters as a universal instrument model.
- **Doublet handling**: `CuKa` is a single weighted wavelength, not an explicit doublet. When modeling a Kα₁/Kα₂ doublet (`--doublet cu`), compute unscaled stick patterns (`scaled=False`) and weight before normalizing. Never add Kα₂ to monochromated or Kα₂-stripped data.
- **Blind indexing integrity**: Freeze the peak list, wavelength, and search bounds before running `scripts/index_cell.py`. Only compare against a reference CIF (`--post-compare-cif`) *after* blind indexing completes. Never present a candidate-cell match (e.g., Chekcell) as blind indexing.
- **Phase identification restraint**: Peak-position coincidence is not compositional proof. Do not force a single unique phase or space group when extinctions tie or lines overlap. Never convert raw peak heights, Le Bail extracted intensities, or arbitrary profile scales into phase weight fractions.
- **Le Bail vs. Rietveld**:
  - **Le Bail** extracts reflection intensities to refine cell and profile parameters; it does **not** validate atomic positions or yield phase mass fractions.
  - **Rietveld** requires a credible atomic structure model, verified radiation/instrument parameters, and identifiable refinement variables. Reject and roll back any stage that aborts, produces nonphysical lattice/zero-shift values, or degrades residuals.

## 4. Reporting Standard

Report only what actually ran and what the evidence supports:
1. Input provenance, x-axis units, wavelength (confirmed vs. assumed), and software versions used.
2. Observed vs. calculated peak tables (`2theta`, `d`, `hkl`) or candidate cells (with M20, missed peaks, `Nc`, and plausibility flags).
3. Overlay or obs/calc/difference plots when generated, plus fit metrics (`Rp`, `Rwp`, `Rexp`, `chi2`/`GOF`) with engine scope definitions if fitting ran.
4. Remaining ambiguities, unperformed steps, and the strongest discriminating measurement or constraint needed next.
