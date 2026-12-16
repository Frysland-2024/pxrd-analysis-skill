---
name: pxrd-analysis-skill
description: Analyze powder X-ray diffraction spectra and reference structures when asked to simulate Bragg peaks, index an unknown cell, screen phases, verify structure hypotheses, or perform profile fitting or structural refinement. Use installed PXRD tools and explicit evidence rather than inferring a phase from a fit alone.
license: MIT
metadata:
  status: "experimental"
---

# PXRD analysis

Instructions only. Each execution route requires the corresponding local program and validated input; legacy GUI routes require an authorized interactive Windows session.

Use the shortest workflow that can answer the question. Preserve source data, run external programs on working copies, and keep private data and artifacts on the authorized machine. Do not treat an available executable, a generated command, or an exit status as proof that an analysis ran correctly.

**Preflight only the chosen route.** Resolve executables through the environment or user-configured locations and check their release. For Python, verify the selected interpreter can import the required module; for legacy GUIs, check that an authorized interactive desktop is available. Confirm input formats and calibration before fitting. Do not install, download, transmit data, or change system settings by default. If no indexer is available, return the checked peak list (and d where available), not a reference comparison labeled as indexing. If only the GUI is absent, use a supported CLI or Python route, or mark the step unperformed. If instrument calibration or a credible model is missing, stop the affected quantitative refinement, identify the missing input and continue with defensible comparisons.

When implementing GSAS-II indexing, GPX/Le Bail, or the FullProf console gate, use [the minimal execution recipes](references/execution.md). The original call patterns were exercised in the stated local environments; these redacted snippets were not replayed. Cross-version and comparative skill evaluation remain future work.

## 1. Route the task and establish inputs

- **Known structure or predicted pattern:** Verify the reference and compute a reflection table; overlay if an experimental trace is available. Do not call agreement with a supplied cell independent indexing.
- **Unknown cell:** Pick reliable peak positions and index before opening reference cell parameters if the claim is independence. Use the resulting cells to screen reflection conditions, not to assert a unique space group. With 2θ only, obtain the measured wavelength before reporting an absolute cell scale. Calibrated d already provides a scale; for Q, confirm units and convention (d = 2π/Q for scattering-vector magnitude in reciprocal-length units). TOF requires the appropriate instrument calibration.
- **Phase identification or mixture:** Compare credible references on shared experimental settings; track which reflections distinguish them and which cannot be resolved.
- **Fit or refine:** Use Le Bail for cell/profile fitting with extracted intensities. Use Rietveld only with a credible atomic model, instrument settings, and a question requiring structural refinement or quantitative phase analysis. Skip both if peak matching answers the question.

Record provenance, raw format, x-axis units (2θ, d, Q or time of flight), measured range and step, wavelength or TOF calibration, doublet handling, and conversion. Do not apply the angle-domain Bragg formula directly to TOF or Q. Inspect the original trace after importing; retain original counts. Select peaks by prominence, width and local baseline, not intensity alone. Inspect low-angle lines, shoulders, split peaks and possible Kα₂ duplicates. Apply smoothing only as a peak-finding aid.

## 2. Verify or build a reference; calculate forward

Use a trusted CIF when available. Otherwise transcribe the published conventional cell, setting/origin, space group, asymmetric coordinates, site occupancies and units. Record source citation, table/page, and whether each input is reported, transformed, inferred, or an analogy. A prototype substitution is a hypothesis; cell and space group alone do not define a structure or its intensities. Check formula after symmetry expansion, site multiplicity and occupancy, volume, setting equivalence, and sensitivity of symmetry checks to tolerance. Compare with an independent structure when available; a match verifies the reconstruction, not the identity of the measured sample.

Use a local pymatgen `Structure`/CIF parser and `XRDCalculator(wavelength=...)`, then `get_pattern(structure, two_theta_range=...)`, for ideal angle-domain reflections. The resulting x, y, hkls and d_hkls fields provide the reflection table. Keep a common grid, angular range and instrument assumptions across candidates. Report hkl, d, 2θ and relative calculated intensity. Check peak positions with Bragg's law, d = λ/(2 sin θ), where θ is half the reported 2θ; for overlap, document ambiguous hkl. Compare positions and diagnostic reflections before intensity ranks. Account for texture, doublets, zero shift, background and line broadening. An ideal stick pattern is not a refined profile. For CIF warnings and settings, a minimal HKL recipe, radiation and doublet handling, and profile validation limits, see [the pymatgen execution notes](references/execution.md#5-pymatgen-from-a-trusted-cif-to-a-checked-reflection-table).

## 3. Index and screen

- Use an installed GSAS-II native indexer or TREOR90, not a new indexing algorithm. In GSAS-II, load the measured peak list, set the instrument model, enable plausible Bravais lattices and use the installed release's `GSASIIindex.DoIndexPeaks` interface or the Index Cell GUI. Native call signatures and data structures vary; inspect the installed module or its docs. In TREOR90 d-spacing mode, prepare a short ASCII title, fixed-width d values (Å), a blank line and the search-control line for that release; use the documented prompts and read the condensed output. An output 2θ reconstructed at a default wavelength is not the original observation.
- Freeze the peak list, tolerances, wavelength, search bounds, ranked candidates and match counts before reference comparison. Compare figures of merit such as M20 within the same input and implementation, together with missed observed peaks, predicted line density, residuals, and plausible cell size/centering. Prefer stable, interpretable cells over dense pseudo-solutions with higher scores. A small peak-selection sensitivity check can distinguish fragile solutions when it matters.
- In Chekcell, load the measured peak list (e.g., headerless two-column angle/intensity PRN) and an external candidate cell (e.g., CELREF CRY); manually verify wavelength and tolerance. Inspect reflection matches and use Cell parameters → Best Group for extinction screening where present; report ties and the number of predicted lines. Chekcell checking a candidate is not blind cell indexing.
- In PowderCell, load a supported CEL with cell, space-group setting and asymmetric sites; legacy input may require ASCII and CRLF. Check wavelength and range (Diffraction → Experiment in the tested layout), then use Load powder pattern with a two-column angle/intensity file and capture the overlay and HKL list. If no peaks are visible, first check the display range and wavelength, not the space group. Distinguish experimental and ideal calculated values; an overlay is not a refinement.

## 4. Screen mixtures before adding refinement parameters

Compare single-phase and justified alternatives under matched range, radiation, calibration, resolution and background. Track observed-but-unexplained lines, expected-but-unobserved lines, and reflections exclusive to a candidate at the measured resolution. Use chemistry/process bounds where available; peak-position coincidences and a good fit are not independent compositional evidence. Test competing explanations such as another setting, doublets, texture or simple peak overlap. Extra components usually lower in-sample residuals; check diagnostic windows or held-out peaks when the conclusion changes. Do not convert strongest-peak height ratios, Le Bail intensities or fitted arbitrary scales into mass fractions. Report unresolved components and non-unique models rather than force an assignment.

## 5. Fit with explicit stop conditions

**GSAS-II.** Use the matched interpreter and dependencies for the installed release. On Windows, if a known-good installation has native import/DLL errors under launch automation, put its own native-library directories ahead of conflicting runtimes in the child process's PATH, and verify interpreter, package path and binary ABI. Do not change system PATH or mix DLLs from different installations. This is a local remedy, not an installation guarantee.

For trusted inputs, create a working project with `G2Project(newgpx=...)`, load measured data and matching instrument parameters with `add_powder_histogram`, then add candidate phases with `add_phase` and link them to the histogram explicitly. Save staged GPX files with `save`; reopen trusted ones with `G2Project(gpxfile=...)` to verify states and results. GPX is not a safe interchange format for untrusted input. Read documented getters for cells, residuals and observed, calculated and background arrays; confirm units in the installed release.

For Le Bail, initialize the calculated pattern and confirm populated phase reflection lists before enabling Le Bail per phase/histogram. Start with a fixed cell, then release only the parameters needed to answer the question. If cells, zero shift, overlapping phases or profile terms trade off, constrain or fix one set and compare staged results. Preserve the last accepted state; roll back a worse or nonphysical stage. Verify native convergence/abort information, the physical bounds and available uncertainties or correlations, and the difference curve. An outer success flag or a readable GPX is not acceptance.

**FullProf.** Reuse a compatible, reviewed PCR/DAT pair or an existing local adapter. For a new case, confirm the radiation, data format, phase model, fit ranges and parameters enabled. Run in an isolated working directory, read native completion and convergence, and verify current-run .out/.sum/.prf and the final parameters. Check a newly generated .new when present; the input PCR may not have been updated. Report Rp/Rwp/Rexp/χ² with definitions or engine conventions, and show observed/calculated/difference curves. Do not claim generic automatic PCR generation from a CIF. With either engine, Le Bail extracts reflection intensities: it does not validate atomic positions or determine weight fractions. Rietveld results still require identifiable parameters and physically plausible fits.

## 6. Deliver and label evidence

The demonstrations below describe specific local setups, not independent reproduction on a new machine. This skill provides no case data, adapter, template or executable. If a prerequisite is missing, report the affected step as unperformed rather than promising reproduction.

Deliver the required subset: sources and measurement settings; observed peaks/d and matched hkl; candidate cells and extinction ties; overlay or residual plot; fit metrics and physical checks if actually fitted; remaining ambiguity and the strongest next discriminating evidence. Keep original input separate from generated data. State what actually ran, which software version, and enough command/settings to reproduce it. For GUI work, use one authorized interactive Windows session at a time, operate on working copies, and verify the intended application's own window or scientific output. Do not imply headless parity or launch success when unavailable.

| Evidence grade for choosing a route | Scope |
| --- | --- |
| Demonstrated in specific local setups | Structure-to-stick calculations and Bragg checks; GSAS-II cell indexing on a reference control, GPX creation/save/reopen; Chekcell candidate screening; PowderCell overlay/HKL; FullProf Le Bail and Rietveld with compatible templates. |
| Ran with limitations | TREOR90 yielded candidates in a case without independently confirmed identity. GSAS-II single- and multiphase Le Bail ran; convergence depended on staged constraints. Reference reconstruction and multiphase screening can reject candidates but may not uniquely identify a specimen. Windows GUI and DLL remedies depend on the local setup. |
| Proposed, not a validated capability | Unattended instrument-agnostic workflow, universal PCR generation, and cross-platform operation of legacy Windows GUIs. |
| Failed or rejected in tested conditions | An unconstrained fit may abort after a wrapper reports success; reject such states. An indexing tool that fails to read its input is unavailable for that route, not proof that a specimen cannot be indexed. |

This skill ships instructions only. Use already installed software and lawfully available reference data. For public contributions, do not include private raw or processed data, project-derived numbers, sample names, absolute machine paths, logs, screenshots, teaching materials, proprietary binaries, or vendor examples without explicit authorization. Named programs and APIs remain subject to their own terms; this document does not grant rights in them. Before publication, select a license for the original instruction text and review any later-added examples for redistribution rights separately.
