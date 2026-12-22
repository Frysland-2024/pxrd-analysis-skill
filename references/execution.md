# PXRD Execution Reference

Load this reference when invoking the bundled CLI scripts or integrating directly with local GSAS-II, FullProf, TREOR90, or pymatgen installations. For legacy Windows GUI procedures (Chekcell, PowderCell), see [GUI workflows](gui_workflows.md).

## 1. Environment Check

```bash
python scripts/check_environment.py
```

Environment variable overrides (take precedence over `PATH` and common install locations):
- `PXRD_GSAS2_PYTHON` — path to GSAS-II's paired Python executable (e.g., `E:\GSASII\python.exe`).
- `PXRD_FULLPROF_EXE` — path to `fp2k` / `fp2k.exe`.
- `PXRD_TREOR90_EXE` — path to `treor90` / `treor90.exe`.
- `PXRD_CHEKCELL_EXE` — path to `chekcell.exe`.
- `PXRD_POWDERCELL_EXE` — path to `PCW.EXE`.

On Windows, `scripts/pxrd_common.py` automatically prepends GSAS-II's `Library\bin` directory to the **child process** `PATH` so GSAS-II's native binaries load cleanly without modifying the system `PATH`.

## 2. CIF Inspection and Forward Simulation (`scripts/simulate_pattern.py`)

Ideal Bragg reflection table with independent Bragg's law verification (`2 d sin(theta) = lambda`):

```bash
python scripts/simulate_pattern.py examples/structures/si_diamond.cif \
  --wavelength CuKa1 --two-theta-min 20 --two-theta-max 90 \
  --mode ideal --out-table si_reflections.csv --out-json si_ideal.json
```

Exploratory uncalibrated profile (explicit Kα₁/Kα₂ doublet via `scaled=False` weighting, pseudo-Voigt broadening, optional Caglioti `--caglioti U V W`, Scherrer `--crystallite-size-nm`, microstrain `--microstrain`, reflection-aware March-Dollase `--preferred-hkl H K L --march-r R`, zero shift, background, noise, and overlay plot):

```bash
python scripts/simulate_pattern.py examples/structures/si_diamond.cif \
  --wavelength CuKa1 --mode exploratory --doublet cu \
  --fwhm 0.14 --eta 0.35 --zero-shift 0.03 \
  --experimental examples/data/synthetic_si_cuka1.xy \
  --out-xy si_exploratory.xy --out-plot si_overlay.png
```

Key guardrails:
- `CifParser.parse_structures(primitive=False, check_occu=True, on_error="raise")` is used by default; any parser warning halts execution unless explicitly reviewed and passed `--allow-cif-warnings`.
- Keep overlapping HKL families together (`overlapping_families: true`); do not assign only the first HKL to a merged reflection.

## 3. Experimental Pattern Reading and Peak Analysis (`scripts/analyze_peaks.py`)

```bash
python scripts/analyze_peaks.py examples/data/synthetic_tio2_rutile_cuka1.xy \
  --x-unit 2theta --wavelength CuKa1 \
  --min-distance-deg 0.20 --min-prominence-rel 0.01 \
  --ka-doublet-check cu \
  --out-json peaks.json --out-csv peaks.csv --out-prn peaks.prn --out-plot peaks.png
```

- Supports `.xy`, `.x_y`, `.xye`, `.dat`, `.csv`, `.txt`, `.prn` (read-only; source files are never modified).
- Supports `--x-unit` in `2theta`, `d`, `q_inv_a`, `q_inv_nm` (converting `d` or `Q` requires `--wavelength`).
- Optional `--smooth-window` applies Savitzky-Golay smoothing **only** as a peak-finding aid; parabolic sub-step positions and reported peak heights always reference raw counts.
- Outputs explicit flags: `weak_peak`, `broad_or_overlapping_envelope`, `close_neighbor_or_shoulder`, and `possible_ka2_duplicate`.

## 4. Blind Unit-Cell Indexing (`scripts/index_cell.py`)

```bash
python scripts/index_cell.py peaks.json \
  --wavelength CuKa1 --engine both \
  --out-json indexing_blind.json
```

Optional post-indexing check against a known reference (executed strictly **after** blind search finishes):

```bash
python scripts/index_cell.py peaks.json \
  --wavelength CuKa1 --engine gsas2 \
  --post-compare-cif examples/structures/tio2_rutile.cif
```

Engine notes:
- **GSAS-II (`GSASIIindex.DoIndexPeaks`)**: Searches all 18 Bravais lattices (`cF, cI, cP, hR, hP, tI, tP, oF, oI, oA, oB, oC, oP, mI, mA, mC, mP, aP`) with `return_Nc=True`. Candidates are ranked by plausibility flags, unindexed count (`X20`), predicted line count (`Nc`), and `M20`—never `M20` alone.
- **TREOR90 (`treor90.exe`)**: Runs in d-spacing mode (`CHOICE=4,VOL=-<max_volume>,IQ=<min_merit>,END*`) inside a temporary working directory. Remember that TREOR90's `.cnd` 2θ column uses its internal default wavelength; always compare angles using the confirmed experimental wavelength.
- Indexing requires enough distinct peaks (typically >= 10–15 reflections for reliable discrimination; very high-symmetry cells with only 6–7 reflections in the measured window are easily overfit by spurious subcells).

## 5. Single-Phase and Mixture Screening (`scripts/screen_phases.py`)

```bash
python scripts/screen_phases.py examples/data/synthetic_tio2_mixture_rutile_anatase.xy \
  --candidates examples/structures/tio2_rutile.cif examples/structures/tio2_anatase.cif examples/structures/si_diamond.cif \
  --wavelength CuKa1 --two-theta-min 20 --two-theta-max 80 --tolerance-deg 0.12 \
  --out-json screening.json
```

Reports for each single-phase candidate: matched peak count, coverage %, mean `|Δ2θ|`, diagnostic peaks unique to that candidate, unmatched observed peaks, and expected strong reflections (`>= 10%` relative intensity) missing from the pattern. Evaluates pairwise two-phase combinations when `>= 2` candidates are supplied and emits explicit ambiguity cautions when coverage is poor or candidates tie.

## 6. Staged Le Bail and Rietveld Fitting

### GSAS-II (`scripts/run_gsas2_fit.py`)

```bash
python scripts/run_gsas2_fit.py examples/data/synthetic_si_cuka1.xy \
  --cifs examples/structures/si_diamond.cif \
  --wavelength CuKa1 --mode lebail \
  --refine-cell --refine-zero --refine-profile \
  --keep-dir work_si_lebail --out-json si_lebail.json --out-plot si_lebail.png
```

Staged protocol enforced by the script:
1. Copies inputs into an isolated temp directory; converts 2-column `.xy` to Topas-style `.xye` (`sigma = sqrt(max(y, 1))` when absent).
2. Stage 0 initializes the project and runs 1 background cycle to verify each phase's `RefList` is populated.
3. Subsequent stages copy `accepted.gpx` to `trial.gpx` and release one parameter group at a time (Le Bail fixed-cell -> cell/zero -> bounded profile `W, X, Y`, keeping `U, V` fixed by default to avoid U–V correlation).
4. Each stage checks `Rvals.Aborted`, physical bounds (lattice axes `> 1 A`, volume `> 5 A^3`, `|Zero| < 2 deg`), and residual degradation; failed stages are rolled back automatically.
5. Supply a calibrated `--instprm` for quantitative Rietveld work.

### FullProf (`scripts/run_fullprof.py`)

```bash
python scripts/run_fullprof.py path/to/model.pcr path/to/scan.dat \
  --out-json fp_result.json --out-plot fp_fit.png --keep-dir work_fp
```

- Runs `fp2k` in an isolated temporary directory on working copies (`job.pcr`, `scan.dat`); rejects multi-pattern PCRs and external OS paths.
- Enforces the native termination gate: exit code `0`, `Normal end` in stdout, no fatal/singular-matrix errors, final cycle convergence (`Convergence reached ... CYCLE No. N`), cross-checked dual R-factor scopes (`whole_pattern` and `bragg_points_only`, conventional and uncorrected) across `.sum`, stdout, and `.out`, consistent cell parameters between `.sum` and `.new`/`.pcr`, and a nonempty `.prf` profile file.
- Does **not** auto-generate `.pcr` files from arbitrary CIFs; reuse a reviewed, compatible `.pcr`/`.dat` pair.
