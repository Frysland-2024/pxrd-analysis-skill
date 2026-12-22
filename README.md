# PXRD Analysis Skill

An executable [Agent Skill](https://agentskills.io/specification) for powder X-ray diffraction (PXRD) analysis. It equips an AI agent with deterministic Python scripts, isolated wrappers for installed crystallographic software, public synthetic examples, and scientific guardrails so it can inspect CIFs, simulate Bragg patterns, extract experimental peaks, blindly index unknown unit cells, screen single- and multi-phase candidates, and run staged Le Bail or Rietveld fits without inventing ad-hoc diffraction code or overclaiming phase identity.

## What It Can Do

- **Environment & interface check (`scripts/check_environment.py`)**: Detects Python libraries (`numpy`, `scipy`, `matplotlib`, `pymatgen`), verifies real imports for **GSAS-II** (`GSASIIindex`, `GSASIIscriptable`), checks **FullProf** (`fp2k`), **TREOR90**, optional Windows GUIs (**Chekcell**, **PowderCell**), and desktop availability.
- **CIF inspection & forward calculation (`scripts/simulate_pattern.py`)**: Parses CIFs with occupancy and warning checks, computes ideal Bragg reflection tables (`hkl`, `d`, `2θ`, `I_rel`) with independent Bragg's law verification, renders clearly labeled **exploratory uncalibrated** profiles (optional Kα₁/Kα₂ doublet, pseudo-Voigt/Caglioti broadening, Scherrer size, microstrain, reflection-aware March–Dollase texture, zero shift, background, noise), and plots experimental overlays.
- **Experimental pattern reading & peak analysis (`scripts/analyze_peaks.py`)**: Reads common two- and three-column text formats (`.xy`, `.x_y`, `.xye`, `.dat`, `.csv`, `.prn`) read-only, supports `2theta`, `d`, and `Q` units, extracts peaks with parabolic sub-step refinement (preserving raw counts), flags weak lines, shoulders, broad envelopes, and potential Kα₂ duplicates, and exports JSON, CSV, Chekcell `.prn`, and annotated plots.
- **Blind unit-cell indexing (`scripts/index_cell.py`)**: Calls installed **GSAS-II** (`DoIndexPeaks`) and/or **TREOR90** in isolated working directories strictly before any reference comparison, flags unphysical or over-dense cells, and optionally compares found cells against a reference CIF post-indexing.
- **Phase & mixture screening (`scripts/screen_phases.py`)**: Compares observed peaks against multiple candidate CIFs under matched wavelength, range, and tolerance; tracks unique diagnostic peaks, unmatched observed lines, expected-but-missing strong lines, and two-phase mixture gains while reporting ambiguity explicitly.
- **Staged Le Bail & Rietveld fitting (`scripts/run_gsas2_fit.py`, `scripts/run_fullprof.py`)**: Runs GSAS-II (`G2Project`) with staged parameter release, physical bounds, and automatic rollback to the last accepted `.gpx`, or runs FullProf (`fp2k`) on compatible `.pcr`/`.dat` pairs with native convergence and dual R-factor cross-checks.

## Install and Use

### Agent Skills clients (Claude Code, Cursor, Codex, Gemini CLI, GitHub Copilot, VS Code)

Clone or copy this repository into a folder named `pxrd-analysis-skill` inside your client's skills directory (for example, `~/.claude/skills/pxrd-analysis-skill`, `~/.gemini/skills/pxrd-analysis-skill`, `~/.codex/skills/pxrd-analysis-skill`, or `.agents/skills/pxrd-analysis-skill` in a project):

```bash
git clone https://github.com/Frysland-2024/pxrd-analysis-skill.git
```

The agent reads `SKILL.md` on activation and loads `references/execution.md`, `references/gui_workflows.md`, or `scripts/*.py` on demand.

### Direct CLI usage

```bash
python scripts/check_environment.py
python scripts/simulate_pattern.py examples/structures/si_diamond.cif --wavelength CuKa1 --mode ideal
python scripts/analyze_peaks.py examples/data/synthetic_tio2_rutile_cuka1.xy --wavelength CuKa1 --out-json peaks.json
python scripts/screen_phases.py examples/data/synthetic_tio2_mixture_rutile_anatase.xy \
  --candidates examples/structures/tio2_rutile.cif examples/structures/tio2_anatase.cif examples/structures/si_diamond.cif \
  --wavelength CuKa1
```

## Software Dependencies

Install third-party tools from their own distributions; none are bundled:

- **Core Python (required for scripts)**: Python 3.10+, `numpy`, `scipy`, `matplotlib`, `pymatgen`.
- **Optional external crystallographic software**:
  - **GSAS-II** (paired Python environment; override via `PXRD_GSAS2_PYTHON`)
  - **FullProf Suite** (`fp2k` and `treor90`; override via `PXRD_FULLPROF_EXE`, `PXRD_TREOR90_EXE`)
  - **Chekcell** and **PowderCell** (optional interactive Windows GUIs; override via `PXRD_CHEKCELL_EXE`, `PXRD_POWDERCELL_EXE`)

## Verified Capabilities

- **Automated CI (Ubuntu Linux, Python 3.11)**: `SKILL.md` frontmatter and link validation, deterministic regeneration of synthetic examples (`examples/generate_examples.py`), unit tests (`tests/test_unit.py`), and `pymatgen` integration tests (`tests/test_pymatgen_integration.py`).
- **Live external software tests (Windows 10/11, `pytest -v`)**:
  - `pymatgen 2026.5.4`: CIF inspection, Bragg consistency, March–Dollase texture, Kα₁/Kα₂ doublet simulation, two-phase TiO₂ mixture screening, and wrong-wavelength rejection.
  - **GSAS-II** (Python 3.13): blind cell indexing (`DoIndexPeaks`) recovering synthetic TiO₂ rutile, and staged Le Bail fitting (`G2Project`) on synthetic Si with profile export and residual plotting.
  - **TREOR90**: blind cell indexing recovering synthetic TiO₂ rutile.
  - **FullProf.2k 8.00**: console Le Bail execution on local `PbSO4` example with native convergence gate, dual R-factor cross-checking, and corrupted-input rejection.

## Known Limitations

- **Not a calibrated universal simulator**: Exploratory profiles use user-supplied or illustrative broadening/texture parameters; quantitative microstructure or phase-fraction analysis requires calibrated instrument standards and full structural refinement.
- **No automatic `.pcr` generation**: `scripts/run_fullprof.py` executes reviewed, compatible single-pattern `.pcr`/`.dat` pairs and does not synthesize arbitrary `.pcr` files from CIFs.
- **External software tested on Windows**: GSAS-II, FullProf, and TREOR90 execution has been live-verified on Windows; Linux/macOS support for those external binaries is not yet live-verified.
- **Legacy GUIs**: Chekcell and PowderCell workflows in `references/gui_workflows.md` require an authorized interactive Windows desktop and are not driven headlessly.
- **Comparative agent evaluation**: A controlled Baseline vs. Skill-assisted agent benchmark has not yet been published.

## License

[MIT](LICENSE) applies to the original scripts, documentation, and synthetic example generators in this repository. Third-party crystallographic programs retain their own licenses.
