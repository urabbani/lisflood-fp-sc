# CLAUDE.md - Instructions for AI Assistants

This file provides context and instructions for Claude, Codex, and other AI assistants working on this project.

---

## Project Overview

**Self-Calibrating LISFLOOD-FP** is a model-agnostic flood simulation calibration system that automatically optimizes hydraulic model parameters using:

1. **Gauge data** - Temporal discharge observations (NSE, KGE metrics)
2. **Satellite data** - Spatial inundation extents (IoU metric)
3. **AutoResearch-style loop** - Iterative parameter search (100+ iterations)
4. **Pareto front analysis** - Multi-objective trade-offs
5. **Lessons learned system** - Records parameter correlations for future runs

---

## Quick Context

- **Main model:** LISFLOOD-FP 8.2 (GPU-accelerated)
- **Integrated source:** src/lisflood-fp/ (LISFLOOD-FP 8.2 fork — does NOT currently compile; upstream defects. See "Model binary status" below)
- **Reference model:** scripts/reference_model.py implements the same file contract (.par in; .max/.wd/.discharge out) and drives the demo + E2E tests
- **Inspiration:** AutoResearch (karpathy) + AutoResearchClaw (aiming-lab)
- **Calibration metrics:** NSE, KGE (temporal) + IoU (spatial)
- **Calibratable parameters:** 10 (names match the parser keywords in pars.cpp)

### Model binary status (important)

The integrated fork fails to compile (vector/pointer storage mismatch in the
solver files; undeclared variables in the non-CUDA branch of main()). The
framework validates end-to-end against scripts/reference_model.py
(config/project_demo.yaml). For real basins, set model.executable to any
working LISFLOOD-FP binary — only the file contract matters.

---

## Project Structure

```
flood-autocalib/
├── src/                       # Integrated LISFLOOD-FP 8.2 source
│   └── lisflood-fp/
├── config/                    # Configuration files
│   ├── project_demo.yaml     # Working end-to-end demo (reference model)
│   └── project_lisflood82.yaml.example  # LISFLOOD-FP 8.2 specific
├── models/                    # Model adapters
│   ├── adapter.py            # Base interface
│   └── lisflood82/adapter.py # LISFLOOD-FP 8.2 (with GPU)
├── calibration/               # Calibration logic
│   ├── metrics.py            # NSE, KGE, IoU calculations
│   └── loop.py               # Auto-calibration loop (alignment, Pareto, lessons)
├── data/                      # Data processing + demo dataset
│   ├── preprocessing.py     # Loading, validation, temporal/spatial alignment
│   ├── terrain/dem.asc      # Synthetic demo DEM
│   ├── boundary/upstream.bci
│   └── lisflood/            # template.par, gauges.txt
├── satellite/                 # Satellite data handling
│   └── preprocessor.py     # Mask extraction & grid alignment
├── scripts/                   # Build + demo + reference model
│   ├── build_lisflood.py    # Attempt compile of integrated source
│   ├── make_demo_data.py    # Generate synthetic demo dataset
│   └── reference_model.py   # File-contract model for demo/tests
├── tests/                     # Unit + integration tests (pytest, 88 tests)
│   ├── test_metrics.py       # Metric calculations
│   ├── test_loop.py          # Loop, alignment, lessons, failure handling
│   ├── test_adapter.py       # Base adapter validation
│   ├── test_adapter82.py     # .par generation & output parsing
│   ├── test_satellite.py     # Satellite preprocessing
│   └── test_e2e_reference.py # Full loop via reference model
├── visualization/             # Plotting
│   └── plots.py             # Calibration visualizations
├── main.py                    # Entry point
└── requirements.txt           # Python dependencies
```

---

## Key Components to Understand

### 1. Model Adapter Pattern

**Base class:** `ModelAdapter` in `models/adapter.py`

All model adapters must implement:
- `get_parameters()` - Return parameters with ranges
- `set_parameters(params)` - Update model parameters
- `run_simulation(storm_event)` - Run and return outputs
- `get_outputs()` - Extract discharge + inundation data

**Implemented adapters:**
- `LISFLOOD82Adapter` - LISFLOOD-FP 8.2 (and any model honoring its file contract; a `.py` executable is run with the current interpreter — see scripts/reference_model.py)

### 2. Calibration Loop

**File:** `calibration/loop.py`

**Core algorithm:**
```
For each iteration:
1. Propose new parameters (exploration → refinement → exploitation)
2. Run LISFLOOD-FP simulation
3. Compute metrics: NSE, KGE, IoU
4. Update Pareto front (non-dominated solutions)
5. Record lessons (parameter correlations, trade-offs)
6. Check convergence (tolerance + target metrics)
```

**Strategies:**
- Iterations 0-9: Latin Hypercube Sampling (exploration)
- Iterations 10-29: Gaussian Perturbation (refinement)
- Iterations 30+: Fine-tuning (exploitation)

### 3. Multi-Objective Metrics

**File:** `calibration/metrics.py`

**Temporal (hydrograph):**
- **NSE** (Nash-Sutcliffe Efficiency): 0-1, higher is better
- **KGE** (Kling-Gupta Efficiency): -∞ to 1, higher is better

**Spatial (inundation):**
- **IoU** (Intersection over Union): 0-1, higher is better
- **F1 Score**: 0-1, higher is better

**Composite score:** 0.4×NSE + 0.3×KGE + 0.3×IoU (configurable)

### 4. LISFLOOD-FP 8.2 Adapter

**File:** `models/lisflood82/adapter.py`

**Key features:**
- Supports 5 solvers: ACC, FV1, FV2, DG2, ACC_NUGRID
- GPU acceleration via CUDA (adapter manages the bare `cuda` line in the .par from `use_cuda`)
- 10 calibratable parameters (names match the parser keywords in pars.cpp)
- Automatic output extraction (.max, .wd, .discharge files)

**Calibratable parameters:**
| Parameter | Description | Range |
|-----------|-------------|--------|
| fpfric | Floodplain Manning's n | 0.01-0.1 |
| SGCn | Sub-grid channel Manning's n | 0.02-0.06 |
| infiltration | Infiltration rate (m/s) | 0.0-0.001 |
| cfl | CFL number | 0.3-0.9 |
| theta | Time-stepping parameter | 0.5-1.0 |
| depththresh | Minimum depth threshold (m) | 0.0005-0.01 |
| gravity | Gravitational acceleration (m/s²) | 9.7-9.9 |
| max_Froude | Maximum Froude number | 1.0-10000.0 |
| SGCr | Sub-grid channel multiplier | 0.1-0.2 |
| SGCp | Sub-grid channel exponent | 0.7-0.85 |

---

## Usage for AI Assistants

### When Adding New Model Adapters

1. Create new directory under `models/` (e.g., `models/hechms/`)
2. Implement `ModelAdapter` base class
3. Define parameter ranges in `__init__`
4. Implement `run_simulation()` to return `SimulationResult`
5. Add model type to `main.py` initialization logic
6. Create config example in `config/`

### When Modifying Calibration Loop

- Keep lessons learned system intact (`_record_lessons()`)
- Maintain Pareto front logic (`update_pareto_front()`)
- Preserve convergence detection (`check_convergence()`)
- Document new strategies in comments

### When Adding New Metrics

1. Add metric function to `calibration/metrics.py`
2. Add to `composite_score()` normalization
3. Update config validation in `validate_metrics()`
4. Document in `CalibrationMetrics` docstring

### When Fixing Bugs

- Check logs: `logs/calibration.log`
- Verify LISFLOOD-FP executable path
- Validate input data paths in config
- Test LISFLOOD-FP manually with verbose mode: `./lisflood -v simulation.par`

---

## Common Tasks

### Task: Run Calibration

```bash
# End-to-end demo (generates synthetic data on first use)
python scripts/make_demo_data.py
python main.py --config config/project_demo.yaml --save-plots

# Real basin / own config
python main.py --config config/project.yaml

# Override iterations
python main.py --config config/project.yaml --max-iterations 200 --save-plots
```

### Task: Add New Model Adapter

1. Create `models/newmodel/adapter.py`
2. Implement `ModelAdapter` interface
3. Update `main.py` to recognize model type
4. Add config example: `config/project_newmodel.yaml.example`
5. Update documentation

### Task: Debug Calibration Issues

1. Check config paths: all files exist?
2. Run LISFLOOD-FP manually: `/path/to/lisflood -v simulation.par`
3. Review logs: `logs/calibration.log`
4. Check gauge data format (CSV with timestamp, discharge)
5. Verify satellite mask (GeoTIFF with CRS)

---

## Dependencies

**Core:**
- numpy, scipy - Numerical computations
- pandas - Data handling
- yaml - Configuration

**Geospatial:**
- rasterio - Raster I/O
- geopandas - Vector data
- shapely - Geometry operations

**Visualization:**
- matplotlib, seaborn - Plotting

**Machine Learning (future):**
- scikit-learn, scikit-optimize - Surrogate modeling

---

## Configuration System

**Primary file:** `config/project.yaml`

**Key sections:**
- `model`: LISFLOOD-FP executable, solver options
- `input_data`: DEM, rainfall, boundary paths
- `observations`: Gauge + satellite data paths
- `calibration`: Iterations, targets, weights
- `lisflood82`: Solver settings, output control
- `visualization`: Plotting options
- `surrogate`: Surrogate model settings (optional)
- `metaclaw`: Cross-run learning (optional)

---

## Documentation Files

- **README.md** - Full framework documentation
- **SUMMARY.md** - Quick overview and features
- **QUICKSTART.md** - Quick start guide
- **SETUP_LISFLOOD82.md** - Setup guide for LISFLOOD-FP 8.2
- **CLAUDE.md** - This file (AI assistant instructions)

---

## Inspiration and Design Philosophy

### AutoResearch (karpathy/autoresearch)
- Simple loop: modify → run → evaluate → keep/discard
- Fixed time budget (5 minutes)
- Single-file scope for reviewability
- ~100 experiments overnight

### AutoResearchClaw (aiming-lab/AutoResearchClaw)
- 23-stage research pipeline
- PROCEED/REFINE/PIVOT decisions
- MetaClaw integration (lessons → skills)
- Multi-agent debate
- Anti-fabrication system

### This Framework
- AutoResearch-style loop for calibration (simpler than 23 stages)
- Multi-objective optimization (NSE, KGE, IoU)
- Pareto front analysis
- Lessons learned (ready for MetaClaw integration)
- Model-agnostic (plug-and-play adapters)

---

## Testing

### Automated Tests

```bash
# Run all tests
python -m pytest tests/ -v

# Run specific test modules
python -m pytest tests/test_metrics.py -v
python -m pytest tests/test_loop.py -v
```

Test coverage includes (88 tests total):
- **test_metrics.py**: NSE, KGE, IoU, F1, timing_error, composite_score, validate_metrics
- **test_loop.py**: LHS sampling, local search, Pareto front, convergence, parameter application, discharge/mask alignment, lesson recording, all-failures handling
- **test_adapter.py**: SimulationResult defaults, parameter validation, parameter bounds
- **test_adapter82.py**: `.par` keyword editing (replace/uncomment/append), resroot/solver/cuda handling, path resolution, headerless grid + nodata parsing, discharge header skipping
- **test_satellite.py**: MNDWI (including div-by-zero), SAR, depth thresholding, mask smoothing, validation
- **test_e2e_reference.py**: full calibration loop through scripts/reference_model.py (skipped if demo data absent)

CI: `.github/workflows/tests.yml` runs the suite on Python 3.10–3.12 (ubuntu).

### Manual Test with Sample Data

1. Generate demo data: `python scripts/make_demo_data.py`
2. Run: `python main.py --config config/project_demo.yaml --save-plots`
3. Check outputs in `data/outputs/lisflood82/`
4. Review plots in `visualization/`

### Expected Output

- `calibrated.par` - Best parameter set
- `calibration_results.json` - Full history
- `simulation.max`, `.wd`, `.discharge` - Model outputs
- Plots: progress, pareto, hydrograph, inundation

---

## Contributing Guidelines

- Follow PEP 8 for Python code
- Add docstrings to all functions
- Update this file when adding new features
- Test with example data before committing
- Update documentation (README, guides)
- Use descriptive commit messages

---

## Version History

**0.2.0** (2026-12-03)
- Fix: Adapter writes real parser keywords (`infiltration`/`cfl`/`depththresh`; unknown keywords are silently ignored by pars.cpp)
- Fix: `.par` path lines resolved relative to the template directory; EOL preserved
- Fix: Model invoked with `cwd = output_dir`; relative executables and par paths absolutized
- Fix: Temporal alignment of discharge (datetime ↔ seconds) and spatial alignment of inundation grids (affine remap / reproject / crop fallback)
- Fix: Gauge loading with tz-aware timestamps (pandas 2.x `KeyError: -1`)
- Fix: `_record_lessons()` KeyError on parameter diff; loop handles all-failure runs gracefully
- Fix: Hydrograph plot mixed time bases; satellite grid origin off-by-column
- Fix: Build script config paths, netcdf-less cmake config fallback, nvcc host-compiler auto-downgrade
- Change: Removed generic `LISFLOODAdapter` (superseded) and stale `project.yaml.example`
- Add: Synthetic demo dataset + `config/project_demo.yaml` (end-to-end demo without a compiled model)
- Add: `scripts/reference_model.py` honoring the LISFLOOD file contract for demo/tests
- Add: Tests to 88 across 6 files, incl. adapter I/O and E2E integration; CI workflow (py 3.10–3.12)
- Docs: Honest status — integrated fork does not compile upstream; pipeline validated via reference model

**0.1.1** (2026-03-30)
- Fix: Calibration loop now correctly applies proposed parameters to model before simulation
- Fix: Convergence detection requires targets met or extended score plateau (was premature)
- Fix: Pareto front update no longer mutates list during iteration
- Fix: Proper Latin Hypercube Sampling with stratified permutations
- Fix: Local RNG via `np.random.default_rng()` (no global seed pollution)
- Fix: `timing_error()` uses consistent NaN-filtered indexing
- Fix: MNDWI division-by-zero guard for zero denominator
- Fix: Bare `except` replaced with `except Exception`
- Fix: Safe `config.get("metaclaw", {})` access prevents KeyError
- Fix: ASCII raster header parsing is case-insensitive
- Fix: `re.escape()` on parameter names in regex
- Fix: Unknown parameters now correctly rejected by `validate_parameters()`
- Fix: Cross-package relative imports converted to absolute imports
- Fix: `validate_mask()` edge pixel calculation shape mismatch
- Add: Python logging module with config-based setup
- Add: 63 unit tests across 4 test files
- Add: `LISFLOOD82Adapter` to package exports
- Remove: Unused `scipy.stats` import, duplicate `numpy` import
- Move: `shutil` imports to module level in adapter files

**0.1.0** (2026-03-30)
- Initial release
- LISFLOOD-FP 8.2 adapter with GPU support
- Multi-objective calibration (NSE, KGE, IoU)
- AutoResearch-style loop
- Pareto front analysis
- Visualization system
- Complete documentation

---

## Contact and Support

- **Main repository:** https://github.com/urabbani/self-calibrating-lisflood-fp
- **LISFLOOD-FP 8.2:** https://github.com/urabbani/lisflood-fp_8.2_update
- **Issues:** Open issue on GitHub repository

---

**Note:** This project is actively developed. Feel free to experiment, improve, and extend!

