# Self-Calibrating LISFLOOD-FP 🌊

**Inspired by Andrej Karpathy's AutoResearch self-improving loops**

A model-agnostic flood-simulation calibration system that automatically optimizes hydraulic model parameters against gauge data (NSE/KGE) and satellite-derived inundation extents (IoU).

**Version:** 0.2.0
**Status:** Research preview — calibration pipeline is tested end-to-end; LISFLOOD-FP binary support depends on the integrated fork (see [Building LISFLOOD-FP](#building-lisflood-fp))
**Inspiration:** [karpathy/autoresearch](https://github.com/karpathy/autoresearch) + [aiming-lab/AutoResearchClaw](https://github.com/aiming-lab/AutoResearchClaw)

## Overview

```
User Input                     System                       Auto-Calibration
┌───────────────┐            ┌──────────────┐              ┌──────────────┐
│ Rainfall      │──────┐     │ LISFLOOD-FP  │───┬──┐       │ Multi-       │
│ (Temporal)    │      │     │ (Physics     │   │  │──────│ Objective    │
│               │      │     │  Engine)     │   │  │       │ Optimizer    │
│ Terrain (DEM) │───┐  │     └──────────────┘   │  │       │ (NSE/KGE/IoU)│
│ (Spatial)     │   │  │                        │  │       └──────────────┘
│               │   │  │     ┌──────────────┐   │  │
│ Boundary      │   │  └────│ Observation  │───┘  │
│ Discharge     │   │       │ Comparator    │      │
│ (Input)       │   │       └──────────────┘      │
└───────────────┘   │                              │
                    │    ┌──────────────┐         │
                    └───│ Calibration  │◀────────┘
                         │ Loop         │
                         └──────────────┘
```

## Features

- **Automatic Calibration**: no manual parameter tuning — Latin-Hypercube exploration → local refinement → exploitation
- **Multi-Objective**: optimize NSE, KGE (temporal) and IoU (spatial) with a Pareto front
- **Temporal & Spatial Alignment**: discharge series interpolated onto a common clock; inundation grids reprojected onto the model grid
- **Satellite Tooling**: MNDWI, SAR backscatter thresholding, mask smoothing/validation
- **Model-Agnostic Architecture**: any model following the adapter contract can be plugged in
- **Lessons Learned**: performance-drop and metric-tradeoff lessons recorded per run
- **Contract-Compatible Reference Model**: full pipeline testable (and demo-able) without a compiled hydraulic model

## Quick Start

```bash
# 1. Install dependencies
pip install -r requirements.txt

# 2. Generate the synthetic demo dataset (valley DEM, gauge CSV, flood mask)
python scripts/make_demo_data.py

# 3. Run the end-to-end demo calibration (uses scripts/reference_model.py)
python main.py --config config/project_demo.yaml --save-plots

# 4. View results
# - data/outputs/lisflood82/calibration_results.json  (best parameters + history)
# - data/outputs/lisflood82/calibrated.par            (calibrated parameter file)
# - visualization/*.png                               (progress, Pareto, hydrograph, inundation)
```

To calibrate against a real LISFLOOD-FP binary, copy `config/project_lisflood82.yaml.example`,
set `model.executable` to your binary, and point the data paths at your basin.

## Input Data Requirements

### Required
- **Terrain (DEM)**: ESRI ASCII grid (LISFLOOD convention) referenced from the `.par` template
- **Boundary Discharge**: BCI time-series (TIME FLOW rows) for upstream forcing

### Optional
- **Rainfall**: NetCDF/ASCII rainfall (dates still required in config for time anchoring)

### Validation Data
- **Discharge Observations**: gauge CSV (timestamp, discharge m³/s)
- **Inundation Extent**: satellite-derived flood mask (GeoTIFF, binary or depth)

## Output

- **Calibrated parameters** (.par file) and `calibration_results.json`
- **Calibration metrics** (NSE, KGE, IoU) per iteration
- **Pareto front** of non-dominated parameter sets
- **Comparison plots** (hydrograph, inundation, parameter evolution)
- **Lessons learned** (recorded; MetaClaw export planned)

## Architecture

```
flood-autocalib/
├── src/
│   └── lisflood-fp/        # LISFLOOD-FP 8.2 fork source (see build note)
├── scripts/
│   ├── build_lisflood.py   # Attempt compilation of the integrated source
│   ├── make_demo_data.py   # Generate the synthetic demo dataset
│   └── reference_model.py  # LISFLOOD-file-contract model for tests/demo
├── config/
│   ├── project_demo.yaml            # Working end-to-end demo config
│   └── project_lisflood82.yaml.example
├── models/
│   ├── adapter.py          # Base adapter interface (model-agnostic)
│   └── lisflood82/
│       └── adapter.py      # LISFLOOD-FP 8.2 adapter (GPU, solvers, .par I/O)
├── calibration/
│   ├── metrics.py          # NSE, KGE, IoU, F1, timing, composite score
│   └── loop.py             # Auto-calibration loop + Pareto + lessons
├── data/
│   ├── preprocessing.py    # Data loading, validation, temporal/spatial alignment
│   ├── terrain/dem.asc     # Demo DEM (synthetic)
│   ├── boundary/           # Demo BCI boundary
│   └── lisflood/           # template.par, gauges.txt
├── satellite/
│   └── preprocessor.py     # Satellite mask extraction & grid alignment
├── tests/                  # 88 unit + integration tests
├── visualization/
│   └── plots.py            # Calibration visualizations
├── main.py                 # Entry point
└── requirements.txt
```

## Building LISFLOOD-FP

⚠️ **The integrated LISFLOOD-FP 8.2 fork in `src/lisflood-fp/` does not currently
compile.** The upstream repository (urabbani/lisflood-fp_8.2_update) contains a
half-completed storage migration: `src/lisflood.h` uses `std::vector` arrays while
the solver `.cpp` files still use pointer arithmetic, and the non-CUDA branch of
`main()` references undeclared variables. These are upstream defects, not framework
bugs.

Options:

1. **Use a prebuilt LISFLOOD-FP binary** — set `model.executable` in your config to
   any working LISFLOOD-FP build (the adapter only needs the `.par` in / `.max`,
   `.wd`, `.discharge` out contract).
2. **Fix the fork** and build with:
   ```bash
   python scripts/build_lisflood.py --cuda   # CUDA toolkit required; see hints
   ```
   The build script auto-downgrades the nvcc host compiler (g++-12) when needed.
3. **Run the pipeline without the model** using `scripts/reference_model.py`
   (the demo config) — this exercises the full calibration stack.

The framework's calibration logic, alignment, metrics, and outputs are fully
functional and covered by CI (`.github/workflows/tests.yml`).

## Configuration Example

```yaml
model:
  type: "lisflood82"
  executable: "auto"          # or "/path/to/lisflood", or a .py model script
  param_template: "data/lisflood/template.par"
  output_dir: "data/outputs/lisflood82/"
  use_cuda: false
  solver: "ACC"               # ACC | FV1 | FV2 | DG2 | ACC_NUGRID

calibration:
  max_iterations: 100
  target_metrics: {nse: 0.85, kge: 0.80, iou: 0.70}
  objective_weights: {nse: 0.40, kge: 0.30, iou: 0.30}

observations:
  gauges:
    - path: "data/observations/gauges/gauge_001.csv"
  satellite:
    - path: "data/observations/satellite/flood_mask.tif"

logging: {level: "INFO", file: "logs/calibration.log", console: true}
```

Planned integrations (not yet implemented; keep `enabled: false` in config):
surrogate-accelerated search (Gaussian process) and MetaClaw cross-run learning.

## How It Works

1. **Validation**: input files checked before any simulation runs
2. **Parameter search**: Latin Hypercube sampling (iters 0–9) → Gaussian local search around the best (10–29) → fine perturbation (30+)
3. **Simulation**: parameters written to a valid `.par` (real parser keywords), model invoked with `cwd = output_dir`
4. **Evaluation**: discharge aligned on a common time axis (datetime ↔ seconds), inundation grids aligned/reprojected; NSE/KGE/IoU computed and validated
5. **Selection**: Pareto front maintained; composite score drives best-parameter tracking
6. **Learning**: performance drops and metric trade-offs recorded as lessons
7. **Output**: `calibrated.par`, full JSON history, plots

## Calibratable Parameters

Parameter names match the keywords accepted by the model's input parser (`pars.cpp`):

| Parameter | Description | Range |
|-----------|-------------|-------|
| `fpfric` | Floodplain Manning's n | 0.01–0.1 |
| `SGCn` | Sub-grid channel Manning's n | 0.02–0.06 |
| `infiltration` | Infiltration rate (m/s) | 0.0–0.001 |
| `cfl` | CFL number | 0.3–0.9 |
| `theta` | Time-stepping parameter | 0.5–1.0 |
| `depththresh` | Minimum depth threshold (m) | 0.0005–0.01 |
| `gravity` | Gravitational acceleration (m/s²) | 9.7–9.9 |
| `max_Froude` | Maximum Froude number | 1.0–10000.0 |
| `SGCr` | Sub-grid channel multiplier | 0.1–0.2 |
| `SGCp` | Sub-grid channel exponent | 0.7–0.85 |

## Metrics

- **NSE** — Nash-Sutcliffe Efficiency (-∞ to 1)
- **KGE** — Kling-Gupta Efficiency (-∞ to 1)
- **IoU** — Intersection over Union (0–1)
- **F1 / timing error / peak-flow error** — diagnostics
- **Composite score** — `0.4·NSE + 0.3·KGE + 0.3·IoU` (tunable weights)

## Pareto Front

When objectives conflict (e.g., NSE improves but IoU drops), the system maintains
a Pareto front of non-dominated solutions: overall-best, peak-flow-focused,
spatially-accurate, or balanced.

## Testing

```bash
python -m pytest tests/ -v
```

88 tests: metrics math, loop strategies, Pareto/convergence/lessons, alignment,
adapter `.par` generation and output parsing, plus an end-to-end integration suite
driving the real calibration loop through the contract-compatible reference model.
CI runs on every push/PR (Python 3.10–3.12).

## Future Extensions

- [ ] HEC-HMS adapter
- [ ] SWAT adapter
- [ ] Surrogate (GP) accelerated search
- [ ] MetaClaw lesson export
- [ ] Google Earth Engine automatic mask extraction
- [ ] Ensemble Kalman Filter (sequential calibration)
- [ ] Real-time calibration during flood events

## License

MIT License

## Citation

```bibtex
@software{flood_autocalib,
  title = {Self-Calibrating LISFLOOD-FP},
  author = {Umair Rabbani},
  year = {2026},
  url = {https://github.com/urabbani/self-calibrating-lisflood-fp}
}
```
