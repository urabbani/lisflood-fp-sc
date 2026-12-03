---
layout: default
title: Self-Calibrating LISFLOOD-FP
description: Automatic, multi-objective calibration of flood inundation models against gauge data (NSE, KGE) and satellite-derived flood extents (IoU).
image: /assets/img/og-image.png
---

<div class="stats-row">
  <div class="stat"><span class="stat-value">10</span><span class="stat-label">calibratable parameters</span></div>
  <div class="stat"><span class="stat-label-top">NSE · KGE · IoU · F1</span><span class="stat-label">multi-objective scoring</span></div>
  <div class="stat"><span class="stat-value">3</span><span class="stat-label">phase search (explore → exploit)</span></div>
  <div class="stat"><span class="stat-value">5</span><span class="stat-label">LISFLOOD-FP solvers</span></div>
  <div class="stat"><span class="stat-value">88</span><span class="stat-label">tests in CI (py 3.10–3.12)</span></div>
  <div class="stat"><span class="stat-value">MIT</span><span class="stat-label">open source license</span></div>
</div>

<div class="toc">
  <strong>Contents</strong>
  <ul class="toc-list">
    <li><a href="#the-problem-with-manual-calibration">The Problem with Manual Calibration</a></li>
    <li><a href="#key-features">Key Features</a></li>
    <li><a href="#architecture">Architecture</a></li>
    <li><a href="#how-it-works">How It Works</a></li>
    <li><a href="#quick-start">Quick Start</a></li>
    <li><a href="#calibration-metrics">Calibration Metrics</a></li>
    <li><a href="#calibratable-parameters">Calibratable Parameters</a></li>
    <li><a href="#configuration">Configuration</a></li>
    <li><a href="#inputs-and-outputs">Inputs and Outputs</a></li>
    <li><a href="#testing-and-ci">Testing and CI</a></li>
    <li><a href="#frequently-asked-questions">FAQ</a></li>
    <li><a href="#roadmap">Roadmap</a></li>
    <li><a href="#contributing">Contributing</a></li>
    <li><a href="#related-projects">Related Projects</a></li>
    <li><a href="#citation">Citation</a></li>
    <li><a href="#resources">Resources</a></li>
  </ul>
</div>

## The Problem with Manual Calibration

Flood model calibration is traditionally **manual, time-consuming, and subjective**. Hydrologists spend days to weeks tuning Manning's roughness coefficients, infiltration rates, and other parameters by trial and error — usually against a single hydrograph, rarely against spatial observations, and almost never with a reproducible record of what was tried.

Self-Calibrating LISFLOOD-FP eliminates this bottleneck by automating the entire process: propose parameters, simulate, score against observations, keep what works, and repeat — 100+ times overnight if you want.

| Aspect | Manual calibration | Self-Calibrating LISFLOOD-FP |
|--------|--------------------|------------------------------|
| Time per event | Days to weeks of trial and error | 100+ simulations unattended |
| Objectivity | Analyst judgement | Metric-driven (NSE, KGE, IoU) |
| Parameter interactions | One-at-a-time adjustments | Sampled and refined simultaneously |
| Validation data | Hydrograph only | Hydrograph **+ satellite flood extent** |
| Trade-off visibility | Implicit and hidden | Explicit Pareto front |
| Reproducibility | Notebook and memory | Versioned YAML config + JSON run history |

**What the system does for you:**

- Automatically searches optimal Manning's roughness, infiltration, CFL, and 6 other hydraulic parameters within ranges you define
- Simultaneously calibrates against **discharge gauges** (temporal) and **satellite flood extents** (spatial)
- Maintains a **Pareto front** so you can choose between peak-flow accuracy, spatial accuracy, or balanced solutions
- Records **lessons learned** — parameter correlations and metric trade-offs — for future runs

<div class="callout">
  <p><strong>Built for LISFLOOD-FP 8.2</strong> — supports all solvers (ACC, FV1, FV2, DG2, ACC_NUGRID), GPU acceleration via CUDA, and 10 calibratable hydraulic parameters. Any model honoring the LISFLOOD file contract can be plugged in, and a contract-compatible reference model makes the whole pipeline demo-able without a compiled solver.</p>
</div>

## Key Features

<div class="feature-grid">
  <div class="feature-card">
    <div class="feature-icon">🎯</div>
    <h4>Multi-Objective Optimization</h4>
    <p>Simultaneously optimizes NSE, KGE (temporal/hydrograph) and IoU (spatial/inundation) with configurable weights feeding a composite score.</p>
  </div>
  <div class="feature-card">
    <div class="feature-icon">🛰️</div>
    <h4>Satellite Integration</h4>
    <p>Compare against Sentinel-1 SAR, Landsat, and custom flood masks via MNDWI and backscatter thresholding, with built-in smoothing and validation.</p>
  </div>
  <div class="feature-card">
    <div class="feature-icon">⚡</div>
    <h4>GPU Acceleration</h4>
    <p>LISFLOOD-FP 8.2 with CUDA runs simulations orders of magnitude faster, enabling 100+ calibration iterations overnight. CPU works fine too.</p>
  </div>
  <div class="feature-card">
    <div class="feature-icon">⚖️</div>
    <h4>Pareto Front Analysis</h4>
    <p>Maintains non-dominated parameter sets when objectives conflict. Choose peak-flow focused, spatially accurate, or balanced solutions.</p>
  </div>
  <div class="feature-card">
    <div class="feature-icon">🔄</div>
    <h4>Temporal &amp; Spatial Alignment</h4>
    <p>Discharge series are interpolated onto a common clock (datetime ↔ seconds); inundation grids are reprojected or remapped onto the model grid before scoring.</p>
  </div>
  <div class="feature-card">
    <div class="feature-icon">🧩</div>
    <h4>Model-Agnostic Adapters</h4>
    <p>A small base interface (get/set parameters, run, collect outputs) means any hydraulic model can replace LISFLOOD-FP — or any executable honoring its file contract.</p>
  </div>
  <div class="feature-card">
    <div class="feature-icon">🧠</div>
    <h4>Lessons Learned</h4>
    <p>Records parameter correlations and metric trade-offs from each run, ready for cross-run learning integrations.</p>
  </div>
  <div class="feature-card">
    <div class="feature-icon">🧪</div>
    <h4>Reference Model &amp; Demo</h4>
    <p>A synthetic dataset and contract-compatible reference model exercise the full calibration loop end-to-end — no compiled solver needed (also drives CI).</p>
  </div>
</div>

## Architecture

The calibration loop closes around the model: the optimizer proposes parameters, the adapter runs the solver, and the comparator scores the simulation against both observation types.

<div class="arch-wrap">
<svg viewBox="0 0 880 410" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="Architecture diagram: inputs feed a model adapter running LISFLOOD-FP; simulated hydrograph and inundation are compared against gauge and satellite observations; scores feed back to the auto-calibration loop, which outputs calibrated parameters.">
  <defs>
    <marker id="arr" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">
      <path d="M0 0 L10 5 L0 10 z" fill="#546e7a"/>
    </marker>
  </defs>
  <g font-family="Segoe UI, Helvetica, Arial, sans-serif">
    <!-- inputs -->
    <g font-size="13" font-weight="600">
      <rect x="20" y="118" width="180" height="46" rx="8" fill="#eef4fb" stroke="#90a4ae"/>
      <text x="110" y="146" text-anchor="middle" fill="#0d47a1">DEM terrain (.asc)</text>
      <rect x="20" y="182" width="180" height="46" rx="8" fill="#eef4fb" stroke="#90a4ae"/>
      <text x="110" y="210" text-anchor="middle" fill="#0d47a1">Boundary discharge (.bci)</text>
      <rect x="20" y="246" width="180" height="46" rx="8" fill="#eef4fb" stroke="#90a4ae"/>
      <text x="110" y="274" text-anchor="middle" fill="#0d47a1">Rainfall (optional)</text>
    </g>
    <g stroke="#546e7a" stroke-width="1.6" fill="none">
      <path d="M200 141 C 250 141, 255 190, 296 193" marker-end="url(#arr)"/>
      <path d="M200 205 L 296 205" marker-end="url(#arr)"/>
      <path d="M200 269 C 250 269, 255 220, 296 217" marker-end="url(#arr)"/>
    </g>
    <!-- search box -->
    <rect x="300" y="16" width="284" height="78" rx="10" fill="#0d47a1"/>
    <text x="442" y="44" text-anchor="middle" font-size="15" font-weight="700" fill="#ffffff">Auto-calibration loop</text>
    <text x="442" y="64" text-anchor="middle" font-size="12" fill="#cfe3ff">explore (LHS) → refine → exploit</text>
    <text x="442" y="81" text-anchor="middle" font-size="12" fill="#cfe3ff">Pareto front · lessons learned</text>
    <!-- adapter -->
    <rect x="300" y="158" width="284" height="92" rx="10" fill="#00897b"/>
    <text x="442" y="188" text-anchor="middle" font-size="15" font-weight="700" fill="#ffffff">Model adapter + solver</text>
    <text x="442" y="210" text-anchor="middle" font-size="12" fill="#d7f2ef">LISFLOOD-FP 8.2 · ACC / FV1 / FV2 / DG2</text>
    <text x="442" y="230" text-anchor="middle" font-size="12" fill="#d7f2ef">.par in · .max / .wd / .discharge out</text>
    <!-- comparator -->
    <rect x="640" y="158" width="220" height="92" rx="10" fill="#1a73e8"/>
    <text x="750" y="188" text-anchor="middle" font-size="15" font-weight="700" fill="#ffffff">Observation comparator</text>
    <text x="750" y="210" text-anchor="middle" font-size="12" fill="#dbe9ff">align on grid &amp; clock</text>
    <text x="750" y="230" text-anchor="middle" font-size="12" fill="#dbe9ff">score: NSE · KGE · IoU</text>
    <!-- observations -->
    <rect x="640" y="40" width="220" height="76" rx="8" fill="#eef4fb" stroke="#90a4ae"/>
    <g font-size="13" font-weight="600">
      <text x="750" y="61" text-anchor="middle" fill="#0d47a1">Observations</text>
      <text x="750" y="81" text-anchor="middle" font-size="11.5" font-weight="400" fill="#546e7a">gauge CSV — discharge (m³/s)</text>
      <text x="750" y="101" text-anchor="middle" font-size="11.5" font-weight="400" fill="#546e7a">satellite mask — extent (GeoTIFF)</text>
    </g>
    <!-- outputs -->
    <rect x="300" y="332" width="284" height="66" rx="10" fill="#eef4fb" stroke="#90a4ae"/>
    <text x="442" y="358" text-anchor="middle" font-size="14" font-weight="700" fill="#0d47a1">Calibrated outputs</text>
    <text x="442" y="380" text-anchor="middle" font-size="12" fill="#546e7a">calibrated.par · results.json · plots · lessons</text>
    <!-- loop arrows -->
    <g stroke="#546e7a" stroke-width="1.6" fill="none">
      <path d="M442 94 L 442 154" marker-end="url(#arr)"/>
      <path d="M584 204 L 636 204" marker-end="url(#arr)"/>
      <path d="M750 116 L 750 152" marker-end="url(#arr)"/>
      <path d="M860 190 L 872 190 L 872 55 L 590 55" marker-end="url(#arr)"/>
      <path d="M300 55 L 252 55 L 252 365 L 296 365" marker-end="url(#arr)"/>
    </g>
    <g font-size="11.5" fill="#37474f">
      <text x="452" y="128">10 parameters</text>
      <text x="592" y="196" font-size="11">sim outputs</text>
      <text x="600" y="47" font-size="11.5">NSE · KGE · IoU → keep / discard</text>
      <text x="258" y="352" font-size="11">after convergence</text>
    </g>
  </g>
</svg>
</div>

The framework follows a modular adapter pattern:

| Module | Role |
|--------|------|
| `models/adapter.py` | Base adapter interface — plug in any hydraulic model |
| `models/lisflood82/adapter.py` | LISFLOOD-FP 8.2 adapter: `.par` generation, solvers, GPU toggle, output parsing |
| `calibration/loop.py` | AutoResearch-style engine: search phases, Pareto front, lessons, convergence |
| `calibration/metrics.py` | NSE, KGE, IoU, F1, timing error, composite scoring, metric validation |
| `data/preprocessing.py` | Input validation, temporal alignment of discharge, spatial alignment of grids |
| `satellite/preprocessor.py` | MNDWI / SAR mask extraction, smoothing, mask validation |
| `scripts/reference_model.py` | Contract-compatible model for the demo and E2E tests |
| `visualization/plots.py` | Progress, Pareto, hydrograph, and inundation plots |

## How It Works

<div class="workflow-steps">
  <div class="step">
    <div class="step-content">
      <h4>Prepare Input Data</h4>
      <p>Provide DEM terrain, upstream boundary discharge, and validation data (gauge observations + satellite flood masks). All files are validated before the first simulation runs.</p>
    </div>
  </div>
  <div class="step">
    <div class="step-content">
      <h4>Configure Parameters</h4>
      <p>Define search ranges for the 10 calibratable variables (Manning's n, infiltration, CFL, sub-grid channel parameters, etc.) in a single YAML config file.</p>
    </div>
  </div>
  <div class="step">
    <div class="step-content">
      <h4>Run Auto-Calibration Loop</h4>
      <p>The system iterates through exploration, refinement, and exploitation phases, writing parameters to a valid <code>.par</code> and running the model at each step.</p>
    </div>
  </div>
  <div class="step">
    <div class="step-content">
      <h4>Evaluate Against Observations</h4>
      <p>Each simulation is scored against gauge data (NSE, KGE) and satellite flood extents (IoU, F1) after aligning both on a common clock and grid. The Pareto front is updated with non-dominated solutions.</p>
    </div>
  </div>
  <div class="step">
    <div class="step-content">
      <h4>Extract Calibrated Parameters</h4>
      <p>Select from the Pareto front: overall best, peak-flow focused, spatially accurate, or balanced. Output includes the calibrated <code>.par</code> file, metrics history, and visualization plots.</p>
    </div>
  </div>
</div>

The search progresses through three phases:

1. **Exploration** (iterations 0–9): Latin Hypercube Sampling across the full parameter space to build an initial understanding of the response surface.
2. **Refinement** (iterations 10–29): Gaussian perturbation around the best-known solutions, narrowing the search to promising regions.
3. **Exploitation** (iterations 30+): Fine-tuning within the best region, making small adjustments to converge on optimal parameters.

Convergence is detected when target metrics are met or the composite score plateaus for a configurable number of iterations. Failed simulations are logged and skipped — the loop keeps history of every attempt, success or not.

## Quick Start

```bash
# Clone the repository
git clone https://github.com/urabbani/self-calibrating-lisflood-fp.git
cd self-calibrating-lisflood-fp

# Install dependencies
pip install -r requirements.txt

# Try the demo — full calibration loop, no compiled solver needed
python scripts/make_demo_data.py
python main.py --config config/project_demo.yaml --save-plots

# For your own basin: configure and run
cp config/project_lisflood82.yaml.example config/project.yaml
# Edit project.yaml with your executable and data paths

python main.py --config config/project.yaml --save-plots
```

After a run you will find:

- `data/outputs/lisflood82/calibrated.par` — best parameter set, ready for production runs
- `data/outputs/lisflood82/calibration_results.json` — full history and metrics
- `visualization/*.png` — progress, Pareto front, hydrograph, and inundation plots

<div class="callout">
  <p><strong>Model prerequisites:</strong> any working LISFLOOD-FP build works (the adapter only needs the <code>.par</code> in / <code>.max</code>, <code>.wd</code>, <code>.discharge</code> out contract). Building the integrated 8.2 source requires CMake ≥ 3.13, a C++14 compiler, and optionally CUDA Toolkit ≥ 9.0 and NetCDF. See the <a href="https://github.com/urabbani/self-calibrating-lisflood-fp/blob/main/SETUP_LISFLOOD82.md">LISFLOOD-FP setup guide</a>.</p>
</div>

## Calibration Metrics

<div class="metric-badges">
  <div class="metric-badge">
    <strong>NSE (Nash-Sutcliffe)</strong>
    <span>Temporal accuracy of simulated hydrograph vs. gauge observations (≤ 1)</span>
  </div>
  <div class="metric-badge">
    <strong>KGE (Kling-Gupta)</strong>
    <span>Decomposes bias, correlation, and variability of discharge time series (≤ 1)</span>
  </div>
  <div class="metric-badge">
    <strong>IoU (Intersection over Union)</strong>
    <span>Spatial overlap between simulated and satellite-derived inundation extent (0–1)</span>
  </div>
  <div class="metric-badge">
    <strong>F1 Score</strong>
    <span>Binary classification accuracy of flooded vs. dry pixels (0–1), plus timing and peak-flow diagnostics</span>
  </div>
</div>

**Composite score:** `0.4 × NSE + 0.3 × KGE + 0.3 × IoU` (weights configurable per objective).

Rule-of-thumb interpretation:

| Metric | Range | Considered good | Typical target |
|--------|-------|-----------------|----------------|
| NSE | −∞ … 1 | > 0.70 | 0.85 |
| KGE | −∞ … 1 | > 0.70 | 0.80 |
| IoU | 0 … 1 | > 0.60 | 0.70 |

## Calibratable Parameters

The adapter exposes 10 LISFLOOD-FP parameters for automatic optimization (names match the keywords accepted by the model's input parser):

| Parameter | Description | Range |
|-----------|-------------|-------|
| `fpfric` | Floodplain Manning's roughness coefficient | 0.01 – 0.10 |
| `SGCn` | Sub-grid channel Manning's roughness | 0.02 – 0.06 |
| `infiltration` | Infiltration rate (m/s) | 0.0 – 0.001 |
| `cfl` | CFL number for adaptive time-stepping | 0.3 – 0.9 |
| `theta` | Time-stepping weight parameter | 0.5 – 1.0 |
| `depththresh` | Minimum depth threshold (m) | 0.0005 – 0.01 |
| `gravity` | Gravitational acceleration (m/s²) | 9.7 – 9.9 |
| `max_Froude` | Maximum Froude number | 1.0 – 10000.0 |
| `SGCr` | Sub-grid channel width multiplier | 0.1 – 0.2 |
| `SGCp` | Sub-grid channel exponent | 0.7 – 0.85 |

## Configuration

All settings live in a single YAML file:

```yaml
project:
  name: "my-basin-study"

model:
  type: "lisflood82"
  executable: "/path/to/lisflood"   # any build honoring the .par/.max/.wd/.discharge contract
  param_template: "data/lisflood/template.par"
  use_cuda: false
  solver: "ACC"                     # ACC | FV1 | FV2 | DG2 | ACC_NUGRID

input_data:
  terrain: "data/terrain/dem.tif"
  boundary_discharge: "data/boundary/upstream.bci"

calibration:
  max_iterations: 100
  target_metrics:
    nse: 0.85
    kge: 0.80
    iou: 0.70
  objective_weights:
    nse: 0.40
    kge: 0.30
    iou: 0.30

observations:
  gauges:
    - id: "gauge_001"
      path: "data/observations/gauges/gauge_001.csv"
      location: [67.123, 24.567]
  satellite:
    - product: "sentinel1"
      path: "data/observations/satellite/flood_mask.tif"
      timestamp: "2026-06-03T10:00:00Z"

logging:
  level: "INFO"
  file: "logs/calibration.log"
```

See the [full LISFLOOD-FP 8.2 configuration example](https://github.com/urabbani/self-calibrating-lisflood-fp/blob/main/config/project_lisflood82.yaml.example) for every option. Surrogate modeling and MetaClaw cross-run learning sections exist in config schemas but are planned — keep them disabled.

## Inputs and Outputs

**Required inputs:**
- **Terrain (DEM)** — ESRI ASCII grid (LISFLOOD convention) with elevation in meters
- **Boundary discharge** — BCI time series (`TIME FLOW` rows) for the upstream boundary condition

**Optional inputs:**
- **Rainfall** — NetCDF/ASCII rainfall fields (not needed for boundary-driven runs)

**Validation data:**
- **Discharge observations** — gauge CSV with timestamps and discharge (m³/s); tz-aware timestamps supported
- **Inundation extent** — satellite-derived flood mask (GeoTIFF, binary or depth), any CRS (reprojected automatically)

**What you get:**
- **Calibrated parameters** — `.par` file ready for LISFLOOD-FP production runs
- **Calibration metrics** — NSE, KGE, IoU, F1, and composite score for every iteration
- **Pareto front** — multi-objective trade-off visualization and selectable solutions
- **Hydrograph comparison** — observed vs. simulated discharge over time
- **Inundation comparison** — simulated vs. satellite flood extent maps
- **Lessons learned** — recorded parameter correlations for future calibration runs

## Testing and CI

```bash
python -m pytest tests/ -v
```

88 unit and integration tests cover metric math, loop strategies, Pareto/convergence/lessons logic, temporal and spatial alignment, adapter `.par` I/O and output parsing, and satellite preprocessing — plus an end-to-end suite that drives the real calibration loop through the contract-compatible reference model. CI runs the full matrix on every push and pull request (GitHub Actions, Python 3.10–3.12 on Ubuntu).

<div class="callout">
  <p><strong>Model binary note:</strong> the integrated LISFLOOD-FP 8.2 fork does not currently compile (upstream defect — a half-completed storage migration in the solver files). Use any working LISFLOOD-FP build for the file contract, or run the demo via the reference model. See the README's "Building LISFLOOD-FP" section.</p>
</div>

## Frequently Asked Questions

<details class="faq-item">
  <summary>Do I need to compile LISFLOOD-FP to try the framework?</summary>
  <p>No. The demo generates a synthetic basin and runs the complete calibration loop against <code>scripts/reference_model.py</code>, which implements the same file contract as LISFLOOD-FP (<code>.par</code> in, <code>.max</code>/<code>.wd</code>/<code>.discharge</code> out). To calibrate a real basin, point <code>model.executable</code> at any working LISFLOOD-FP binary.</p>
</details>

<details class="faq-item">
  <summary>Which solvers does the adapter support, and is a GPU required?</summary>
  <p>All five LISFLOOD-FP 8.2 solvers: ACC, FV1, FV2, DG2, and ACC_NUGRID. A GPU is not required — the <code>use_cuda</code> flag toggles CUDA execution and the adapter manages the corresponding <code>.par</code> entry. GPU acceleration simply makes long iteration counts practical.</p>
</details>

<details class="faq-item">
  <summary>Can I calibrate a model other than LISFLOOD-FP?</summary>
  <p>Yes. Implement the small <code>ModelAdapter</code> interface (get/set parameters, run simulation, collect outputs) or use any executable honoring the LISFLOOD file contract — <code>.py</code> scripts are executed with the current interpreter, which is exactly how the reference model works.</p>
</details>

<details class="faq-item">
  <summary>What observations do I need for a calibration run?</summary>
  <p>Currently one gauge (the first entry in the config list is used) and one satellite flood mask per run; both observation types are required so all metrics can be computed. Multi-station gauge support is on the roadmap.</p>
</details>

<details class="faq-item">
  <summary>How many iterations are needed, and how long does a run take?</summary>
  <p>Default is 100 iterations. Wall-clock time is iterations × per-simulation runtime, so it is basin-size dependent; convergence checks (targets met or score plateau) can stop a run early. On a GPU, overnight runs of 100+ iterations are routine.</p>
</details>

<details class="faq-item">
  <summary>What is the "lessons learned" system?</summary>
  <p>When a parameter change causes a significant metric drop, the loop records the parameter diff and the affected objectives; metric trade-offs on the Pareto front are recorded too. The lessons persist in the run output and are designed to feed future cross-run learning (MetaClaw integration is planned).</p>
</details>

<details class="faq-item">
  <summary>Why does the integrated LISFLOOD-FP fork not compile?</summary>
  <p>The integrated 8.2 source carries upstream defects: the header switched to <code>std::vector</code> storage while solver sources still use pointer arithmetic, and the non-CUDA branch of <code>main()</code> references undeclared variables. These are defects of the integrated fork, not of this framework — the framework itself is fully tested via the reference model. Options: use a prebuilt LISFLOOD-FP binary, or fix the fork and build with <code>scripts/build_lisflood.py</code>.</p>
</details>

## Roadmap

- **HEC-HMS adapter** and **SWAT adapter** (extend beyond LISFLOOD-FP)
- **Surrogate (Gaussian process) accelerated search** to cut expensive simulation counts
- **MetaClaw lesson export** for cross-run, cross-basin learning
- **Google Earth Engine** automatic flood-mask extraction
- **Ensemble Kalman Filter** (sequential data-assimilation calibration)
- **Multi-station gauge support** and multi-catchment calibration with transfer learning
- **Real-time calibration** during flood events
- **Physics-Informed Neural Network (PINN)** surrogate

## Contributing

Contributions are welcome — especially new model adapters, metric additions, and solver fixes.

1. Fork the repository and create a branch from `main`
2. Add or update tests (`python -m pytest tests/ -v` must pass — the suite covers the adapter contract)
3. Use conventional commit messages (`feat:`, `fix:`, `docs:`, `test:`, `chore:`)
4. Open a pull request describing the problem and the approach

For questions and bug reports, open an [issue](https://github.com/urabbani/self-calibrating-lisflood-fp/issues).

## Related Projects

- **[LISFLOOD-FP 8.2 (integrated fork)](https://github.com/urabbani/lisflood-fp_8.2_update)** — the GPU-accelerated hydraulic model this framework calibrates
- **[AutoResearch (karpathy)](https://github.com/karpathy/autoresearch)** — the self-improving loop (modify → run → evaluate → keep/discard) that inspired the calibration engine
- **[AutoResearchClaw (aiming-lab)](https://github.com/aiming-lab/AutoResearchClaw)** — multi-stage research pipeline and MetaClaw learning that inspired the lessons-learned system

## Citation

If you use this software in your research, please cite:

<div class="citation-box">
<pre><code>@software{flood_autocalib,
  title = {Self-Calibrating {LISFLOOD-FP}},
  author = {Umair Rabbani},
  year = {2026},
  url = {https://github.com/urabbani/self-calibrating-lisflood-fp}
}</code></pre>
</div>

## Resources

<div class="link-grid">
  <a href="https://github.com/urabbani/self-calibrating-lisflood-fp">
    <svg width="16" height="16" viewBox="0 0 16 16" fill="currentColor"><path d="M8 0C3.58 0 0 3.58 0 8c0 3.54 2.29 6.53 5.47 7.59.4.07.55-.17.55-.38 0-.19-.01-.82-.01-1.49-2.01.37-2.53-.49-2.69-.94-.09-.23-.48-.94-.82-1.13-.28-.15-.68-.52-.01-.53.63-.01 1.08.58 1.23.82.72 1.21 1.87.87 2.33.66.07-.52.28-.87.51-1.07-1.78-.2-3.64-.89-3.64-3.95 0-.87.31-1.59.82-2.15-.08-.2-.36-1.02.08-2.12 0 0 .67-.21 2.2.82.64-.18 1.32-.27 2-.27.68 0 1.36.09 2 .27 1.53-1.04 2.2-.82 2.2-.82.44 1.1.16 1.92.08 2.12.51.56.82 1.27.82 2.15 0 3.07-1.87 3.75-3.65 3.95.29.25.54.73.54 1.48 0 1.07-.01 1.93-.01 2.2 0 .21.15.46.55.38A8.013 8.013 0 0016 8c0-4.42-3.58-8-8-8z"/></svg>
    Source Code
  </a>
  <a href="https://github.com/urabbani/self-calibrating-lisflood-fp/blob/main/QUICKSTART.md">
    <svg width="16" height="16" viewBox="0 0 16 16" fill="currentColor"><path d="M0 1.75A.75.75 0 01.75 1h4.253c1.227 0 2.317.59 3 1.501A3.744 3.744 0 0111.006 1h4.245a.75.75 0 01.75.75v10.5a.75.75 0 01-.75.75h-4.507a2.25 2.25 0 00-1.591.659l-.622.621a.75.75 0 01-1.06 0l-.622-.621A2.25 2.25 0 005.258 13H.75a.75.75 0 01-.75-.75V1.75z"/></svg>
    Quick Start Guide
  </a>
  <a href="https://github.com/urabbani/self-calibrating-lisflood-fp/blob/main/SETUP_LISFLOOD82.md">
    <svg width="16" height="16" viewBox="0 0 16 16" fill="currentColor"><path d="M7.775 3.275a.75.75 0 001.06 1.06l1.25-1.25a2 2 0 112.83 2.83l-2.5 2.5a2 2 0 01-2.83 0 .75.75 0 00-1.06 1.06 3.5 3.5 0 004.95 0l2.5-2.5a3.5 3.5 0 00-4.95-4.95l-1.25 1.25zm-4.69 9.64a2 2 0 010-2.83l2.5-2.5a2 2 0 012.83 0 .75.75 0 001.06-1.06 3.5 3.5 0 00-4.95 0l-2.5 2.5a3.5 3.5 0 004.95 4.95l1.25-1.25a.75.75 0 00-1.06-1.06l-1.25 1.25a2 2 0 01-2.83 0z"/></svg>
    LISFLOOD-FP Setup
  </a>
  <a href="https://github.com/urabbani/self-calibrating-lisflood-fp/issues">
    <svg width="16" height="16" viewBox="0 0 16 16" fill="currentColor"><path d="M8 1.5a6.5 6.5 0 100 13 6.5 6.5 0 000-13zM0 8a8 8 0 1116 0A8 8 0 010 8zm9 3a1 1 0 11-2 0 1 1 0 012 0zm-.25-6.25a.75.75 0 00-1.5 0v3.5a.75.75 0 001.5 0v-3.5z"/></svg>
    Report Issues
  </a>
  <a href="https://github.com/urabbani/self-calibrating-lisflood-fp/actions/workflows/tests.yml">
    <svg width="16" height="16" viewBox="0 0 16 16" fill="currentColor"><path d="M3.5 1.75a.25.25 0 01.25-.25h3a.75.75 0 000 1.5h.5a.75.75 0 000-1.5h2.086a.25.25 0 01.177.427L9.66 4.146a.25.25 0 000 .354l1.353 1.353a.25.25 0 01-.177.427h-.427l-2.275 4.55a.75.75 0 001.332.664.75.75 0 11.722.512 2.251 2.251 0 01-3.98-2.06l1.985-3.966H4.637a.25.25 0 01-.177-.427L6.34 4.5H4.5a.75.75 0 000 1.5h-.75a.75.75 0 01-.75-.75v-2.5a.75.75 0 01.055-.287L1.3 5.115a1.75 1.75 0 102.925 1.884L4.75 6.06l1.017 2.033A3.751 3.751 0 0010.65 9.5a2.25 2.25 0 002.25-2.25c0-.272-.053-.54-.152-.786l.52-.868A1.75 1.75 0 1011.43 4.4l-.645 1.077a.25.25 0 01-.434 0L8.86 2.786 7.69 4.436a.25.25 0 01-.415-.024L6.43 2.5H3.75a.75.75 0 00-.75.75V5a.75.75 0 01-.6.6l-1.2.3v-.5l1.47-3.15z"/></svg>
    CI Test Results
  </a>
  <a href="https://github.com/urabbani">
    <svg width="16" height="16" viewBox="0 0 16 16" fill="currentColor"><path d="M10.561 8.073a6.005 6.005 0 013.432 5.142.75.75 0 11-1.498.07 4.5 4.5 0 00-8.99 0 .75.75 0 11-1.498-.07 6.004 6.004 0 013.431-5.142 3.999 3.999 0 115.123 0zM10.5 5a2.5 2.5 0 10-5 0 2.5 2.5 0 005 0z"/></svg>
    Umair Rabbani
  </a>
  <a href="https://www.linkedin.com/in/drumairrabbani/">
    <svg width="16" height="16" viewBox="0 0 16 16" fill="currentColor"><path d="M0 1.146C0 .513.526 0 1.175 0h13.65C15.474 0 16 .513 16 1.146v13.708c0 .633-.526 1.146-1.175 1.146H1.175C.526 16 0 15.487 0 14.854V1.146zM4.943 12.57V6.3H2.508v6.27h2.435zM3.726 5.302c.846 0 1.372-.561 1.372-1.261-.016-.716-.526-1.261-1.355-1.261-.83 0-1.371.545-1.371 1.261 0 .7.526 1.261 1.34 1.261h.014zm5.04 7.268h2.435V9.04c0-.215.016-.43.079-.583.173-.43.567-.876 1.228-.876.867 0 1.213.661 1.213 1.631v3.358h2.435V8.913c0-2.254-1.204-3.3-2.81-3.3-1.316 0-1.893.737-2.211 1.237h.016v-1.06H8.766c.032.682 0 6.27 0 6.27h-.001z"/></svg>
    LinkedIn
  </a>
</div>
