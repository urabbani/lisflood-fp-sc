"""
LISFLOOD-FP 8.2 model adapter.
Specifically adapted for urabbani/lisflood-fp_8.2_update with GPU acceleration,
multiple solvers, and enhanced features.

Parameter names match the keywords accepted by the model's input parser
(src/lisflood-fp/src/pars.cpp), so proposed values are written verbatim to the
.par file.
"""

import glob
import os
import re
import shutil
import subprocess
import sys
import logging
import numpy as np
import rasterio
from pathlib import Path
from typing import Dict, Any, Optional, Tuple

from models.adapter import ModelAdapter, SimulationResult

logger = logging.getLogger(__name__)

# Path-valued .par keywords that must be resolved to absolute paths, because
# the simulation runs with cwd = output_dir.
PATH_KEYWORDS = [
    "DEMfile", "bcifile", "gaugefile", "stagefile", "startfile",
    "binarystartfile", "rainfall", "dynamicrainfile", "rainfallmask",
    "manningfile", "SGCwidth", "SGCbank", "SGCbed", "SGCmanningfile",
    "SGCdirnfile", "weirfile", "leveefile", "damfile", "evaporation",
]

SOLVER_KEYWORDS = {
    "ACC": "acceleration",
    "FV1": "fv1",
    "FV2": "fv2",
    "DG2": "dg2",
    "ACC_NUGRID": "acc_nugrid",
}


class LISFLOOD82Adapter(ModelAdapter):
    """Adapter for LISFLOOD-FP 8.2 with GPU acceleration and advanced solvers"""

    def __init__(self, config: Dict[str, Any]):
        super().__init__(config)

        self.executable = self._resolve_executable(config["executable"])
        # Runs execute with cwd=output_dir, so the executable must be absolute
        if not os.path.isabs(self.executable) and os.path.exists(self.executable):
            self.executable = os.path.abspath(self.executable)
        self.param_template = config["param_template"]
        self.output_dir = os.path.abspath(config["output_dir"])

        # LISFLOOD-FP 8.2 calibratable parameters (keyword = parser name)
        self.param_ranges = {
            # Hydraulic parameters
            "fpfric": {
                "value": 0.035,
                "min": 0.01,
                "max": 0.1,
                "description": "Floodplain Manning's n",
                "unit": "s/m^(1/3)"
            },
            "SGCn": {
                "value": 0.035,
                "min": 0.02,
                "max": 0.06,
                "description": "Sub-grid channel Manning's n",
                "unit": "s/m^(1/3)"
            },

            # Infiltration
            "infiltration": {
                "value": 0.0001,
                "min": 0.0,
                "max": 0.001,
                "description": "Infiltration rate",
                "unit": "m/s"
            },

            # Numerical parameters
            "cfl": {
                "value": 0.7,
                "min": 0.3,
                "max": 0.9,
                "description": "CFL number (time step control)",
                "unit": "-"
            },
            "theta": {
                "value": 1.0,
                "min": 0.5,
                "max": 1.0,
                "description": "Time-stepping parameter",
                "unit": "-"
            },
            "depththresh": {
                "value": 0.001,
                "min": 0.0005,
                "max": 0.01,
                "description": "Minimum depth threshold",
                "unit": "m"
            },

            # Physical parameters
            "gravity": {
                "value": 9.8,
                "min": 9.7,
                "max": 9.9,
                "description": "Gravitational acceleration",
                "unit": "m/s²"
            },
            "max_Froude": {
                "value": 10000.0,
                "min": 1.0,
                "max": 10000.0,
                "description": "Maximum Froude number",
                "unit": "-"
            },

            # Sub-grid channel parameters
            "SGCr": {
                "value": 0.15,
                "min": 0.1,
                "max": 0.2,
                "description": "Sub-grid channel multiplier",
                "unit": "-"
            },
            "SGCp": {
                "value": 0.78,
                "min": 0.7,
                "max": 0.85,
                "description": "Sub-grid channel exponent",
                "unit": "-"
            },
        }

        # Solver options
        self.solver_options = {
            "ACC": "Acceleration solver (simplified momentum)",
            "FV1": "First-order finite volume",
            "FV2": "Second-order finite volume",
            "DG2": "Discontinuous Galerkin (higher order)",
            "ACC_NUGRID": "Non-uniform grid acceleration"
        }

        # Load template .par file
        self.template_lines = self._load_template()

        # Simulation options
        self.use_cuda = config.get("use_cuda", False)
        self.verbose = config.get("verbose", True)
        self.solver = config.get("solver", "ACC")  # Default: ACC (fastest)

    @staticmethod
    def _resolve_executable(executable: str) -> str:
        """
        Resolve 'auto' to the integrated LISFLOOD-FP binary (if built).

        The integrated fork in src/lisflood-fp currently fails to compile
        upstream (half-completed vector migration); builds are therefore not
        attempted automatically. Build with scripts/build_lisflood.py or set
        an explicit path in config ('executable').
        """
        if executable != "auto":
            return executable

        project_root = Path(__file__).resolve().parent.parent.parent
        build_dir = project_root / "src" / "lisflood-fp" / "build"

        for candidate in [build_dir / "lisflood", build_dir / "lisflood.exe",
                          build_dir / "Release" / "lisflood.exe"]:
            if candidate.exists():
                logger.info("Using integrated LISFLOOD-FP binary: %s", candidate)
                return str(candidate)

        raise FileNotFoundError(
            "No compiled LISFLOOD-FP binary found in src/lisflood-fp/build/.\n"
            "Build it with: python scripts/build_lisflood.py --cuda\n"
            "(requires CUDA toolkit; see SETUP_LISFLOOD82.md), or set "
            "'executable:' in the config to a prebuilt LISFLOOD-FP binary."
        )

    def _load_template(self) -> list:
        """Load template .par file lines"""
        if not os.path.exists(self.param_template):
            raise FileNotFoundError(f"Template file not found: {self.param_template}")

        with open(self.param_template, 'r') as f:
            return f.readlines()

    def get_parameters(self) -> Dict[str, Dict[str, float]]:
        """Return LISFLOOD-FP 8.2 parameters with ranges"""
        return self.param_ranges.copy()

    def set_parameters(self, params: Dict[str, float]) -> str:
        """
        Write the simulation .par file.

        For each calibratable parameter the template is updated as follows:
        an active line is replaced, a commented-out line is uncommented, or
        (if absent) a line is appended. Framework-owned settings (output root,
        solver selection, CUDA, input paths) are normalized so the run works
        regardless of template contents.

        Returns:
            Path to written .par file
        """
        self.current_params = params.copy()

        lines = list(self.template_lines)

        for param_name, param_value in params.items():
            lines = self._set_par_keyword(lines, param_name, f"{param_value:.6f}")

        # Framework contract: outputs land in output_dir with predictable names,
        # and the simulation is run with cwd = output_dir.
        lines = self._set_par_keyword(lines, "resroot", "./simulation")
        lines = self._apply_solver(lines)

        if self.use_cuda:
            if not any(re.match(r'^\s*cuda(\s|$)', l) for l in lines):
                lines.append("cuda\n")
        else:
            lines = [l for l in lines if not re.match(r'^\s*cuda(\s|$)', l)]

        # Input paths are relative to the template location; make them absolute.
        template_dir = os.path.dirname(os.path.abspath(self.param_template))
        lines = [self._resolve_par_path(l, template_dir) for l in lines]

        os.makedirs(self.output_dir, exist_ok=True)
        output_par = os.path.abspath(os.path.join(self.output_dir, "simulation.par"))
        with open(output_par, 'w') as f:
            f.writelines(lines)

        return output_par

    @staticmethod
    def _set_par_keyword(lines: list, keyword: str, value: str) -> list:
        """Replace active line, uncomment commented line, or append keyword."""
        active = re.compile(rf'^\s*{re.escape(keyword)}(\s+.*)?$')
        commented = re.compile(rf'^\s*#\s*{re.escape(keyword)}(\s+.*)?$')

        out = []
        replaced = False
        for line in lines:
            is_active = bool(active.match(line)) and not replaced
            is_comment = bool(commented.match(line))
            if is_active:
                line = f"{keyword} {value}\n"
                replaced = True
            elif is_comment:
                line = f"{keyword} {value}\n"
                replaced = True
            elif bool(active.match(line)):
                # duplicate active line: drop it, keep first replacement
                continue
            out.append(line)

        if not replaced:
            out.append(f"{keyword} {value}\n")
        return out

    def _apply_solver(self, lines: list) -> list:
        """Strip all solver-selection keywords and write the configured one."""
        drop = re.compile(
            r'^\s*(' + '|'.join(SOLVER_KEYWORDS.values()) + r')(\s|$)', re.IGNORECASE)
        lines = [l for l in lines if not drop.match(l)]
        kw = SOLVER_KEYWORDS[self.solver]
        lines.append(f"{kw}\n")
        return lines

    @staticmethod
    def _resolve_par_path(line: str, template_dir: str) -> str:
        """Make file references in the .par absolute (relative to template dir)."""
        eol = "\n" if line.endswith("\n") else ""
        stripped = line[:-1] if eol else line
        for kw in PATH_KEYWORDS:
            m = re.match(rf'^(\s*{kw}\s+)(\S+)(.*)$', stripped)
            if m:
                path = m.group(2)
                if not os.path.isabs(path):
                    path = os.path.normpath(os.path.join(template_dir, path))
                return f"{m.group(1)}{path}{m.group(3)}{eol}"
        return line

    def run_simulation(self, storm_event: Dict[str, Any]) -> SimulationResult:
        """
        Run LISFLOOD-FP 8.2 simulation.

        The simulation runs with cwd = output_dir, so the framework contract
        is: resroot=./simulation -> outputs simulation.max/.wd/.discharge in
        output_dir. All .par file paths are absolute (see set_parameters).

        Returns:
            SimulationResult with discharge and inundation outputs
        """
        try:
            # 1. Update parameters
            par_file = self.set_parameters(self.current_params)

            # 2. Build command (CUDA is controlled via the .par 'cuda' line).
            #    A .py executable is run with the current interpreter
            #    (supports contract-compatible model stand-ins).
            cmd = ([sys.executable, self.executable]
                   if self.executable.endswith(".py") else [self.executable])

            if self.verbose:
                cmd.append("-v")

            cmd.append(par_file)

            # 3. Run simulation
            print(f"   Running LISFLOOD-FP 8.2...")
            print(f"   Command: {' '.join(cmd)}")

            result = subprocess.run(
                cmd,
                capture_output=True,
                text=True,
                cwd=self.output_dir,
                timeout=3600  # 1 hour timeout
            )

            if result.returncode != 0:
                error_msg = result.stderr if result.stderr else "Unknown error"
                return SimulationResult(
                    success=False,
                    error=f"LISFLOOD-FP failed (code {result.returncode}): {error_msg}"
                )

            # 4. Extract outputs
            discharge = self._extract_discharge()
            inundation = self._extract_inundation()

            return SimulationResult(
                discharge=discharge,
                inundation=inundation,
                success=True
            )

        except subprocess.TimeoutExpired:
            return SimulationResult(
                success=False,
                error="LISFLOOD-FP simulation timeout (1 hour)"
            )
        except Exception as e:
            return SimulationResult(
                success=False,
                error=f"LISFLOOD-FP error: {str(e)}"
            )

    def _extract_discharge(self) -> Dict[str, np.ndarray]:
        """
        Extract discharge time series from LISFLOOD-FP 8.2 gauge output.

        The model writes '<resroot>.discharge' (one row per output time:
        seconds-since-start followed by one column per gauge location).
        """
        discharge_file = os.path.join(self.output_dir, "simulation.discharge")

        if not os.path.exists(discharge_file):
            candidates = sorted(glob.glob(os.path.join(self.output_dir, "*.discharge")))
            if candidates:
                discharge_file = candidates[0]

        if not os.path.exists(discharge_file):
            logger.warning("Discharge file not found in %s", self.output_dir)
            return {"timestamps": np.array([]), "values": np.array([])}

        timestamps = []
        values = []

        try:
            with open(discharge_file, 'r') as f:
                for line in f:
                    line = line.strip()
                    if not line or line.startswith('#'):
                        continue

                    parts = line.replace(';', ' ').split()
                    if len(parts) >= 2:
                        try:
                            timestamps.append(float(parts[0]))  # Time (seconds)
                            values.append(float(parts[1]))       # Gauge 1 (m³/s)
                        except ValueError:
                            continue
        except Exception as e:
            logger.warning("Error reading discharge file: %s", str(e))
            return {"timestamps": np.array([]), "values": np.array([])}

        print(f"   Extracted {len(values)} discharge data points")

        return {
            "timestamps": np.array(timestamps),
            "values": np.array(values)
        }

    def _extract_inundation(self) -> Dict[str, Any]:
        """
        Extract inundation depth grid from LISFLOOD-FP 8.2 output.

        Output grids (written next to output_dir per resroot):
        - .max: maximum water depths (headerless ASCII grid)
        - .wd: water depths at save intervals
        LISFLOOD's native .max/.wd files are headerless and cannot be read
        by rasterio; they are parsed directly. ESRI .asc files are read via
        rasterio when available.
        """
        inundation_file = None
        for ext in ["simulation.max", "simulation.wd"]:
            test = os.path.join(self.output_dir, ext)
            if os.path.exists(test):
                inundation_file = test
                break
        if inundation_file is None:
            candidates = sorted(glob.glob(os.path.join(self.output_dir, "*.max")))
            if candidates:
                inundation_file = candidates[0]

        if inundation_file is None:
            logger.warning("Inundation file not found in %s", self.output_dir)
            return {"grid": np.array([]), "resolution": None, "crs": None,
                    "transform": None}

        print(f"   Found inundation file: {inundation_file}")

        if inundation_file.endswith('.asc'):
            try:
                return self._read_asc_with_georef(inundation_file)
            except Exception as e:
                logger.warning("rasterio could not read %s: %s", inundation_file, e)

        return self._read_headerless_grid(inundation_file)

    def _read_asc_with_georef(self, file_path: str) -> Dict[str, Any]:
        """Read a georeferenced raster (ESRI .asc) with rasterio."""
        with rasterio.open(file_path) as src:
            grid = src.read(1)
            resolution = src.res[0]
            crs = src.crs
            transform = src.transform

        print(f"   Grid shape: {grid.shape}")
        print(f"   Depth range: {np.nanmin(grid):.3f} - {np.nanmax(grid):.3f} m")

        return {
            "grid": grid,
            "resolution": resolution,
            "crs": crs,
            "transform": transform
        }

    @staticmethod
    def _read_headerless_grid(file_path: str) -> Dict[str, Any]:
        """Read a headerless ASCII grid (LISFLOOD .max/.wd format)."""
        rows = []
        with open(file_path, 'r') as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith('#'):
                    continue
                try:
                    rows.append([float(v) for v in line.replace(',', ' ').split()])
                except ValueError:
                    continue

        if not rows:
            logger.warning("No numeric data in %s", file_path)
            return {"grid": np.array([]), "resolution": None, "crs": None,
                    "transform": None}

        grid = np.array(rows, dtype=np.float64)
        # LISFLOOD nodata value
        grid[grid <= -9999.0] = 0.0

        print(f"   Grid shape: {grid.shape}")
        print(f"   Depth range: {grid.min():.3f} - {grid.max():.3f} m")
        print(f"   Flooded cells (>0.1 m): {np.sum(grid > 0.1)} / {grid.size}")

        return {"grid": grid, "resolution": None, "crs": None, "transform": None}

    def get_outputs(self) -> Dict[str, Any]:
        """Get model outputs for calibration"""
        discharge = self._extract_discharge()
        inundation = self._extract_inundation()

        return {
            "discharge": discharge,
            "inundation": inundation
        }

    def save_config(self, output_path: str):
        """Save calibrated parameters to .par file"""
        par_file = self.set_parameters(self.current_params)

        # Copy to output path
        shutil.copy2(par_file, output_path)

        print(f"Calibrated parameters saved to: {output_path}")

    def set_solver(self, solver: str):
        """Set numerical solver (ACC, FV1, FV2, DG2, ACC_NUGRID)"""
        if solver not in self.solver_options:
            raise ValueError(f"Unknown solver: {solver}. Options: {list(self.solver_options.keys())}")

        self.solver = solver
        print(f"Solver set to: {solver} ({self.solver_options[solver]})")

    def set_gpu(self, enable: bool):
        """Enable/disable GPU acceleration"""
        self.use_cuda = enable
        print(f"GPU acceleration: {'enabled' if enable else 'disabled'}")
