"""
Self-Calibrating LISFLOOD-FP
Main entry point for automatic flood model calibration.
"""

import argparse
import sys
import yaml
import os
import json
import logging
from pathlib import Path

import numpy as np

from models.lisflood82.adapter import LISFLOOD82Adapter
from calibration.loop import AutoCalibrationLoop
from data.preprocessing import load_observations, validate_input_data
from satellite.preprocessor import SatelliteInundation

logger = logging.getLogger(__name__)


def load_config(config_path: str) -> dict:
    """Load YAML configuration file"""
    with open(config_path, 'r') as f:
        return yaml.safe_load(f)


def setup_directories(config: dict):
    """Create necessary directories"""
    directories = [
        "data/outputs",
        "data/observations/gauges",
        "data/observations/satellite",
        "visualization",
        "logs"
    ]

    for directory in directories:
        Path(directory).mkdir(parents=True, exist_ok=True)

    print("✅ Directory structure created")


def setup_logging(config: dict):
    """Configure logging from config (file and/or console)."""
    log_config = config.get("logging", {})
    log_level = getattr(logging, log_config.get("level", "INFO").upper(), logging.INFO)
    log_file = log_config.get("file")
    log_console = log_config.get("console", True)

    handlers = []
    if log_file:
        os.makedirs(os.path.dirname(log_file), exist_ok=True)
        handlers.append(logging.FileHandler(log_file))
    if log_console:
        handlers.append(logging.StreamHandler())

    logging.basicConfig(
        level=log_level,
        format='%(asctime)s - %(name)s - %(levelname)s - %(message)s',
        handlers=handlers if handlers else None
    )


def get_boundary_path(input_data: dict) -> str:
    """Boundary discharge may be a path string or a {path: ...} mapping."""
    boundary = input_data["boundary_discharge"]
    return boundary.get("path") if isinstance(boundary, dict) else boundary


def build_storm_event(config: dict, gauge_data: dict, satellite_data: dict) -> dict:
    """Assemble the storm event dict consumed by the calibration loop."""
    input_data = config["input_data"]
    return {
        "start_date": input_data["rainfall"]["start_date"],
        "end_date": input_data["rainfall"]["end_date"],
        "rainfall_data": input_data["rainfall"].get("path"),
        "boundary_discharge": get_boundary_path(input_data),
        "observations": {
            "gauge": gauge_data,
            "satellite": satellite_data,
        }
    }


def main():
    parser = argparse.ArgumentParser(
        description="Self-Calibrating LISFLOOD-FP",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )

    parser.add_argument(
        "--config",
        type=str,
        default="config/project.yaml",
        help="Path to configuration file"
    )

    parser.add_argument(
        "--max-iterations",
        type=int,
        default=None,
        help="Override max iterations from config"
    )

    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Print detailed progress"
    )

    parser.add_argument(
        "--save-plots",
        action="store_true",
        help="Generate calibration visualization plots"
    )

    args = parser.parse_args()

    # Load configuration
    print(f"\n🔧 Loading configuration from: {args.config}")
    config = load_config(args.config)

    setup_logging(config)

    # Setup directories
    setup_directories(config)

    # Validate input data paths before doing any expensive work
    validate_input_data(config)

    # Initialize model adapter
    print(f"\n🏗️  Initializing {config['model']['type']} adapter...")
    model_config = config["model"]

    if config["model"]["type"] in ("lisflood82", "lisflood-fp"):
        model = LISFLOOD82Adapter(model_config)
    else:
        raise ValueError(f"Unsupported model: {config['model']['type']}. Use 'lisflood82'")

    # Load observations
    print("\n📊 Loading observation data...")

    gauge_config = config["observations"]["gauges"][0]
    gauge_data = load_observations(gauge_config["path"], "gauge")

    satellite_config = config["observations"]["satellite"][0]

    # Auto-extract via GEE if enabled
    if satellite_config.get("auto_extract", {}).get("enabled"):
        print("   Extracting flood mask from Google Earth Engine...")
        # (GEE integration placeholder)
        print("   ⚠️  GEE extraction not yet implemented")
        print(f"   Using existing file: {satellite_config['path']}")

    # Load satellite mask, keeping its georeferencing for grid alignment
    sat_processor = SatelliteInundation()
    inundation_mask = sat_processor.load_flood_mask(satellite_config["path"])
    satellite_data = {
        "mask": inundation_mask,
        "transform": sat_processor.src_transform,
        "crs": str(sat_processor.src_crs) if sat_processor.src_crs else None,
    }

    # Prepare storm event
    storm_event = build_storm_event(config, gauge_data, satellite_data)

    # Initialize calibration loop
    print("\n🔄 Initializing calibration loop...")
    loop = AutoCalibrationLoop(
        model_adapter=model,
        storm_event=storm_event,
        target_metrics=config["calibration"]["target_metrics"],
        weights=config["calibration"]["objective_weights"]
    )

    # Run calibration
    max_iterations = args.max_iterations or config["calibration"]["max_iterations"]

    print(f"\n🚀 Starting calibration (max {max_iterations} iterations)...")
    results = loop.run(max_iterations=max_iterations, verbose=args.verbose)

    # Save results
    output_dir = config["model"]["output_dir"]
    os.makedirs(output_dir, exist_ok=True)
    results_path = os.path.join(output_dir, "calibration_results.json")

    with open(results_path, 'w') as f:
        json.dump(results, f, indent=2)

    print(f"\n📁 Calibration results saved to: {results_path}")

    # Summary
    print("\n" + "="*60)
    print("📊 CALIBRATION SUMMARY")
    print("="*60)
    print(f"Iterations: {results['iterations']}")
    print(f"Converged: {results['converged']}")

    if not results["best_params"]:
        print("\n⚠️  No simulation completed successfully.")
        print("   Check the model executable, input data, and output paths.")
        print(f"   Details: {results['history'][-1]['metrics'] if results['history'] else 'n/a'}")
        print("   Run with --verbose for per-iteration error messages.")
        sys.exit(1)

    targets = config["calibration"]["target_metrics"]

    # Save best parameters to .par file
    best_params_path = os.path.join(output_dir, "calibrated.par")
    model.save_config(best_params_path)

    print(f"\nBest Metrics:")
    print(f"  NSE: {results['best_metrics']['nse']:.4f} (target: {targets['nse']})")
    print(f"  KGE: {results['best_metrics']['kge']:.4f} (target: {targets['kge']})")
    print(f"  IoU: {results['best_metrics']['iou']:.4f} (target: {targets['iou']})")
    print(f"\nBest Score: {results['best_score']:.4f}")
    print(f"Pareto Front: {len(results['pareto_front'])} solutions")
    print(f"Lessons Learned: {len(results['lessons'])}")

    # Generate plots if requested
    if args.save_plots:
        print("\n📈 Generating visualization plots...")
        from visualization.plots import (
            plot_calibration_progress,
            plot_pareto_front,
            plot_hydrograph_comparison,
            plot_inundation_comparison,
            plot_parameter_evolution,
        )

        plot_calibration_progress(
            results["history"],
            os.path.join("visualization", "calibration_progress.png")
        )

        plot_pareto_front(
            results["pareto_front"],
            os.path.join("visualization", "pareto_front.png")
        )

        model_outputs = model.get_outputs()
        if model_outputs["discharge"].get("values", []).size > 0:
            plot_hydrograph_comparison(
                gauge_data,
                model_outputs["discharge"],
                os.path.join("visualization", "hydrograph_comparison.png")
            )

        if model_outputs["inundation"].get("grid", np.array([])).size > 0:
            plot_inundation_comparison(
                inundation_mask,
                model_outputs["inundation"]["grid"],
                os.path.join("visualization", "inundation_comparison.png")
            )

        plot_parameter_evolution(
            results["history"],
            list(results["best_params"].keys()),
            os.path.join("visualization", "parameter_evolution.png")
        )

        print("   Plots saved to visualization/")

    # Export lessons to MetaClaw if enabled
    if config.get("metaclaw", {}).get("enabled", False):
        print("\n🧠 Exporting lessons to MetaClaw...")
        # (MetaClaw integration placeholder)
        print("   ⚠️  MetaClaw integration not yet implemented")

    print("\n✅ Calibration complete!")
    sys.exit(0)


if __name__ == "__main__":
    main()
