"""
End-to-end integration test: the full calibration loop driven through the
reference model (scripts/reference_model.py), which implements the same
file contract as LISFLOOD-FP.

Requires the demo dataset: python scripts/make_demo_data.py
"""

import json
from pathlib import Path

import pytest
import yaml

from models.lisflood82.adapter import LISFLOOD82Adapter
from calibration.loop import AutoCalibrationLoop
from data.preprocessing import load_observations
from satellite.preprocessor import SatelliteInundation
from main import build_storm_event

ROOT = Path(__file__).resolve().parent.parent
DEMO_CONFIG = ROOT / "config" / "project_demo.yaml"
DEMO_FILES = [
    ROOT / "data" / "terrain" / "dem.asc",
    ROOT / "data" / "observations" / "gauges" / "gauge_001.csv",
    ROOT / "data" / "observations" / "satellite" / "flood_mask.tif",
    ROOT / "scripts" / "reference_model.py",
]

demo_ready = all(f.exists() for f in DEMO_FILES)


@pytest.mark.skipif(not demo_ready, reason="run scripts/make_demo_data.py")
class TestEndToEndReference:

    @pytest.fixture
    def engine(self, tmp_path):
        config = yaml.safe_load(open(DEMO_CONFIG))
        config["model"]["executable"] = str(ROOT / "scripts" / "reference_model.py")
        config["model"]["output_dir"] = str(tmp_path)

        model = LISFLOOD82Adapter(config["model"])
        gauge = load_observations(
            config["observations"]["gauges"][0]["path"], "gauge")
        sat = SatelliteInundation()
        mask = sat.load_flood_mask(config["observations"]["satellite"][0]["path"])
        storm = build_storm_event(config, gauge, {
            "mask": mask,
            "transform": sat.src_transform,
            "crs": str(sat.src_crs) if sat.src_crs else None,
        })
        loop = AutoCalibrationLoop(
            model, storm,
            config["calibration"]["target_metrics"],
            config["calibration"]["objective_weights"],
        )
        return loop, tmp_path, config

    def test_all_iterations_succeed_and_improve(self, engine):
        loop, tmp_path, config = engine
        # Parameter search is seeded per-iteration, so this is deterministic
        results = loop.run(max_iterations=15, verbose=False)

        assert results["iterations"] == 15
        assert len(results["pareto_front"]) >= 1

        nse_vals = [r["metrics"]["nse"] for r in results["history"]]
        assert all(v != float("-inf") for v in nse_vals)

        first = results["history"][0]["score"]
        assert results["best_score"] > first, \
            f"calibration did not improve: {first:.3f} -> {results['best_score']:.3f}"

    def test_outputs_written(self, engine):
        loop, tmp_path, config = engine
        loop.run(max_iterations=3, verbose=False)
        assert (tmp_path / "simulation.par").exists()
        assert (tmp_path / "simulation.max").exists()
        assert (tmp_path / "simulation.discharge").exists()

        par = (tmp_path / "simulation.par").read_text()
        assert "resroot ./simulation" in par
        assert any(l.startswith("fpfric ") for l in par.splitlines())

    def test_results_json_serializable(self, engine):
        loop, tmp_path, config = engine
        results = loop.run(max_iterations=3, verbose=False)
        # Must round-trip through JSON (main.py dumps this to file)
        parsed = json.loads(json.dumps(results))
        assert parsed["best_params"]
        assert isinstance(parsed["lessons"], list)
