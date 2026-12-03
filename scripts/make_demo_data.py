#!/usr/bin/env python3
"""
Generate the demo dataset for the self-calibrating framework.

Creates a synthetic valley DEM, then uses scripts/reference_model.py with a
fixed 'true' parameter set to produce:
    data/terrain/dem.asc                          (synthetic valley + channel)
    data/lisflood/gauges.txt                      (gauge cell coordinates)
    data/observations/gauges/gauge_001.csv        (hourly discharge, true run)
    data/observations/satellite/flood_mask.tif    (peak inundation, true run)

Run from the repository root:
    python scripts/make_demo_data.py
"""

import os
import subprocess
import sys
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
import rasterio
from rasterio.transform import from_origin

ROOT = Path(__file__).resolve().parent.parent

NCOLS, NROWS, CELLSIZE = 150, 100, 30.0
XLL, YLL = 500000.0, 3_000_000.0  # UTM Zone 42N (EPSG:32642)
CRS = "EPSG:32642"
CHANNEL_Y = 50

TRUE_PARAMS = {
    "fpfric": 0.05,
    "SGCn": 0.035,
    "SGCr": 0.15,
    "SGCp": 0.78,
    "infiltration": 0.0002,
    "cfl": 0.7,
    "theta": 1.0,
    "depththresh": 0.001,
    "gravity": 9.8,
    "max_Froude": 10000.0,
}
START_DATE = datetime(2026, 6, 1)


def write_dem(path: Path):
    """Synthetic valley: elevation drops along x, valley centered on CHANNEL_Y."""
    xs = np.arange(NCOLS)
    ys = np.arange(NROWS)
    xx, yy = np.meshgrid(xs, ys)

    drop = 45.0 * (1.0 - xx / NCOLS)                      # downstream slope
    valley = 10.0 * ((yy - CHANNEL_Y) / 50.0) ** 2         # broad valley
    channel = 4.0 * np.exp(-((yy - CHANNEL_Y) / 2.0) ** 2)  # incised channel
    noise = 0.15 * np.sin(xx / 7.0) * np.cos(yy / 5.0)     # gentle texture

    dem = drop + valley - channel + noise

    with open(path, 'w') as f:
        f.write(f"ncols {NCOLS}\nnrows {NROWS}\n")
        f.write(f"xllcorner {XLL}\nyllcorner {YLL}\n")
        f.write(f"cellsize {CELLSIZE}\nnodata_value -9999\n")
        for row in dem:
            f.write(" ".join(f"{v:.3f}" for v in row) + "\n")
    print(f"   Wrote {path}")


def write_gauges(path: Path):
    path.write_text(
        "# Gauge monitoring points: X Y NAME (grid cells, X=column, Y=row)\n"
        f"120 {CHANNEL_Y} gauge_001\n")
    print(f"   Wrote {path}")


def run_reference_model(par_path: Path):
    model = ROOT / "scripts" / "reference_model.py"
    result = subprocess.run(
        [sys.executable, str(model), "-v", str(par_path)],
        capture_output=True, text=True)
    if result.returncode != 0:
        print(result.stdout)
        raise RuntimeError(f"reference_model failed: {result.stderr}")
    return result


def build_par(path: Path, params: dict):
    template = (ROOT / "data" / "lisflood" / "template.par").read_text()
    lines = []
    for line in template.splitlines():
        parts = line.split()
        if parts and parts[0] in params:
            lines.append(f"{parts[0]} {params[parts[0]]:.6f}")
        else:
            lines.append(line)
    path.write_text("\n".join(lines) + "\n")


def make_obs(run_dir: Path, gauge_csv: Path, mask_tif: Path):
    discharge_file = run_dir / "demo_run.discharge"
    max_file = run_dir / "demo_run.max"

    # --- gauge csv ---
    times, q = [], []
    with open(discharge_file) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith(('#', 'Discharge', 'Time')):
                continue
            parts = line.split()
            try:
                times.append(float(parts[0]))
                q.append(float(parts[1]))
            except ValueError:
                continue
    with open(gauge_csv, 'w') as f:
        f.write("timestamp,discharge\n")
        for t, v in zip(times, q):
            ts = START_DATE + timedelta(seconds=t)
            f.write(f"{ts.strftime('%Y-%m-%dT%H:%M:%SZ')},{v:.1f}\n")
    print(f"   Wrote {gauge_csv} ({len(q)} hourly values)")

    # --- satellite mask from max depth ---
    grid = np.loadtxt(max_file)
    mask = (grid > 0.1).astype(np.uint8)
    transform = from_origin(XLL, YLL + NROWS * CELLSIZE, CELLSIZE, CELLSIZE)
    with rasterio.open(
        mask_tif, 'w', driver='GTiff', height=NROWS, width=NCOLS,
        count=1, dtype='uint8', crs=CRS, transform=transform,
    ) as dst:
        dst.write(mask, 1)
    print(f"   Wrote {mask_tif} ({mask.sum()} flooded cells)")


def main():
    terrain = ROOT / "data" / "terrain"
    run_dir = ROOT / "data" / "outputs" / "demo"
    gauges_dir = ROOT / "data" / "observations" / "gauges"
    sat_dir = ROOT / "data" / "observations" / "satellite"
    for d in (terrain, run_dir, gauges_dir, sat_dir):
        d.mkdir(parents=True, exist_ok=True)

    print("Generating demo dataset...")
    write_dem(terrain / "dem.asc")
    write_gauges(ROOT / "data" / "lisflood" / "gauges.txt")

    # reference run with true parameters
    par = run_dir / "demo_run.par"
    build_par(par, TRUE_PARAMS)
    # resroot/gaugefile must be absolute for the run directory
    txt = par.read_text()
    txt = txt.replace("resroot ./simulation", "resroot ./demo_run")
    txt = txt.replace("gaugefile gauges.txt",
                      f"gaugefile {ROOT / 'data' / 'lisflood' / 'gauges.txt'}")
    txt = txt.replace("DEMfile ../terrain/dem.asc",
                      f"DEMfile {terrain / 'dem.asc'}")
    txt = txt.replace("bcifile ../boundary/upstream.bci",
                      f"bcifile {ROOT / 'data' / 'boundary' / 'upstream.bci'}")
    par.write_text(txt)

    run_reference_model(par)
    make_obs(run_dir, gauges_dir / "gauge_001.csv", sat_dir / "flood_mask.tif")
    print("Done. Demo data ready for config/project_demo.yaml")


if __name__ == "__main__":
    main()
