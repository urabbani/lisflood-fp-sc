#!/usr/bin/env python3
"""
Reference model: a lightweight stand-in for LISFLOOD-FP that implements the
same file contract as the integrated model.

Purpose: end-to-end testing of the calibration pipeline (parameter writing,
simulation invocation, output parsing, metric computation) without requiring
a compiled LISFLOOD-FP binary. NOT a hydraulic model — it implements an
analytical Manning-based flow routing whose outputs depend monotonically on
the calibratable parameters, so calibration behaviour can be verified.

I/O contract (matches models/lisflood82/adapter.py):
    usage: reference_model.py [-v] <parfile>
    reads : DEMfile (ESRI ASCII), bcifile (TIME FLOW rows),
            gaugefile (X Y NAME cell-coordinate rows)
    writes: <resroot>.max, <resroot>.wd  (headerless depth grids, metres)
            <resroot>.discharge          (TIME(s) Q per gauge rows)
"""

import os
import sys

import numpy as np


def read_par(path):
    """Parse an LISFLOOD-style .par file into {keyword: value(s)}."""
    params = {}
    with open(path, 'r') as f:
        for line in f:
            line = line.split('#')[0].strip()
            if not line:
                continue
            parts = line.split()
            key, rest = parts[0], parts[1:]
            if len(rest) == 0:
                params[key] = True
            elif len(rest) == 1:
                params[key] = rest[0]
            else:
                params[key] = rest
    return params


def read_ascii_dem(path):
    """Read an ESRI ASCII grid: returns (grid, cellsize)."""
    with open(path, 'r') as f:
        lines = [l.strip() for l in f if l.strip()]
    header = {}
    data_start = 0
    for i, line in enumerate(lines):
        low = line.lower()
        if low.startswith(('ncols', 'nrows', 'xllcorner', 'yllcorner',
                           'dx', 'dy', 'cellsize', 'nodata_value')):
            header[low.split()[0]] = float(line.split()[1])
            data_start = i + 1
        else:
            break
    rows = [[float(v) for v in l.split()] for l in lines[data_start:]]
    grid = np.array(rows)
    cellsize = header.get('cellsize', header.get('dx', 30.0))
    return grid, cellsize


def read_bci(path):
    """Read TIME FLOW boundary rows into (times, flows)."""
    times, flows = [], []
    with open(path, 'r') as f:
        for line in f:
            line = line.split('#')[0].strip()
            if not line:
                continue
            parts = line.split()
            if len(parts) >= 2:
                try:
                    times.append(float(parts[0]))
                    flows.append(float(parts[1]))
                except ValueError:
                    continue
    return np.array(times), np.array(flows)


def read_gauges(path):
    """Read X Y NAME gauge cell coordinates."""
    gauges = []
    with open(path, 'r') as f:
        for line in f:
            line = line.split('#')[0].strip()
            if not line:
                continue
            parts = line.split()
            if len(parts) >= 2:
                name = parts[2] if len(parts) > 2 else f"gauge{len(gauges)+1}"
                gauges.append((int(parts[0]), int(parts[1]), name))
    return gauges


def manning_velocity(depth, slope, n, gravity):
    """Manning velocity for wide-channel flow (m/s)."""
    return max(1e-6, (gravity ** 0.5) * (max(depth, 1e-4) ** (2.0 / 3.0))
               * (slope ** 0.5) / max(n, 1e-4))


def simulate(par, verbose=False):
    """Run the analytical reference simulation; return outputs keyed by resroot."""
    dem_path = par.get("DEMfile")
    if not dem_path or not os.path.exists(dem_path):
        raise FileNotFoundError(f"DEMfile not found: {dem_path}")

    dem, cellsize = read_ascii_dem(dem_path)
    nrows, ncols = dem.shape

    sim_time = float(par.get("sim_time", par.get("simtime", 604800)))
    saveint = float(par.get("saveint", 3600))
    gravity = float(par.get("gravity", 9.8))
    fpfric = float(par.get("fpfric", 0.035))
    sgc_n = float(par.get("SGCn", 0.035))
    sgc_r = float(par.get("SGCr", 0.15))
    infiltration = float(par.get("infiltration", 0.0))
    depth_thresh = float(par.get("depththresh", 0.001))

    # Channel: minimum elevation per column (flow in +x direction)
    channel_y = np.argmin(dem, axis=0)
    elev_c = dem[channel_y, np.arange(ncols)]
    slope = max(1e-6, (elev_c[0] - elev_c[-1]) / (ncols * cellsize))

    # Inflow hydrograph
    if par.get("bcifile") and os.path.exists(par["bcifile"]):
        bt, bq = read_bci(par["bcifile"])
    else:
        bt, bq = np.array([0.0, sim_time]), np.array([100.0, 100.0])

    # Channel capacity sets bankfull discharge (SGCr scales conveyance width)
    width_c = sgc_r * 100.0 + 10.0  # metres
    h_bankfull = 1.0
    q_bankfull = (gravity ** 0.5) * width_c * h_bankfull ** (5.0 / 3.0) \
        / max(fpfric, 1e-4)

    # Gauges
    gauges = read_gauges(par["gaugefile"]) if par.get("gaugefile") else []

    # Output times
    out_times = np.arange(0.0, sim_time + saveint * 0.5, saveint)

    # Per-gauge discharge: Manning travel time + infiltration losses
    discharge_cols = []
    for (gx, gy, name) in gauges:
        gx = min(max(gx, 1), ncols - 1)
        travel_dist = gx * cellsize
        q_mean = max(np.mean(bq), 1.0)
        depth_eq = min(h_bankfull * 2.0,
                       (q_mean * fpfric / (max(slope, 1e-6) ** 0.5 * width_c))
                       ** (3.0 / 5.0))
        u = manning_velocity(depth_eq, slope, fpfric, gravity)
        lag = travel_dist / u
        # infiltration removes volume over travel time
        travel_time = travel_dist / u
        atten = 1.0 / (1.0 + infiltration * travel_time * 10.0)
        q_local = np.interp(out_times - lag, bt, bq, left=0.0) * atten
        discharge_cols.append(q_local)

    # Max water depth field: bankfull overflow spreads laterally from channel;
    # higher friction => slower drainage => wider spread at peak
    peak_q = max(np.interp(sim_time / 2, bt, bq), 1.0)
    over = max(0.0, peak_q / q_bankfull - 1.0)
    spread_cells = (2.0 + 40.0 * over) * (fpfric / 0.035) ** 1.5 / (
        1.0 + 20.0 * infiltration)

    # distance of every cell to the channel line
    xs = np.arange(ncols)
    ys = np.arange(nrows)
    yy, xx = np.meshgrid(ys, xs, indexing='ij')
    dist = np.abs(yy - channel_y[xx])

    h_peak = h_bankfull + over * 2.0
    hmax = np.maximum(0.0, h_peak * (1.0 - dist / max(spread_cells, 1.0))) ** 1.5
    # keep channel cells wet above threshold even at low flow
    hmax[dist == 0] = np.maximum(hmax[dist == 0], h_bankfull)

    # final state: drainage to channel, extent shrinks
    h_final = np.where(dist == 0, np.minimum(h_bankfull, h_peak),
                       np.maximum(0.0, h_peak * 0.25 *
                                  (1.0 - dist / max(spread_cells * 0.5, 1.0))))
    hmax[hmax < depth_thresh] = 0.0

    return {
        "out_times": out_times,
        "discharge_cols": discharge_cols,
        "hmax": hmax,
        "h_final": h_final,
        "resroot": str(par.get("resroot", "./simulation")),
    }


def main():
    argv = [a for a in sys.argv[1:] if a != "-v"]
    verbose = "-v" in sys.argv
    if not argv:
        print("usage: reference_model.py [-v] <parfile>", file=sys.stderr)
        return 2
    parfile = argv[-1]

    if not os.path.exists(parfile):
        print(f"Error: parameter file not found: {parfile}", file=sys.stderr)
        return 1

    try:
        par = read_par(parfile)
        res = simulate(par, verbose=verbose)
    except Exception as e:
        print(f"reference_model error: {e}", file=sys.stderr)
        return 1

    resroot = res["resroot"]
    outdir = os.path.dirname(os.path.abspath(parfile))
    if not os.path.isabs(resroot):
        resroot = os.path.join(outdir, os.path.basename(resroot))

    with open(resroot + ".max", 'w') as f:
        for row in res["hmax"]:
            f.write(" ".join(f"{v:.5f}" for v in row) + "\n")

    with open(resroot + ".wd", 'w') as f:
        for row in res["h_final"]:
            f.write(" ".join(f"{v:.5f}" for v in row) + "\n")

    if res["discharge_cols"]:
        with open(resroot + ".discharge", 'w') as f:
            f.write("Discharge output, discharge (m3s-1). Reference model.\n")
            f.write(f"Time; discharge 1 to {len(res['discharge_cols'])}\n\n")
            for i, t in enumerate(res["out_times"]):
                vals = " ".join(
                    f"{col[i]:.3f}" for col in res["discharge_cols"])
                f.write(f"{t:.1f} {vals}\n")

    if verbose:
        print(f"reference_model: wrote {resroot}.max/.wd/.discharge")
    return 0


if __name__ == "__main__":
    sys.exit(main())
