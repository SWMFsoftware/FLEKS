#!/usr/bin/env python3
"""Replay the triggers of #DYNAMICREGION on the plots of a finished run.

Shows which part of the grid would have been PIC, so the thresholds can be chosen
before a long run. The options have the names of the parameters in PARAM.in:

    python3 tools/replay_pic_region.py PC/plots/z=0*.out --maxDrift 0.3 --maxTe 12000

The run can be full PIC, fluids, or a mix. The plots need every node of a periodic 2D
or 3D grid in PIC units, for example "z=0 fluid real8 pic" of a 2D run, with the
variables rho and p (pXX ... pYZ for the anisotropy) of the electrons, Bx, By, Bz. The
other species can be missing.

A replay is an estimate. Outside the region a real run has fluids, whose electrons heat
and drift differently, and the plots are less frequent than the checks in FLEKS. The
density and pressure of a plot are averages at the nodes, which are smoother than the values
of the cells.
"""

import argparse
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from extract_probes import read_frame  # noqa: E402

PROTON_MASS = 1.67262192e-27  # kg
BOLTZMANN = 1.380649e-23  # J/K
TENSOR = ("xx", "yy", "zz", "xy", "xz", "yz")


def corner_mean(a, skip=None):
    """Mean over the corners of every cell of a periodic grid, but not along the axis
    skip. The first corner of a cell has the index of the cell."""
    for axis, size in enumerate(a.shape):
        if size > 1 and axis != skip:
            a = 0.5 * (a + np.roll(a, -1, axis))
    return a


def block_mean(a, n):
    """Mean over blocks of n cells in every direction with more than one cell."""
    for axis, size in enumerate(a.shape):
        if size == 1:
            continue
        if size % n:
            raise SystemExit(f"{size} cells are not a multiple of nCellBlock = {n}")
        shape = a.shape[:axis] + (size // n, n) + a.shape[axis + 1 :]
        a = a.reshape(shape).mean(axis + 1)
    return a


def electrons(frame):
    """Index and mass of the species with the largest charge per mass, and uNormSI. A plot
    has the masses mS0, mS1, ... and charges qS0, qS1, ... of all species as parameters,
    also of those without variables. cLight is uNormSI."""
    params = dict(zip((k.lower() for k in frame["param_names"]), frame["params"]))
    try:
        u_norm = params["clight"]
        qom = []
        while f"ms{len(qom)}" in params:
            s = len(qom)
            qom.append(abs(params[f"qs{s}"] / params[f"ms{s}"]))
        s = int(np.argmax(qom))
    except (KeyError, ValueError):
        raise SystemExit("The plot has no masses and charges of the species") from None
    return s, params[f"ms{s}"], u_norm


def triggers(path, n):
    """Step, time, and drift, anisotropy and temperature [K] of every block. The
    anisotropy is NaN if the plot does not have the pressure tensor."""
    frame = read_frame(path)
    fields = {k.lower(): v for k, v in frame["fields"].items()}
    dims = frame["dims"]
    s, mass, u_norm = electrons(frame)

    def field(name):
        if name not in fields:
            raise SystemExit(f"{path} has no variable {name}")
        return fields[name].reshape(dims, order="F")

    def mean_of(name):
        return block_mean(corner_mean(field(name)), n)

    # curl(B) at the cell centers, from the differences between opposite faces as in FLEKS
    step = [np.ptp(c) / max(m - 1, 1) for c, m in zip(frame["coords"].T, dims)]

    def diff(name, axis):
        if axis >= len(dims) or dims[axis] == 1:
            return 0.0
        b = corner_mean(field(name), skip=axis)
        return (np.roll(b, -1, axis) - b) / step[axis]

    curl = (
        diff("bz", 1) - diff("by", 2),
        diff("bx", 2) - diff("bz", 0),
        diff("by", 0) - diff("bx", 1),
    )
    curl2 = sum(block_mean(c, n) ** 2 for c in curl if np.ndim(c))
    rho = mean_of(f"rhos{s}")
    has_tensor = all(f"p{c}s{s}" in fields for c in TENSOR)
    if has_tensor:
        p = [mean_of(f"p{c}s{s}") for c in TENSOR]
        mean = sum(p[:3]) / 3.0
        norm2 = sum((a - mean) ** 2 for a in p[:3]) + 2.0 * sum(a**2 for a in p[3:])
        anisotropy = np.sqrt(norm2 / 3.0) / mean
    else:
        mean = mean_of(f"ps{s}")
        anisotropy = np.full_like(mean, math.nan)
    current = np.sqrt(curl2) / (4.0 * math.pi)
    # FLEKS uses the charge -1 for the electrons. The one in the plot is divided by the
    # factor of #SCALINGFACTOR.
    drift = current * mass / np.sqrt(rho * mean)
    kelvin = mean / rho * mass * u_norm**2 * PROTON_MASS / BOLTZMANN
    return frame["nStep"], frame["time"], drift, anisotropy, kelvin


def add_buffer(blocks, n):
    """Add n blocks on every side of a periodic grid."""
    for axis in range(blocks.ndim):
        blocks = np.any([np.roll(blocks, i, axis) for i in range(-n, n + 1)], axis=0)
    return blocks


def replay(paths, arg):
    """Rows of step, time, blocks where each trigger fires, and share of the region,
    and the values of the triggers."""
    rows, values, needed = [], [], None
    frames = sorted((triggers(p, arg.nCellBlock) for p in paths), key=lambda f: f[0])
    for step, time, *value in frames:
        if arg.maxAnisotropy > 0 and np.isnan(value[1]).any():
            raise SystemExit(
                "--maxAnisotropy needs pXX, pYY, pZZ, pXY, pXZ and pYZ of the electrons in "
                "every plot"
            )
        limits = (arg.maxDrift, arg.maxAnisotropy, arg.maxTe)
        fired = [v > m if m > 0 else np.zeros_like(v, bool) for v, m in zip(value, limits)]
        region = add_buffer(np.any(fired, axis=0), arg.nBuffer)
        if needed is None:
            needed = np.full(region.shape, -math.inf)
        needed[region] = step
        region |= step - needed < arg.nHold
        rows.append((step, time, *(int(f.sum()) for f in fired), region.mean()))
        values.append([np.percentile(v, (50, 99, 100)) for v in value])
    return rows, values


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("plots", nargs="+", help="plot files (.out)")
    parser.add_argument("--nCellBlock", type=int, default=4)
    parser.add_argument("--nBuffer", type=int, default=1, help="blocks")
    parser.add_argument("--nHold", type=int, default=100, help="steps")
    parser.add_argument("--maxDrift", type=float, default=0.3)
    parser.add_argument("--maxAnisotropy", type=float, default=0.0)
    parser.add_argument("--maxTe", type=float, default=0.0, help="K")
    arg = parser.parse_args()
    rows, values = replay(arg.plots, arg)

    def text(value, form):
        """Three percentiles, or - if the plot does not have the variables."""
        return "-" if np.isnan(value).any() else "/".join(format(v, form) for v in value)

    print("Median / 99% / largest value of the blocks, and blocks where a trigger fires")
    print(f"{'step':>8} {'time':>10} {'drift':>20} {'anisotropy':>20} {'Te [K]':>26}", end="")
    print("   drift   aniso     hot   region")
    for (step, time, *fired, share), value in zip(rows, values):
        cells = [
            f"{text(value[0], '.2f'):>20}",
            f"{text(value[1], '.2f'):>20}",
            f"{text(value[2], '.3g'):>26}",
        ]
        print(f"{step:8d} {time:10.4g}", *cells, *(f"{n:7d}" for n in fired), end="")
        print(f" {100.0 * share:7.1f}%")
    print(f"Mean share of the region: {100.0 * np.mean([r[-1] for r in rows]):.1f}%")


if __name__ == "__main__":
    main()
