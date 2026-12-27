#!/usr/bin/env python3
"""Replay the triggers of #DYNAMICREGION on the plots of a finished run.

Shows which part of the grid would have been PIC, so the thresholds can be chosen
before a long run. The options have the names of the parameters in PARAM.in:

    python3 tools/replay_pic_region.py PC/plots/z=0*.out --maxDrift 0.3 --maxTe 12000

The run can be full PIC, fluids, or a mix. The plots need every node of a periodic 2D
or 3D grid in PIC units, for example "z=0 fluid real8 pic" of a 2D run, with the
variables rho and p (pXX ... pYZ for the anisotropy) of the electrons, Bx, By, Bz.

A replay is an estimate. Outside the region a real run has fluids, whose electrons heat
and drift differently, and the plots are less frequent than the checks in FLEKS.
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


def block_mean(a, n):
    """Mean over blocks of n nodes in every direction with more than one node."""
    for axis, size in enumerate(a.shape):
        if size == 1:
            continue
        if size % n:
            raise SystemExit(f"{size} nodes are not a multiple of nCellBlock = {n}")
        shape = a.shape[:axis] + (size // n, n) + a.shape[axis + 1 :]
        a = a.reshape(shape).mean(axis + 1)
    return a


def electrons(params, names):
    """Index, mass and charge of the species with the largest charge per mass. The
    parameters of a plot are the mass and charge of every species, uNormSI and
    lNormSI."""
    n = sum(name.startswith("rhos") for name in names)
    if len(params) < 2 * n + 1 or n == 0:
        raise SystemExit("The plot has no density or no masses of the species")
    mass, charge = params[0 : 2 * n : 2], params[1 : 2 * n : 2]
    s = int(np.argmax(np.abs(charge / mass)))
    return s, mass[s], charge[s], params[2 * n]


def triggers(path, n):
    """Step, time, and drift, anisotropy and temperature [K] of every block."""
    frame = read_frame(path)
    fields = {k.lower(): v for k, v in frame["fields"].items()}
    dims = frame["dims"]
    s, mass, charge, u_norm = electrons(frame["params"], fields)

    def field(name):
        if name not in fields:
            raise SystemExit(f"{path} has no variable {name}")
        return fields[name].reshape(dims, order="F")

    # curl(B) with centered differences
    step = [np.ptp(c) / max(m - 1, 1) for c, m in zip(frame["coords"].T, dims)]

    def diff(name, axis):
        if axis >= len(dims) or dims[axis] == 1:
            return 0.0
        b = field(name)
        return (np.roll(b, -1, axis) - np.roll(b, 1, axis)) / (2.0 * step[axis])

    curl = (
        diff("bz", 1) - diff("by", 2),
        diff("bx", 2) - diff("bz", 0),
        diff("by", 0) - diff("bx", 1),
    )
    curl2 = sum(block_mean(c, n) ** 2 for c in curl if np.ndim(c))
    rho = block_mean(field(f"rhos{s}"), n)
    has_tensor = all(f"p{c}s{s}" in fields for c in TENSOR)
    if has_tensor:
        p = [block_mean(field(f"p{c}s{s}"), n) for c in TENSOR]
        mean = sum(p[:3]) / 3.0
        norm2 = sum((a - mean) ** 2 for a in p[:3]) + 2.0 * sum(a**2 for a in p[3:])
        anisotropy = np.sqrt(norm2 / 3.0) / mean
    else:
        mean = block_mean(field(f"ps{s}"), n)
        anisotropy = np.zeros_like(mean)
    current = np.sqrt(curl2) / (4.0 * math.pi)
    drift = current / (abs(charge) / mass * np.sqrt(rho * mean))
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

    print("Median / 99% / largest value of the blocks, and blocks where a trigger fires")
    print(f"{'step':>8} {'time':>10} {'drift':>20} {'anisotropy':>20} {'Te [K]':>26}", end="")
    print("   drift   aniso     hot   region")
    for (step, time, *fired, share), value in zip(rows, values):
        cells = [
            f"{'/'.join(f'{v:.2f}' for v in value[0]):>20}",
            f"{'/'.join(f'{v:.2f}' for v in value[1]):>20}",
            f"{'/'.join(f'{v:.3g}' for v in value[2]):>26}",
        ]
        print(f"{step:8d} {time:10.4g}", *cells, *(f"{n:7d}" for n in fired), end="")
        print(f" {100.0 * share:7.1f}%")
    print(f"Mean share of the region: {100.0 * np.mean([r[-1] for r in rows]):.1f}%")


if __name__ == "__main__":
    main()
