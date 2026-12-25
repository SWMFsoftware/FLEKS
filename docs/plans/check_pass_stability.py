#!/usr/bin/env python3
"""Stability of the passes for waves without a current (plan, Section 2.9).

In a uniform fluid a pass multiplies a wave by M = -i a - b, and a step with n
passes multiplies it by 2 (1 + M + ... + M^(n + 1)) - 1. This script samples
random waves, flows, grid ratios and dissipation switches in 1D, 2D and 3D and
prints the largest growth per step, the modulus of this factor minus 1. C is the
number of cells that the flow plus sound speed crosses per step.

    python3 docs/plans/check_pass_stability.py [number of samples]
"""

import sys
from multiprocessing import Pool

import numpy as np

COURANT = (0.5, 0.8, 1.0, 1.5, 1.8, 2.0)
PASSES = (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 14, 18)


def sample(dim, n, rng):
    """Transport a and, per direction, speed, switch and diffusion symbol, C = 1."""
    shape = (dim, n)
    some = lambda chance: rng.random(shape) < chance
    # Inverse cell sizes, relative to the smallest cell.
    inv = np.where(some(0.5), 1.0, rng.random(shape))
    inv /= inv.max(axis=0)
    # The flow and the sound speed share C = 1.
    flow = rng.random(shape) * some(0.7) * np.sign(rng.random(shape) - 0.5)
    size = np.abs(flow).sum(axis=0)
    part = np.where(size > 0.0, rng.choice([0.0, 0.5, 1.0], n) * rng.random(n), 0.0)
    flow *= part / np.where(size > 0.0, size, 1.0)
    sound = 1.0 - part
    switch = np.where(some(0.6), 1.0, rng.random(shape))
    switch *= np.where(rng.random(n) < 0.5, 1.0, rng.random(n))
    # Many of the worst waves alternate from cell to cell or are uniform.
    xi = np.where(some(0.35), np.pi * (rng.random(shape) < 0.5), 2 * np.pi * rng.random(shape))
    cos2 = np.cos(xi / 2) ** 2
    across = np.array([np.prod(np.delete(cos2, d, 0), axis=0) for d in range(dim)])
    grad = np.sin(xi) * across
    wave = sound * np.sqrt(((inv * grad) ** 2).sum(axis=0)) * rng.integers(-1, 2, n)
    a = 0.5 * ((flow * grad).sum(axis=0) + wave)
    return a, np.abs(flow) + sound * inv, switch, 1.0 - np.cos(xi) * across


def growth(n_pass, courant, data, use_limit):
    a, speed, switch, symbol = data
    f = switch * speed * courant
    # Largest b of all waves, see MomentFluid::limit_diffusion().
    top = 0.5 * (f.sum(axis=0) + f.max(axis=0))
    if use_limit:
        f = f * np.minimum(1.0, min(1.0, courant**-2) / np.maximum(top, 1e-300))
    m = -1j * courant * a - 0.5 * (f * symbol).sum(axis=0)
    total = np.ones_like(m)
    for _ in range(n_pass + 1):
        total = 1.0 + m * total
    return np.abs(2.0 * total - 1.0).max() - 1.0


def table(args):
    dim, n, use_limit = args
    data = sample(dim, n, np.random.default_rng(dim))
    lines = [f"{dim}D, " + ("with" if use_limit else "without") + " the limit on the diffusion"]
    lines.append("passes" + "".join(f"  C = {c:<4}" for c in COURANT))
    for n_pass in PASSES:
        row = [growth(n_pass, c, data, use_limit) for c in COURANT]
        cells = "".join(f"{v:10.1e}" if v > 1e-12 else "    stable" for v in row)
        lines.append(f"{n_pass:6d}{cells}")
    return "\n".join(lines)


if __name__ == "__main__":
    n_sample = int(sys.argv[1]) if len(sys.argv) > 1 else 400000
    jobs = [(dim, n_sample, use) for use in (True, False) for dim in (1, 2, 3)]
    with Pool(3) as pool:
        print("\n\n".join(pool.map(table, jobs, chunksize=1)))
