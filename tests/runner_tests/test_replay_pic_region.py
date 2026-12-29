"""Tests of tools/replay_pic_region.py on small made-up plots, without a FLEKS run."""

import argparse
import itertools
import math
import os
import sys
import unittest
from unittest import mock

import numpy as np

REPO_ROOT = os.path.dirname(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
)
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)

from tools import replay_pic_region as tool  # noqa: E402

RHO, P, MASS, U_NORM = 0.05, 0.002, 0.04, 1e5
TENSOR = dict(pXXS1=1.9 * P, pYYS1=0.1 * P, pZZS1=P, pXYS1=0.0, pXZS1=0.0, pYZS1=0.0)


def frame(scaling=1.0, only_electrons=False, tensor=False):
    """8 x 8 nodes with ions and electrons. By rises and falls along x."""
    x, y = np.meshgrid(np.arange(8.0), np.arange(8.0), indexing="ij")
    names = dict(Bx=0.0 * x, By=np.minimum(x, 8.0 - x), Bz=0.0 * x)
    names.update(rhoS1=RHO + 0.0 * x, pS1=P + 0.0 * x)
    if not only_electrons:
        names.update(rhoS0=1.0 + 0.0 * x, pS0=5.0 * P + 0.0 * x)
    if tensor:
        names.update({k: v + 0.0 * x for k, v in TENSOR.items()})
    charge = 1.0 / scaling
    return dict(
        fields={k: v.ravel(order="F") for k, v in names.items()},
        dims=(8, 8),
        coords=np.column_stack([x.ravel(order="F"), y.ravel(order="F")]),
        # PostIDL.exe adds the position of a cut.
        params=np.array([1.0, charge, MASS, -charge, U_NORM, 1e5, 0.0]),
        param_names=["mS0", "qS0", "mS1", "qS1", "cLight", "rPlanet", "cutz"],
        nStep=0,
        time=0.0,
    )


def drift_of_cells(b, dims, dx, n):
    """The drift of blocks of n cells for the components b of B at the nodes of a periodic
    grid, one cell and one face at a time. FLEKS calculates curl(B) at the cell centers
    from the mean differences between opposite faces."""
    active = [d for d in range(3) if dims[d] > 1]
    result = np.zeros([dims[d] // n if d in active else 1 for d in range(3)] + [3])

    def slope(component, cell, axis):
        if axis not in active:
            return 0.0
        total, others = 0.0, [d for d in active if d != axis]
        for shifts in itertools.product((0, 1), repeat=len(others)):
            low = list(cell)
            for d, shift in zip(others, shifts):
                low[d] = (low[d] + shift) % dims[d]
            high = list(low)
            high[axis] = (high[axis] + 1) % dims[axis]
            total += b[component][tuple(high)] - b[component][tuple(low)]
        return total / 2 ** len(others) / dx[axis]

    for cell in np.ndindex(*dims):
        block = tuple(c // n if d in active else 0 for d, c in enumerate(cell))
        for c in range(3):
            c1, c2 = (c + 1) % 3, (c + 2) % 3
            curl = slope(c2, cell, c1) - slope(c1, cell, c2)
            result[block + (c,)] += curl / n ** len(active)
    current = np.sqrt((result**2).sum(axis=-1)) / (4.0 * math.pi)
    return current / (RHO / MASS * math.sqrt(P / RHO))


def triggers(**kind):
    with mock.patch.object(tool, "read_frame", return_value=frame(**kind)):
        return tool.triggers("plot", 4)[2:]


class TestReplayPicRegion(unittest.TestCase):
    def test_values(self):
        drift, anisotropy, kelvin = triggers(tensor=True)
        # By rises by 1 per cell in the first blocks and falls by 1 in the others.
        speed = math.sqrt(P / RHO)
        expected = 1.0 / (4.0 * math.pi) / (RHO / MASS * speed)
        np.testing.assert_allclose(drift, expected, rtol=1e-12)
        np.testing.assert_allclose(anisotropy, math.sqrt(0.54), rtol=1e-12)
        kelvin_expected = MASS * (speed * U_NORM) ** 2 * tool.PROTON_MASS / tool.BOLTZMANN
        np.testing.assert_allclose(kelvin, kelvin_expected, rtol=1e-12)

    def test_drift_has_the_stencil_of_the_solver(self):
        """A field without any symmetry, in 2D and 3D, with different cell sizes."""
        random = np.random.default_rng(1)
        for dims, dx in (((8, 12), (0.5, 0.25)), ((8, 4, 12), (0.5, 0.25, 2.0))):
            with self.subTest(dims=dims):
                b = random.normal(size=(3, *dims))
                axes = [h * np.arange(m) for h, m in zip(dx, dims)]
                x = np.meshgrid(*axes, indexing="ij")
                fields = dict(zip(("Bx", "By", "Bz"), b))
                fields.update(rhoS1=np.full(dims, RHO), pS1=np.full(dims, P))
                plot = frame()
                plot.update(
                    fields={k: v.ravel(order="F") for k, v in fields.items()},
                    dims=dims,
                    coords=np.column_stack([a.ravel(order="F") for a in x]),
                )
                with mock.patch.object(tool, "read_frame", return_value=plot):
                    drift = tool.triggers("plot", 4)[2]
                full = dims + (1,) * (3 - len(dims))
                expected = drift_of_cells(
                    b.reshape(3, *full), full, dx + (1.0,) * (3 - len(dims)), 4
                )
                np.testing.assert_allclose(
                    drift.ravel(), expected.ravel(), rtol=1e-12
                )

    def test_moments_are_averages_over_the_cells(self):
        """The nodes on all sides of a block count, those on its corners least."""
        plot = frame(tensor=True)
        for node, share in (((2, 2), 1.0), ((0, 2), 0.5), ((0, 0), 0.25)):
            with self.subTest(node=node):
                rho = np.full((8, 8), RHO)
                rho[node] += RHO
                plot["fields"]["rhoS1"] = rho.ravel(order="F")
                with mock.patch.object(tool, "read_frame", return_value=plot):
                    kelvin = tool.triggers("plot", 4)[4]
                reference = triggers(tensor=True)[2]
                np.testing.assert_allclose(
                    reference[0, 0] / kelvin[0, 0], 1.0 + share / 16.0, rtol=1e-12
                )

    def test_other_plots_give_the_same_values(self):
        """The variables of the ions and #SCALINGFACTOR do not change the triggers."""
        reference = triggers()
        for kind in (dict(only_electrons=True), dict(scaling=10.0)):
            with self.subTest(**kind):
                for a, b in zip(triggers(**kind), reference):
                    np.testing.assert_allclose(a, b, rtol=1e-12)

    def test_anisotropy_needs_the_tensor(self):
        limits = dict(nCellBlock=4, nBuffer=0, nHold=1, maxDrift=0.0, maxTe=0.0)
        arg = argparse.Namespace(**limits, maxAnisotropy=0.3)
        with mock.patch.object(tool, "read_frame", return_value=frame(tensor=True)):
            rows, _ = tool.replay(["plot"], arg)
        self.assertEqual(rows[0][3], 4)
        with mock.patch.object(tool, "read_frame", return_value=frame()):
            with self.assertRaisesRegex(SystemExit, "maxAnisotropy needs pXX"):
                tool.replay(["plot"], arg)
            arg.maxAnisotropy = 0.0
            _, values = tool.replay(["plot"], arg)
        self.assertTrue(np.isnan(values[0][1]).all())

    def test_missing_input(self):
        plot = frame()
        plot.update(params=np.array([]), param_names=[])
        with mock.patch.object(tool, "read_frame", return_value=plot):
            with self.assertRaisesRegex(SystemExit, "no masses and charges"):
                tool.triggers("plot", 4)
        plot = frame()
        del plot["fields"]["rhoS1"]
        with mock.patch.object(tool, "read_frame", return_value=plot):
            with self.assertRaisesRegex(SystemExit, "no variable rhos1"):
                tool.triggers("plot", 4)


if __name__ == "__main__":
    unittest.main()
