"""Tests of tools/replay_pic_region.py on small made-up plots, without a FLEKS run."""

import argparse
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


def triggers(**kind):
    with mock.patch.object(tool, "read_frame", return_value=frame(**kind)):
        return tool.triggers("plot", 4)[2:]


class TestReplayPicRegion(unittest.TestCase):
    def test_values(self):
        drift, anisotropy, kelvin = triggers(tensor=True)
        # The slope of By is 0, 1, 1, 1 at the nodes of the first block.
        speed = math.sqrt(P / RHO)
        expected = 0.75 / (4.0 * math.pi) / (RHO / MASS * speed)
        np.testing.assert_allclose(drift, expected, rtol=1e-12)
        np.testing.assert_allclose(anisotropy, math.sqrt(0.54), rtol=1e-12)
        kelvin_expected = MASS * (speed * U_NORM) ** 2 * tool.PROTON_MASS / tool.BOLTZMANN
        np.testing.assert_allclose(kelvin, kelvin_expected, rtol=1e-12)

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
