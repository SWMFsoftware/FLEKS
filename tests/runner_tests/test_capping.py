"""Unit and integration tests for --split-by-dim and safe in-memory slow-deck capping."""
import hashlib
import os
import subprocess
import sys
import tempfile
import unittest

REPO_ROOT = os.path.dirname(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
)
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)

from tests.scripts import build as build_mod  # noqa: E402
from tests.scripts import execute as ex  # noqa: E402
from tests.scripts import logs  # noqa: E402
from tests.scripts import selection as sel  # noqa: E402


class TestParamCappingPatcher(unittest.TestCase):
    def test_rewrites_stop_and_strips_plots_and_restart_only(self):
        deck = (
            "#DESCRIPTION\n"
            "Demo deck with comments\n\n"
            "#SAVELOG\n"
            "100                     dnSavePic\n"
            "10                      dnSavePT\n\n"
            "#SAVEPLOT\n"
            "2                       nPlot\n"
            "z=0 var real4 planet    plotString\n"
            "-1                      dn\n"
            "1.0                     dt\n\n"
            "#SAVEIDL\n"
            "1                       nPlot\n\n"
            "#SAVERESTART\n"
            "T                       doSaveRestart\n"
            "50                      dnSaveRestart\n"
            "-1.0                    dtSaveRestart\n\n"
            "#TIMESTEPPING\n"
            "T                       useFixedDt\n"
            "0.01                    dt\n\n"
            "#STOP\n"
            "-1                      MaxIter\n"
            "20.0                    TimeMax\n"
        )
        patched = ex.patch_param_for_cap(deck, 50)
        self.assertNotIn("#SAVEPLOT", patched)
        self.assertNotIn("#SAVEIDL", patched)
        self.assertNotIn("#SAVERESTART", patched)
        self.assertIn("#SAVELOG", patched)
        self.assertIn("100                     dnSavePic", patched)
        self.assertIn("#TIMESTEPPING", patched)
        self.assertIn("#STOP", patched)
        self.assertIn("50", patched.split("#STOP")[1])
        self.assertIn("20.0", patched.split("#STOP")[1])
        self.assertEqual(patched.count("#STOP"), 1)

    def test_absent_or_repeated_stop_handled(self):
        no_stop = "#SAVELOG\n10 dnSavePic\n10 dnSavePT\n"
        p1 = ex.patch_param_for_cap(no_stop, 50)
        self.assertEqual(p1.count("#STOP"), 1)
        self.assertIn("50", p1.split("#STOP")[1])

        dup_stop = (
            "#STOP\n-1 MaxIter\n10.0 TimeMax\n"
            "#STOP\n-1 MaxIter\n20.0 TimeMax\n"
        )
        p2 = ex.patch_param_for_cap(dup_stop, 50)
        self.assertEqual(p2.count("#STOP"), 1)

    def test_rejects_short_endpoints_multi_session_disabled_log_and_nonpositive_cap(self):
        short_deck = "#STOP\n20 MaxIter\n-1.0 TimeMax\n"
        with self.assertRaises(ValueError):
            ex.patch_param_for_cap(short_deck, 50)
        with self.assertRaises(ValueError):
            ex.patch_param_for_cap(short_deck, 20)

        multi_session = (
            "#STOP\n5 MaxIter\n-1.0 TimeMax\n"
            "#RUN\n"
            "#STOP\n100 MaxIter\n-1.0 TimeMax\n"
        )
        with self.assertRaises(ValueError):
            ex.patch_param_for_cap(multi_session, 50)

        disabled_log = (
            "#SAVELOG\n-1 dnSavePic\n-1 dnSavePT\n"
            "#STOP\n-1 MaxIter\n10.0 TimeMax\n"
        )
        with self.assertRaises(ValueError):
            ex.patch_param_for_cap(disabled_log, 50)

        for bad_n in (0, -5, True):
            with self.assertRaises(ValueError):
                ex.patch_param_for_cap("#STOP\n-1 MaxIter\n10.0 TimeMax\n", bad_n)

    def test_rejects_cap_exceeding_fixed_dt_timemax_and_preserves_timemax(self):
        cat = sel.load_catalog("tests")
        c = [x for x in cat["whistler"].cases if x.variant == "rk4"][0]
        with open(c.param_file, "r") as f:
            txt = f.read()
        # whistler.rk4 has dt=0.02, TimeMax=24.0 -> 1200 steps.
        with self.assertRaises(ValueError):
            ex.patch_param_for_cap(txt, 1201)
        with self.assertRaises(ValueError):
            ex.patch_param_for_cap(txt, 1200)
        patched = ex.patch_param_for_cap(txt, 50)
        self.assertIn("24.0", patched.split("#STOP")[1])

    def test_source_file_on_disk_remains_byte_identical(self):
        cat = sel.load_catalog("tests")
        c = [x for x in cat["reconnection"].cases if x.variant == "forcefree_hybrid"][0]
        with open(c.param_file, "rb") as f:
            before = f.read()
        patched = ex.patch_param_for_cap(before.decode("utf-8"), 50)
        with open(c.param_file, "rb") as f:
            after = f.read()
        self.assertEqual(before, after)
        self.assertNotEqual(before.decode("utf-8"), patched)


class TestSplitByDimAndSuiteInvariants(unittest.TestCase):
    def test_regression_union_and_intersection_invariants(self):
        cat = sel.load_catalog("tests")
        non_bench = {
            c.case_id
            for fam in cat.values()
            for c in fam.cases
            if not c.benchmark
        }
        smoke = {
            c.case_id
            for fam in cat.values()
            for c in fam.cases
            if c.smoke_3d
        }
        p2 = sel.select_cases(cat, suite="regression", dim=2)
        p3 = sel.select_cases(cat, suite="regression", dim=3)
        ids2 = {c.case_id for c, _ in p2}
        ids3 = {c.case_id for c, _ in p3}
        self.assertEqual(ids2 | ids3, non_bench)
        self.assertEqual(ids2 & ids3, smoke)
        self.assertGreater(len(smoke), 0)

    def test_cap_flag_rejected_with_full_suites(self):
        cat = sel.load_catalog("tests")
        for full_suite in ("verification", "benchmark", "all"):
            with self.assertRaises(sel.CatalogError):
                sel.select_cases(cat, suite=full_suite, max_slow_steps=50)

    def test_max_slow_steps_overrides_default_and_per_case(self):
        cat = sel.load_catalog("tests")
        p_def = sel.select_cases(cat, suite="regression", dim=2)
        p_ov = sel.select_cases(cat, suite="regression", dim=2, max_slow_steps=25)
        capped_def = {c.case_id: cap for c, cap in p_def if cap is not None}
        capped_ov = {c.case_id: cap for c, cap in p_ov if cap is not None}
        self.assertGreater(len(capped_def), 0)
        self.assertEqual(set(capped_def.keys()), set(capped_ov.keys()))
        self.assertTrue(all(v == 25 for v in capped_ov.values()))


class TestLiveCappedForcefreeHybrid(unittest.TestCase):
    @unittest.skipUnless(
        os.path.isfile(os.path.join(REPO_ROOT, "bin", "FLEKS.exe")),
        "bin/FLEKS.exe not built",
    )
    def test_forcefree_hybrid_capped_at_step_50_despite_savelog_100(self):
        cat = sel.load_catalog("tests")
        c = [x for x in cat["reconnection"].cases if x.variant == "forcefree_hybrid"][0]
        with open(c.param_file, "r") as f:
            orig = f.read()
        patched = ex.patch_param_for_cap(orig, 50)
        with tempfile.TemporaryDirectory() as tmp:
            stdout, rc = ex._run_fleks_only(
                c.test_dir, nprocs=2, param_text=patched, run_dir=tmp
            )
            self.assertEqual(rc, 0)
            cyc, t_si = logs.parse_final_state(stdout)
            self.assertEqual(cyc, 50)
            _, _, cols, rmap = logs.capture_final_log(
                tmp, "pic", expected_cycle=50, expected_time=t_si
            )
            self.assertEqual(logs.parse_exact_int(rmap["nStep"], "nStep"), 50)

            # Independent parity verification passes on exact captured streams
            active_dim = build_mod.configured_amrex_dim() or 3
            ok, msg = ex.verify_capped_candidate(
                c, 50, 2, orig, {"pic": ("", "", cols, rmap)}, dim=active_dim
            )
            self.assertTrue(ok, msg)

            # Perturbed candidate is rejected by verify_capped_candidate
            bad_map = dict(rmap)
            bad_map["Etot"] = f"{float(rmap['Etot']) * 1.5:.15e}"
            ok_bad, msg_bad = ex.verify_capped_candidate(
                c, 50, 2, orig, {"pic": ("", "", cols, bad_map)}, dim=active_dim
            )
            self.assertFalse(ok_bad)
            self.assertIn("diverged", msg_bad)


if __name__ == "__main__":
    unittest.main()
