"""Unit tests for two-line .ref storage, strict capture, and numerical comparison."""
import math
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

from tests.scripts import execute as ex  # noqa: E402
from tests.scripts import logs  # noqa: E402
from tests.scripts import selection as sel  # noqa: E402

FLEKS_EXE = os.path.join(REPO_ROOT, "bin", "FLEKS.exe")


def _make_case(**overrides):
    defaults = dict(
        family="demo",
        variant="full",
        group="basic",
        test_dir="/tmp/demo",
        param_file="/tmp/demo/PARAM.in",
        display_name="DEMO",
        base_name="demo",
        supported_dims=(3,),
        dim_home=3,
        slow=False,
        max_steps=50,
        cap_eligible=False,
        streams=("pic",),
    )
    defaults.update(overrides)
    return sel.CaseSpec(**defaults)


class TestRefPathResolution(unittest.TestCase):
    def test_single_and_multi_build_and_dotted_variants(self):
        # Single build, full length, PIC only
        c1 = _make_case(variant="full", supported_dims=(3,))
        self.assertEqual(
            logs.resolve_ref_targets(c1, 3),
            [("pic", "reference/full.ref")],
        )

        # Named dotted variant, single build
        c2 = _make_case(variant="hybrid.particles", supported_dims=(2,))
        self.assertEqual(
            logs.resolve_ref_targets(c2, 2),
            [("pic", "reference/hybrid.particles.ref")],
        )

        # Two builds -> append .2d / .3d
        c3 = _make_case(variant="rk4", supported_dims=(2, 3))
        self.assertEqual(
            logs.resolve_ref_targets(c3, 2),
            [("pic", "reference/rk4.2d.ref")],
        )
        self.assertEqual(
            logs.resolve_ref_targets(c3, 3),
            [("pic", "reference/rk4.3d.ref")],
        )

        # Capped and full counterparts of a cap-eligible slow variant
        c4 = _make_case(
            variant="rk4", supported_dims=(2, 3), slow=True, cap_eligible=True
        )
        self.assertEqual(
            logs.resolve_ref_targets(c4, 2, cap_steps=50),
            [("pic", "reference/rk4.2d.cap_50.ref")],
        )
        self.assertEqual(
            logs.resolve_ref_targets(c4, 2, cap_steps=None),
            [("pic", "reference/rk4.2d.full.ref")],
        )

        # PT-only and combined PIC+PT
        c5 = _make_case(variant="vay", supported_dims=(3,), streams=("pt",))
        self.assertEqual(
            logs.resolve_ref_targets(c5, 3),
            [("pt", "reference/vay.pt.ref")],
        )
        c6 = _make_case(variant="full", supported_dims=(3,), streams=("pic", "pt"))
        self.assertEqual(
            logs.resolve_ref_targets(c6, 3),
            [("pic", "reference/full.pic.ref"), ("pt", "reference/full.pt.ref")],
        )

    def test_single_case_vs_full_suite_invariance(self):
        cat = sel.load_catalog("tests")
        plan_all = sel.select_cases(cat, suite="all", dim=3)
        plan_one = sel.select_cases(cat, selected_tests=["whistler.rk4"], dim=3)
        c_all = [c for c, _ in plan_all if c.case_id == "whistler.rk4"][0]
        c_one = plan_one[0][0]
        self.assertEqual(
            logs.resolve_ref_targets(c_all, 3),
            logs.resolve_ref_targets(c_one, 3),
        )


class TestNegativeFixturesAndStrictParsing(unittest.TestCase):
    def test_reject_malformed_ref_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            # Missing trailing newline
            p = os.path.join(tmp, "a.ref")
            with open(p, "w") as f:
                f.write("time nStep Etot\n0.5 10 1.0")
            with self.assertRaises(logs.RefError):
                logs.parse_ref_file(p)

            # Extra lines (3 lines)
            with open(p, "w") as f:
                f.write("time nStep Etot\n0.1 1 1.0\n0.5 10 1.0\n")
            with self.assertRaises(logs.RefError):
                logs.parse_ref_file(p)

            # Duplicate column names
            with open(p, "w") as f:
                f.write("time nStep Etot Etot\n0.5 10 1.0 1.0\n")
            with self.assertRaises(logs.RefError):
                logs.parse_ref_file(p)

            # Unequal header and row widths
            with open(p, "w") as f:
                f.write("time nStep Etot Ee\n0.5 10 1.0\n")
            with self.assertRaises(logs.RefError):
                logs.parse_ref_file(p)

            # Non-finite value
            with open(p, "w") as f:
                f.write("time nStep Etot\n0.5 10 NaN\n")
            with self.assertRaises(logs.RefError):
                logs.parse_ref_file(p)

            # Non-integral count
            with open(p, "w") as f:
                f.write("time nStep nParticles\n0.5 10 128.5\n")
            with self.assertRaises(logs.RefError):
                logs.parse_ref_file(p)

            # Integral scientific notation IS accepted
            with open(p, "w") as f:
                f.write("time nStep nParticles\n5.0e-1 10 1.280000000000000e+02\n")
            _, _, cols, rmap = logs.parse_ref_file(p)
            self.assertEqual(logs.parse_exact_int(rmap["nParticles"], "nParticles"), 128)

    def test_capture_numeric_segment_order_and_stale_rejection(self):
        with tempfile.TemporaryDirectory() as tmp:
            plots = os.path.join(tmp, "PC", "plots")
            os.makedirs(plots)
            # Numeric cycle 100 > cycle 20 even though "20" > "100" lexicographically
            seg20 = os.path.join(plots, "log_pic_n20.log")
            seg100 = os.path.join(plots, "log_pic_n100.log")
            with open(seg20, "w") as f:
                f.write("time\tnStep\tEtot\n0.2\t20\t1.0\n")
            with open(seg100, "w") as f:
                f.write("time\tnStep\tEtot\n1.0\t100\t2.0\n")

            _, _, _, rmap = logs.capture_final_log(
                tmp, "pic", expected_cycle=100, expected_time=1.0
            )
            self.assertEqual(rmap["nStep"], "100")

            # Driver cycle mismatch fails
            with self.assertRaises(logs.RefError):
                logs.capture_final_log(tmp, "pic", expected_cycle=101, expected_time=1.0)

            # Reject stale pre-existing segments
            with self.assertRaises(logs.RefError):
                logs.capture_final_log(
                    tmp, "pic", pre_existing_files=[seg20, seg100]
                )


class TestScaledComparisonBounds(unittest.TestCase):
    def test_reordered_columns_allowed_and_missing_rejected(self):
        ref_cols = ["time", "nStep", "Etot", "Ee", "Eb"]
        ref_map = {"time": "0.5", "nStep": "10", "Etot": "1.0", "Ee": "0.2", "Eb": "0.8"}
        act_cols = ["nStep", "time", "Eb", "Etot", "Ee"]
        ok, _, _ = logs.compare_reference(
            "demo.full", 3, "full", "pic", ref_cols, ref_map, act_cols, dict(ref_map)
        )
        self.assertTrue(ok)

        bad_cols = ["time", "nStep", "Etot", "Ee"]
        ok2, msg2, _ = logs.compare_reference(
            "demo.full", 3, "full", "pic", ref_cols, ref_map, bad_cols,
            {k: ref_map[k] for k in bad_cols},
        )
        self.assertFalse(ok2)
        self.assertIn("column mismatch", msg2)

    def test_opposite_ee_eb_perturbation_still_fails(self):
        # Perturb Ee and Eb in opposite directions so Etot is preserved
        cols = ["time", "nStep", "Etot", "Ee", "Eb", "Epart"]
        ref = {"time": "0.5", "nStep": "10", "Etot": "10.0", "Ee": "1.0", "Eb": "4.0", "Epart": "5.0"}
        act = dict(ref)
        act["Ee"] = f"{1.0 + 2e-6:.15e}"
        act["Eb"] = f"{4.0 - 2e-6:.15e}"
        ok, msg, _ = logs.compare_reference(
            "demo.full", 3, "full", "pic", cols, ref, cols, act
        )
        self.assertFalse(ok)
        self.assertIn("col=Ee", msg)

    def test_energy_scale_floor_tiny_wave_on_large_background(self):
        # Etot = 1e6 -> energy scale_floor = 1e-12 * 1e6 = 1e-6
        # Ee = 0.0 -> limit = max(1e-12, 1e-6) + 0 = 1e-6
        cols = ["time", "nStep", "Etot", "Ee"]
        ref = {"time": "1.0", "nStep": "50", "Etot": "1.0e6", "Ee": "0.0"}

        act_below = dict(ref, Ee="0.99e-6")
        ok_b, _, _ = logs.compare_reference("w.full", 3, "full", "pic", cols, ref, cols, act_below)
        self.assertTrue(ok_b)

        act_at = dict(ref, Ee="1.0e-6")
        ok_at, _, _ = logs.compare_reference("w.full", 3, "full", "pic", cols, ref, cols, act_at)
        self.assertTrue(ok_at)

        act_above = dict(ref, Ee="1.01e-6")
        ok_a, msg_a, _ = logs.compare_reference("w.full", 3, "full", "pic", cols, ref, cols, act_above)
        self.assertFalse(ok_a)
        self.assertIn("col=Ee", msg_a)

    def test_body_charge_cancellation_floor(self):
        # qBodyS0 = +10, qBodyS1 = -10 -> qBodyAbsorb = 0, floor = 1e-8 * 20 = 2e-7
        cols = ["time", "nStep", "qBodyAbsorb", "qBodyS0", "qBodyS1"]
        ref = {"time": "1.0", "nStep": "10", "qBodyAbsorb": "0.0", "qBodyS0": "10.0", "qBodyS1": "-10.0"}

        ok_b, _, _ = logs.compare_reference(
            "body.c", 2, "full", "pic", cols, ref, cols, dict(ref, qBodyAbsorb="1.9e-7")
        )
        self.assertTrue(ok_b)

        ok_a, msg_a, _ = logs.compare_reference(
            "body.c", 2, "full", "pic", cols, ref, cols, dict(ref, qBodyAbsorb="2.1e-7")
        )
        self.assertFalse(ok_a)
        self.assertIn("qBodyAbsorb", msg_a)

    def test_pt_momentum_cancellation_floor(self):
        # mass_0 = 2.0, energy_0 = 4.0 -> floor = 1e-8 * sqrt(2*8) = 4e-8
        cols = ["time", "nStep", "mass_0", "moment_x_0", "energy_0"]
        ref = {"time": "1.0", "nStep": "10", "mass_0": "2.0", "moment_x_0": "0.0", "energy_0": "4.0"}

        ok_b, _, _ = logs.compare_reference(
            "pt.v", 3, "full", "pt", cols, ref, cols, dict(ref, moment_x_0="3.9e-8")
        )
        self.assertTrue(ok_b)

        ok_a, msg_a, _ = logs.compare_reference(
            "pt.v", 3, "full", "pt", cols, ref, cols, dict(ref, moment_x_0="4.1e-8")
        )
        self.assertFalse(ok_a)
        self.assertIn("moment_x_0", msg_a)

    def test_one_particle_loss_fails_by_default_and_nstep_never_relaxed(self):
        cols = ["time", "nStep", "nParticles", "nPart0"]
        ref = {"time": "0.5", "nStep": "50", "nParticles": "128", "nPart0": "128"}
        act = dict(ref, nParticles="127", nPart0="127")

        ok_default, msg_def, _ = logs.compare_reference(
            "demo.full", 3, "full", "pic", cols, ref, cols, act
        )
        self.assertFalse(ok_default)
        self.assertIn("nParticles", msg_def)

        # With count_atol=1, 1-particle loss passes
        ok_ov, _, _ = logs.compare_reference(
            "demo.full", 3, "full", "pic", cols, ref, cols, act, count_atol=1
        )
        self.assertTrue(ok_ov)

        # nStep mismatch NEVER passes even with count_atol=10
        act_step = dict(ref, nStep="49")
        ok_step, msg_step, _ = logs.compare_reference(
            "demo.full", 3, "full", "pic", cols, ref, cols, act_step, count_atol=10
        )
        self.assertFalse(ok_step)
        self.assertIn("nStep", msg_step)

    def test_col_atol_scopes_absolute_tolerance_to_named_column(self):
        cols = ["time", "nStep", "Etot", "Ee", "Epart1", "qBodyAbsorb", "qBodyS0", "qBodyS1"]
        ref = {
            "time": "1.0",
            "nStep": "10",
            "Etot": "3.71e-3",
            "Ee": "8.05e-6",
            "Epart1": "1.63e-3",
            "qBodyAbsorb": "1.40e-3",
            "qBodyS0": "8.87e-2",
            "qBodyS1": "-8.73e-2",
        }
        col_atol = {"qBodyAbsorb": 2e-3}

        # Drift inside qBodyAbsorb col_atol passes while energy columns stay exact
        ok_q, _, _ = logs.compare_reference(
            "bodyreservoir.dipole", 2, "full", "pic", cols, ref, cols,
            dict(ref, qBodyAbsorb="2.21e-3"), rtol=1e-1, col_atol=col_atol,
        )
        self.assertTrue(ok_q)

        # Zeroing Ee or Epart1 must still FAIL because col_atol only applies to qBodyAbsorb
        ok_ee, msg_ee, _ = logs.compare_reference(
            "bodyreservoir.dipole", 2, "full", "pic", cols, ref, cols,
            dict(ref, Ee="0.0"), rtol=1e-1, col_atol=col_atol,
        )
        self.assertFalse(ok_ee)
        self.assertIn("Ee", msg_ee)

        ok_ep, msg_ep, _ = logs.compare_reference(
            "bodyreservoir.dipole", 2, "full", "pic", cols, ref, cols,
            dict(ref, Epart1="0.0"), rtol=1e-1, col_atol=col_atol,
        )
        self.assertFalse(ok_ep)
        self.assertIn("Epart1", msg_ep)

        # nStep cannot be overridden via col_atol
        with self.assertRaises(logs.RefError):
            logs.compare_reference(
                "demo.full", 2, "full", "pic", cols, ref, cols, ref,
                col_atol={"nStep": 1},
            )

    def test_col_rtol_scopes_relative_tolerance_to_named_column(self):
        cols = ["time", "nStep", "Etot", "Ee", "Epart"]
        ref = {
            "time": "1.0",
            "nStep": "10",
            "Etot": "1.0e-3",
            "Ee": "1.0e-6",
            "Epart": "9.99e-4",
        }
        col_rtol = {"Ee": 0.25}

        # Drift inside Ee col_rtol passes while Etot/Epart remain tight under base rtol
        ok_ee, _, _ = logs.compare_reference(
            "langmuir.explicit_mag", 2, "full", "pic", cols, ref, cols,
            dict(ref, Ee="1.2e-6"), rtol=1e-3, col_rtol=col_rtol,
        )
        self.assertTrue(ok_ee)

        # Zeroing Ee must still FAIL under col_rtol (relative error is 1.0 > 0.25)
        ok_zero, msg_zero, _ = logs.compare_reference(
            "langmuir.explicit_mag", 2, "full", "pic", cols, ref, cols,
            dict(ref, Ee="0.0"), rtol=1e-3, col_rtol=col_rtol,
        )
        self.assertFalse(ok_zero)
        self.assertIn("Ee", msg_zero)

        # Drift on Epart beyond base rtol must still FAIL
        ok_ep, msg_ep, _ = logs.compare_reference(
            "langmuir.explicit_mag", 2, "full", "pic", cols, ref, cols,
            dict(ref, Epart="1.05e-3"), rtol=1e-3, col_rtol=col_rtol,
        )
        self.assertFalse(ok_ep)
        self.assertIn("Epart", msg_ep)

        # Invalid col_rtol specs raise RefError
        for bad in (
            {"nStep": 1},
            {"Ee": -0.1},
            {"Ee": True},
            {"Ee": float("nan")},
            0.1,
        ):
            with self.assertRaises(logs.RefError):
                logs.compare_reference(
                    "demo.full", 2, "full", "pic", cols, ref, cols, ref,
                    col_rtol=bad,
                )


class TestAtomicUpdateAndFlags(unittest.TestCase):
    def test_update_preserves_unrelated_refs_and_is_idempotent(self):
        with tempfile.TemporaryDirectory() as tmp:
            u1 = {
                "family_dir": tmp,
                "ref_rel_path": "reference/a.ref",
                "raw_header": "time\tnStep\tEtot",
                "raw_row": "0.5\t10\t1.0",
            }
            u2 = {
                "family_dir": tmp,
                "ref_rel_path": "reference/b.ref",
                "raw_header": "time\tnStep\tEtot",
                "raw_row": "1.0\t20\t2.0",
            }
            logs.write_references_atomic([u1])
            ref_a = os.path.join(tmp, "reference", "a.ref")
            ref_b = os.path.join(tmp, "reference", "b.ref")
            with open(ref_a, "rb") as f:
                first_bytes = f.read()
            logs.write_references_atomic([u2])
            # a.ref must be preserved when updating b.ref
            with open(ref_a, "rb") as f:
                self.assertEqual(f.read(), first_bytes)
            self.assertTrue(os.path.isfile(ref_b))

            # Repeated generation produces byte-identical output
            logs.write_references_atomic([u1])
            with open(ref_a, "rb") as f:
                self.assertEqual(f.read(), first_bytes)

    def test_cli_rejects_wrong_ranks_and_conflicting_flags(self):
        # --update-log-ref with -n 1 must fail
        r1 = subprocess.run(
            [sys.executable, "tests/validate_tests.py", "-n", "1", "--test=singlecell", "--update-log-ref"],
            cwd=REPO_ROOT, capture_output=True, text=True,
        )
        self.assertNotEqual(r1.returncode, 0)

        # --no-log-ref + --require-log-ref must fail
        r2 = subprocess.run(
            [sys.executable, "tests/validate_tests.py", "--test=singlecell", "--no-log-ref", "--require-log-ref"],
            cwd=REPO_ROOT, capture_output=True, text=True,
        )
        self.assertNotEqual(r2.returncode, 0)

        # --no-log-ref + --suite=regression (capped) must fail
        r3 = subprocess.run(
            [sys.executable, "tests/validate_tests.py", "--suite=regression", "--no-log-ref"],
            cwd=REPO_ROOT, capture_output=True, text=True,
        )
        self.assertNotEqual(r3.returncode, 0)

    def test_physics_only_full_requires_validator_and_capped_baseline(self):
        with tempfile.TemporaryDirectory() as tmp:
            c = _make_case(
                test_dir=tmp,
                slow=True,
                cap_eligible=True,
                physics_only_full=True,
                physics_only_reason="chaotic long run",
            )
            # Fails when no validator ran
            ok1, msg1 = ex._check_or_stage_references(
                c, 3, None, {}, validator_ran=False
            )
            self.assertFalse(ok1)
            self.assertIn("independent validator", msg1)

            # Fails when capped baseline is missing
            ok2, msg2 = ex._check_or_stage_references(
                c, 3, None, {}, validator_ran=True
            )
            self.assertFalse(ok2)
            self.assertIn("missing capped baseline", msg2)

    def test_strict_mode_fails_on_missing_dependency_and_zero_executed(self):
        from tests.scripts import report

        # Missing dependency in strict mode must fail (not skip) on both 2D and 3D builds
        with tempfile.TemporaryDirectory() as tmp:
            summary_path = os.path.join(tmp, "summary.md")
            r = subprocess.run(
                [
                    sys.executable, "-S", "tests/validate_tests.py",
                    "-n", "2", "--test", "langmuir.explicit_wall", "--require-log-ref",
                    "--summary-file", summary_path,
                ],
                cwd=REPO_ROOT,
                capture_output=True,
                text=True,
            )
        self.assertNotEqual(r.returncode, 0, r.stdout + r.stderr)
        combined = r.stdout + r.stderr
        self.assertNotIn("ALL STANDALONE FLEKS TESTS PASSED", combined)
        self.assertIn("numpy", combined)

        # Zero executed tests fails in strict mode even with only build_exclusion skips
        ok_zero, n_exec, unexp = report.summarize_outcome(
            [("BODY", "SKIPPED", "needs 2D", 0.0, "planetary", "build_exclusion")],
            strict=True,
        )
        self.assertFalse(ok_zero)
        self.assertEqual(n_exec, 0)
        self.assertEqual(unexp, [])

        # Expected build_exclusion skip alongside a passing test succeeds in strict mode
        ok_mix, n_exec2, unexp2 = report.summarize_outcome(
            [
                ("SINGLECELL", "PASSED", "Passed", 0.3, "basic"),
                ("BODY", "SKIPPED", "needs 2D", 0.0, "planetary", "build_exclusion"),
            ],
            strict=True,
        )
        self.assertTrue(ok_mix)
        self.assertEqual(n_exec2, 1)
        self.assertEqual(unexp2, [])

        # Unexpected skip (missing_dependency) fails in strict mode even with passing tests
        ok_unexp, _, unexp3 = report.summarize_outcome(
            [
                ("SINGLECELL", "PASSED", "Passed", 0.3, "basic"),
                ("AMR_DIVB", "SKIPPED", "needs numpy", 0.0, "amr", "missing_dependency"),
            ],
            strict=True,
        )
        self.assertFalse(ok_unexp)
        self.assertEqual(len(unexp3), 1)

    def test_check_catalog_rejects_missing_reference_directory(self):
        with tempfile.TemporaryDirectory() as tmp:
            fam_dir = os.path.join(tmp, "basic", "demo")
            os.makedirs(fam_dir)
            with open(os.path.join(fam_dir, "PARAM.in"), "w") as f:
                f.write("#NCELL\n4 nCellX\n4 nCellY\n1 nCellZ\n#STOP\n5 MaxIter\n-1 TimeMax\n")
            with open(os.path.join(fam_dir, "test.toml"), "w") as f:
                f.write('group = "basic"\n[cases.full]\ndescription = "demo"\n')
            errs = sel.check_catalog(tmp, require_refs=True)
            self.assertTrue(
                any("missing reference directory" in e for e in errs),
                f"Expected missing reference directory error, got: {errs}",
            )

    def test_write_references_atomic_rolls_back_on_mid_commit_failure(self):
        from unittest import mock

        with tempfile.TemporaryDirectory() as tmp:
            # Write initial valid state (a.ref + b.ref)
            u_a = {
                "family_dir": tmp,
                "ref_rel_path": "reference/a.ref",
                "raw_header": "time\tnStep\tEtot",
                "raw_row": "0.5\t10\t1.0",
            }
            u_b = {
                "family_dir": tmp,
                "ref_rel_path": "reference/b.ref",
                "raw_header": "time\tnStep\tEtot",
                "raw_row": "1.0\t20\t2.0",
            }
            logs.write_references_atomic([u_a, u_b])
            ref_a = os.path.join(tmp, "reference", "a.ref")
            ref_b = os.path.join(tmp, "reference", "b.ref")
            with open(ref_a, "rb") as f:
                orig_a = f.read()
            with open(ref_b, "rb") as f:
                orig_b = f.read()

            # Attempt update of both where 2nd os.replace (b.ref) raises OSError
            u_a_new = dict(u_a, raw_row="0.5\t10\t9.9")
            u_b_new = dict(u_b, raw_row="1.0\t20\t8.8")
            real_replace = os.replace
            calls = {"n": 0}

            def failing_replace(src, dst):
                calls["n"] += 1
                if calls["n"] == 2:
                    raise OSError("simulated disk interruption")
                return real_replace(src, dst)

            with mock.patch("os.replace", side_effect=failing_replace):
                with self.assertRaises(OSError):
                    logs.write_references_atomic([u_a_new, u_b_new])

            # Both a.ref and b.ref must be rolled back to original bytes
            with open(ref_a, "rb") as f:
                self.assertEqual(f.read(), orig_a)
            with open(ref_b, "rb") as f:
                self.assertEqual(f.read(), orig_b)

    def test_check_catalog_and_writer_reject_cross_variant_ref_collisions(self):
        with tempfile.TemporaryDirectory() as tmp:
            fam_dir = os.path.join(tmp, "waves", "sample")
            os.makedirs(fam_dir)
            for fn in ("PARAM.in.rk4", "PARAM.in.rk4.full"):
                with open(os.path.join(fam_dir, fn), "w") as f:
                    f.write("#NCELL\n4 nCellX\n4 nCellY\n4 nCellZ\n#STOP\n100 MaxIter\n-1 TimeMax\n")
            with open(os.path.join(fam_dir, "test.toml"), "w") as f:
                f.write(
                    'group = "waves"\n'
                    'dim = "3d"\n'
                    '[cases.rk4]\n'
                    'description = "slow rk4"\n'
                    'slow = true\n'
                    'max_steps = 50\n'
                    '[cases."rk4.full"]\n'
                    'description = "collides with rk4 full ref"\n'
                )
            errs = sel.check_catalog(tmp, require_refs=False)
            self.assertTrue(
                any("reference filename collision" in e and "rk4.full.ref" in e for e in errs),
                f"Expected collision error for rk4.full.ref, got: {errs}",
            )

            # Updating even a SINGLE colliding variant must be rejected before writing
            cat = sel.load_catalog(tmp)
            coll = sel.check_catalog_ref_collisions(cat, families={"sample"})
            self.assertTrue(
                any("rk4.full.ref" in e for e in coll),
                f"Expected single-family collision check error, got: {coll}",
            )

            ref_dir = os.path.join(fam_dir, "reference")
            os.makedirs(ref_dir, exist_ok=True)
            shared_ref = os.path.join(ref_dir, "rk4.full.ref")
            orig_bytes = b"time\tnStep\tEtot\n0.5\t10\t1.0\n"
            with open(shared_ref, "wb") as f:
                f.write(orig_bytes)

            u_single = {
                "family_dir": fam_dir,
                "ref_rel_path": "reference/rk4.full.ref",
                "raw_header": "time\tnStep\tEtot",
                "raw_row": "0.5\t10\t9.9",
            }
            with self.assertRaises(logs.RefError):
                logs.write_references_atomic([u_single])
            with open(shared_ref, "rb") as f:
                self.assertEqual(f.read(), orig_bytes)

            # write_references_atomic must also refuse duplicate destination paths
            plain_dir = os.path.join(tmp, "plain")
            os.makedirs(plain_dir)
            u1 = {
                "family_dir": plain_dir,
                "ref_rel_path": "reference/rk4.full.ref",
                "raw_header": "time\tnStep\tEtot",
                "raw_row": "0.5\t10\t1.0",
            }
            u2 = dict(u1, raw_row="0.5\t10\t2.0")
            with self.assertRaises(logs.RefError):
                logs.write_references_atomic([u1, u2])

    def test_strict_flag_fails_with_no_log_ref_on_missing_dependency(self):
        with tempfile.TemporaryDirectory() as tmp:
            summary_path = os.path.join(tmp, "summary.md")
            r = subprocess.run(
                [
                    sys.executable,
                    "-S",
                    "tests/validate_tests.py",
                    "--test=langmuir.explicit_wall",
                    "--omp-threads",
                    "4",
                    "--no-log-ref",
                    "--strict",
                    "--summary-file",
                    summary_path,
                ],
                cwd=REPO_ROOT,
                capture_output=True,
                text=True,
            )
        self.assertNotEqual(r.returncode, 0, r.stdout + r.stderr)
        combined = r.stdout + r.stderr
        self.assertIn("FAILED", combined)
        self.assertIn("numpy", combined)

    def test_max_slow_steps_rejected_with_update_and_optional_without_require(self):
        # --update-log-ref + --max-slow-steps must fail fast so no orphaned ref is written
        r = subprocess.run(
            [
                sys.executable,
                "tests/validate_tests.py",
                "-n", "2",
                "--suite", "regression",
                "--test=whistler.rk4",
                "--max-slow-steps", "25",
                "--update-log-ref",
            ],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
        )
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("--max-slow-steps", r.stdout + r.stderr)

        # Custom cap_steps != case.max_steps with missing cap_25.ref:
        # - passes when require_log_ref=False
        # - fails when require_log_ref=True
        with tempfile.TemporaryDirectory() as tmp:
            fam_dir = os.path.join(tmp, "waves", "demo")
            os.makedirs(fam_dir)
            with open(os.path.join(fam_dir, "PARAM.in"), "w") as f:
                f.write("#NCELL\n4 nCellX\n4 nCellY\n4 nCellZ\n#STOP\n100 MaxIter\n-1 TimeMax\n")
            with open(os.path.join(fam_dir, "test.toml"), "w") as f:
                f.write('group = "waves"\ndim = "3d"\n[cases.full]\ndescription = "d"\nslow = true\nmax_steps = 50\n')
            cat = sel.load_catalog(tmp)
            case = cat["demo"].cases[0]
            captured = {"pic": ("time\tnStep\tEtot", "0.5\t25\t1.0", ["time", "nStep", "Etot"], {"time": "0.5", "nStep": "25", "Etot": "1.0"})}
            ok_opt, _ = ex._check_or_stage_references(
                case, 3, 25, captured, require_log_ref=False, no_log_ref=False, update_log_ref=False
            )
            self.assertTrue(ok_opt)
            ok_req, msg_req = ex._check_or_stage_references(
                case, 3, 25, captured, require_log_ref=True, no_log_ref=False, update_log_ref=False
            )
            self.assertFalse(ok_req)
            self.assertIn("cap_25.ref", msg_req)

    @unittest.skipUnless(os.path.isfile(FLEKS_EXE), "bin/FLEKS.exe not built")
    def test_default_single_rank_skips_ref_comparison(self):
        # Default -n 1 local run should skip .ref comparison for uncapped cases,
        # even when mixed with a custom-capped case (--max-slow-steps).
        with tempfile.TemporaryDirectory() as tmp:
            summary_path = os.path.join(tmp, "summary.md")
            r = subprocess.run(
                [
                    sys.executable,
                    "tests/validate_tests.py",
                    "-n", "1",
                    "--test=singlecell,whistler.rk4",
                    "--max-slow-steps", "5",
                    "--summary-file", summary_path,
                ],
                cwd=REPO_ROOT,
                capture_output=True,
                text=True,
            )
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn("Skipping .ref log comparison for uncapped cases", r.stdout + r.stderr)


if __name__ == "__main__":
    unittest.main()
