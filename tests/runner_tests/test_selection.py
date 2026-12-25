"""Characterization tests for standalone test discovery, selection, and preflight.

Written before extracting tests/validate_tests.py into tests/scripts/ and
extended as the new catalogue and CLI options are added.
"""
import os
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

REPO_ROOT = os.path.dirname(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
)
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)

from tests import validate_tests as vt  # noqa: E402


class TestDiscoveryAndTokens(unittest.TestCase):
    def setUp(self):
        self._orig_cwd = os.getcwd()
        os.chdir(REPO_ROOT)

    def tearDown(self):
        os.chdir(self._orig_cwd)

    def test_discover_tests_count_and_exclusions(self):
        discovered = vt.discover_tests("tests")
        names = [name for _, name in discovered]
        # Compute expected families independently from tracked test.toml manifests
        expected = set()
        for root, dirs, files in os.walk("tests"):
            rel_parts = os.path.relpath(root, "tests").split(os.sep)
            if rel_parts[0] in {"performance", "run_test", "scripts", "runner_tests", "gpu", "__pycache__"}:
                dirs[:] = []
                continue
            if "test.toml" in files:
                expected.add(os.path.basename(root))
                dirs[:] = []
        self.assertGreater(len(expected), 0)
        self.assertEqual(set(names), expected)
        self.assertNotIn("performance", names)
        self.assertNotIn("run_test", names)
        self.assertNotIn("gpu", names)
        self.assertNotIn("scripts", names)
        self.assertNotIn("runner_tests", names)
        self.assertIn("singlecell", names)
        self.assertIn("particle_tracker", names)
        self.assertIn("reconnection", names)

    def test_bare_and_dotted_variant_tokens(self):
        # Verify bare PARAM.in maps to 'full' and dotted suffixes stay verbatim
        with tempfile.TemporaryDirectory() as tmp:
            for fname in ("PARAM.in", "PARAM.in.hybrid", "PARAM.in.hybrid.particles",
                          "PARAM.in.implicit.30s.waves"):
                with open(os.path.join(tmp, fname), "w") as f:
                    f.write("#STOP\n1 MaxIter\n-1 TimeMax\n")

            def _tok(path):
                suf = os.path.basename(path)[len("PARAM.in"):].lstrip(".")
                return suf or "full"

            pfs = sorted(os.listdir(tmp))
            tokens = [_tok(os.path.join(tmp, p)) for p in pfs]
            self.assertEqual(
                tokens,
                ["full", "hybrid", "hybrid.particles", "implicit.30s.waves"],
            )


class TestLegacyAliasesAndFilters(unittest.TestCase):
    def setUp(self):
        self._orig_cwd = os.getcwd()
        os.chdir(REPO_ROOT)

    def tearDown(self):
        os.chdir(self._orig_cwd)

    def _run_selected_variants(self, test_dir, name, variant_filter=None,
                               include_expensive=False):
        from tests.scripts import selection as sel

        catalog = sel.load_catalog("tests")
        selector = f"{name}.{variant_filter}" if variant_filter else name
        plan = sel.select_cases(
            catalog,
            suite="default",
            selected_tests=[selector],
            include_expensive=include_expensive,
        )
        seen = [(case.display_name, case.base_name) for case, _ in plan]
        results = [(case.display_name, "PASSED", "Passed", 0.01) for case, _ in plan]
        return seen, results

    def _fam_dir(self, name):
        from tests.scripts import selection as sel
        d = sel.discover_family_dir(name, "tests")
        self.assertIsNotNone(d, f"family '{name}' not found")
        return d

    def test_freestream_gmres_alias(self):
        seen, results = self._run_selected_variants(self._fam_dir("freestream"), "freestream", "gmres")
        self.assertEqual(len(seen), 1)
        self.assertEqual(seen[0][1], "freestream_full")
        self.assertEqual(results[0][1], "PASSED")

    def test_whistler_hybrid_alias(self):
        seen, _ = self._run_selected_variants(self._fam_dir("whistler"), "whistler", "hybrid")
        self.assertEqual(len(seen), 1)
        self.assertEqual(seen[0][1], "whistler_rk4")

    def test_bc_reflecting_legacy_aliases(self):
        seen_full, _ = self._run_selected_variants(self._fam_dir("bc_reflecting"), "bc_reflecting", "full")
        self.assertEqual(len(seen_full), 1)
        self.assertEqual(seen_full[0][1], "bc_reflecting_particles")

        seen_hyb, _ = self._run_selected_variants(self._fam_dir("bc_reflecting"), "bc_reflecting", "hybrid")
        self.assertEqual(len(seen_hyb), 1)
        self.assertEqual(seen_hyb[0][1], "bc_reflecting_hybrid_particles")

    def test_full_implicit_fallback(self):
        # lightwave has implicit & explicit (no bare PARAM.in -> full falls back to implicit)
        seen, _ = self._run_selected_variants(self._fam_dir("lightwave"), "lightwave", "full")
        self.assertEqual(len(seen), 1)
        self.assertEqual(seen[0][1], "lightwave_implicit")

        # singlecell has bare PARAM.in only -> implicit falls back to full
        seen2, _ = self._run_selected_variants(self._fam_dir("singlecell"), "singlecell", "implicit")
        self.assertEqual(len(seen2), 1)
        self.assertEqual(seen2[0][1], "singlecell")

    def test_expensive_exclusions_hardcoded_and_marker(self):
        body_dir = self._fam_dir("body")
        self.assertTrue(vt.is_expensive("reconnection", "fadeev_pic", self._fam_dir("reconnection")))
        self.assertTrue(vt.is_expensive("beam", "instability", self._fam_dir("beam")))
        self.assertTrue(vt.is_expensive("iaw", "landau", self._fam_dir("iaw")))
        self.assertFalse(vt.is_expensive("reconnection", "forcefree_hybrid", self._fam_dir("reconnection")))

        # body/.expensive excludes linetied but not conducting
        self.assertTrue(vt.is_expensive("body", "linetied", body_dir))
        self.assertFalse(vt.is_expensive("body", "conducting", body_dir))
        self.assertFalse(vt.is_expensive("body", "hybrid_linetied_mc", body_dir))

        # Without include_expensive, body only runs the 4 non-expensive variants
        seen_default, _ = self._run_selected_variants(body_dir, "body", include_expensive=False)
        self.assertEqual(len(seen_default), 4)
        seen_all, _ = self._run_selected_variants(body_dir, "body", include_expensive=True)
        self.assertEqual(len(seen_all), 13)


class TestPreflightAndDependencies(unittest.TestCase):
    def test_preflight_exo_amr_mi_dims(self):
        with mock.patch.object(vt, "configured_user_source_is_exo", return_value=False), \
             mock.patch.object(vt, "configured_nlevmax", return_value=2), \
             mock.patch.object(vt, "configured_amrex_dim", return_value=3), \
             mock.patch.object(vt, "configured_mi_coupling", return_value=True):
            ok, reason, skip = vt.preflight_check("exosphere")
            self.assertFalse(ok)
            self.assertFalse(skip)
            self.assertIn("Exosphere", reason)

        with mock.patch.object(vt, "configured_user_source_is_exo", return_value=True), \
             mock.patch.object(vt, "configured_nlevmax", return_value=1), \
             mock.patch.object(vt, "configured_amrex_dim", return_value=3), \
             mock.patch.object(vt, "configured_mi_coupling", return_value=True):
            ok, _, skip = vt.preflight_check("lightwave")
            self.assertFalse(ok)
            self.assertFalse(skip)

        with mock.patch.object(vt, "configured_user_source_is_exo", return_value=True), \
             mock.patch.object(vt, "configured_nlevmax", return_value=2), \
             mock.patch.object(vt, "configured_amrex_dim", return_value=3), \
             mock.patch.object(vt, "configured_mi_coupling", return_value=False):
            ok, _, skip = vt.preflight_check("mi")
            self.assertFalse(ok)
            self.assertTrue(skip)

        # 2D build skips 3D-only and reactions, allows body
        with mock.patch.object(vt, "configured_user_source_is_exo", return_value=True), \
             mock.patch.object(vt, "configured_nlevmax", return_value=2), \
             mock.patch.object(vt, "configured_amrex_dim", return_value=2), \
             mock.patch.object(vt, "configured_mi_coupling", return_value=False):
            ok_body, _, _ = vt.preflight_check("body")
            self.assertTrue(ok_body)
            ok_reac, _, skip_reac = vt.preflight_check("reactions")
            self.assertFalse(ok_reac)
            self.assertTrue(skip_reac)
            ok_pt, _, skip_pt = vt.preflight_check("particle_tracker")
            self.assertFalse(ok_pt)
            self.assertTrue(skip_pt)

    def test_preflight_enforces_per_variant_requirements(self):
        from tests.scripts import execute as ex
        from tests.scripts import selection as sel

        with tempfile.TemporaryDirectory() as tmp:
            fam_dir = os.path.join(tmp, "basic", "mixed")
            os.makedirs(fam_dir)
            with open(os.path.join(fam_dir, "PARAM.in"), "w") as f:
                f.write("#NCELL\n4 nCellX\n4 nCellY\n1 nCellZ\n#STOP\n5 MaxIter\n-1 TimeMax\n")
            with open(os.path.join(fam_dir, "PARAM.in.special"), "w") as f:
                f.write("#NCELL\n4 nCellX\n4 nCellY\n1 nCellZ\n#STOP\n5 MaxIter\n-1 TimeMax\n")
            with open(os.path.join(fam_dir, "test.toml"), "w") as f:
                f.write(
                    'group = "basic"\n'
                    'dim = "both"\n'
                    '[cases.full]\n'
                    'description = "base"\n'
                    '[cases.special]\n'
                    'description = "2d mi-only variant"\n'
                    'dim = "2d"\n'
                    'requires = ["mi"]\n'
                )
            cat = sel.load_catalog(tmp)
            special = [c for c in cat["mixed"].cases if c.variant == "special"][0]

            # On a 3D build without -mi, dim check runs first and rejects because dim="2d"
            with mock.patch.object(vt, "configured_amrex_dim", return_value=3), \
                 mock.patch.object(vt, "configured_user_source_is_exo", return_value=True), \
                 mock.patch.object(vt, "configured_nlevmax", return_value=2), \
                 mock.patch.object(vt, "configured_mi_coupling", return_value=False):
                ok_dim, reason_dim, skip_dim = vt.preflight_check(special.family, case=special)
                self.assertFalse(ok_dim)
                self.assertTrue(skip_dim)
                self.assertIn("2D", reason_dim)

                # And run_case must not attempt to execute FLEKS.exe
                results = []
                with mock.patch.object(ex, "_run_fleks_only") as mock_sim:
                    ex.run_case(
                        special,
                        1,
                        results,
                        dim=3,
                        preflight_fn=vt.preflight_check,
                    )
                    mock_sim.assert_not_called()
                self.assertEqual(len(results), 1)
                self.assertEqual(results[0][1], "SKIPPED")

            # On a 2D build without -mi, per-variant requires=["mi"] must reject it
            with mock.patch.object(vt, "configured_amrex_dim", return_value=2), \
                 mock.patch.object(vt, "configured_user_source_is_exo", return_value=True), \
                 mock.patch.object(vt, "configured_nlevmax", return_value=2), \
                 mock.patch.object(vt, "configured_mi_coupling", return_value=False):
                ok_mi, reason_mi, skip_mi = vt.preflight_check(special.family, case=special)
                self.assertFalse(ok_mi)
                self.assertTrue(skip_mi)
                self.assertIn("-mi", reason_mi)

            # On a 2D build WITH -mi, per-variant preflight succeeds
            with mock.patch.object(vt, "configured_amrex_dim", return_value=2), \
                 mock.patch.object(vt, "configured_user_source_is_exo", return_value=True), \
                 mock.patch.object(vt, "configured_nlevmax", return_value=2), \
                 mock.patch.object(vt, "configured_mi_coupling", return_value=True):
                ok_all, _, _ = vt.preflight_check(special.family, case=special)
                self.assertTrue(ok_all)

    def test_strict_nightly_distinguishes_dim_exclusions_from_missing_build_features(self):
        from tests.scripts import execute as ex
        from tests.scripts import report
        from tests.scripts import selection as sel

        cat = sel.load_catalog(os.path.join(REPO_ROOT, "tests"))
        mi_case = cat["mi"].cases[0]
        body_case = cat["body"].cases[0]

        # 1. 3D-only -mi case on a 3D build WITHOUT -mi:
        #    - strict nightly (strict=True, strict_skips=False) MUST FAIL
        #    - non-strict local (strict=False, strict_skips=False) skips as missing_build_feature
        with mock.patch.object(vt, "configured_amrex_dim", return_value=3), \
             mock.patch.object(vt, "configured_user_source_is_exo", return_value=True), \
             mock.patch.object(vt, "configured_nlevmax", return_value=2), \
             mock.patch.object(vt, "configured_mi_coupling", return_value=False):
            strict_res = []
            ex.run_case(
                mi_case, 1, strict_res, dim=3, strict=True, strict_skips=False,
                preflight_fn=vt.preflight_check,
            )
            self.assertEqual(strict_res[0][1], "FAILED")
            self.assertIn("missing required build feature", strict_res[0][2])

            local_res = []
            ex.run_case(
                mi_case, 1, local_res, dim=3, strict=False, strict_skips=False,
                preflight_fn=vt.preflight_check,
            )
            self.assertEqual(local_res[0][1], "SKIPPED")
            self.assertEqual(local_res[0][5], "missing_build_feature")

            # 2. 2D-only body case on a 3D build in strict nightly:
            #    legitimate dimension exclusion -> SKIPPED (build_exclusion), overall PASS
            dim_res = [("SINGLECELL", "PASSED", "Passed", 0.2, "basic")]
            ex.run_case(
                body_case, 1, dim_res, dim=3, strict=True, strict_skips=False,
                preflight_fn=vt.preflight_check,
            )
            self.assertEqual(dim_res[1][1], "SKIPPED")
            self.assertEqual(dim_res[1][5], "build_exclusion")
            ok_sum, n_exec, unexp = report.summarize_outcome(dim_res, strict=True)
            self.assertTrue(ok_sum)
            self.assertEqual(n_exec, 1)
            self.assertEqual(unexp, [])

        # 3. 3D-only -mi case on a 2D build WITHOUT -mi:
        #    dim check runs first -> legitimate dimension exclusion, NOT missing -mi
        with mock.patch.object(vt, "configured_amrex_dim", return_value=2), \
             mock.patch.object(vt, "configured_user_source_is_exo", return_value=True), \
             mock.patch.object(vt, "configured_nlevmax", return_value=2), \
             mock.patch.object(vt, "configured_mi_coupling", return_value=False):
            ok_2d, reason_2d, skip_2d = vt.preflight_check(mi_case.family, case=mi_case)
            self.assertFalse(ok_2d)
            self.assertTrue(skip_2d)
            self.assertIn("3D", reason_2d)

            res_2d = []
            ex.run_case(
                mi_case, 1, res_2d, dim=2, strict=True, strict_skips=False,
                preflight_fn=vt.preflight_check,
            )
            self.assertEqual(res_2d[0][1], "SKIPPED")
            self.assertEqual(res_2d[0][5], "build_exclusion")

    def test_missing_dependency_classification(self):
        self.assertEqual(
            vt.missing_dependency(ModuleNotFoundError("No module named 'numpy'", name="numpy")),
            "numpy",
        )
        self.assertIsNone(
            vt.missing_dependency(ModuleNotFoundError("No module named 'tests.foo'", name="tests.foo"))
        )
        self.assertIsNone(
            vt.missing_dependency(ModuleNotFoundError("No module named 'scripts'", name="scripts"))
        )

    def test_capture_memory_helpers_exported(self):
        # Verify capture_memory.py can import validate_tests and its 4 build helpers
        from tests.scripts import capture_memory  # noqa: F401
        for helper in (
            "preflight_check",
            "configured_amrex_dim",
            "configured_nlevmax",
            "configured_user_source_is_exo",
        ):
            self.assertTrue(callable(getattr(vt, helper, None)), f"missing {helper}")


class TestWorkerIsolationAndInvocation(unittest.TestCase):
    def test_parallel_worker_dirs_isolated(self):
        with tempfile.TemporaryDirectory() as tmp:
            w0 = os.path.join(tmp, "run_w0")
            w1 = os.path.join(tmp, "run_w1")
            os.makedirs(os.path.join(w0, "PC", "plots"), exist_ok=True)
            os.makedirs(os.path.join(w1, "PC", "plots"), exist_ok=True)
            stale0 = os.path.join(w0, "PC", "plots", "stale.log")
            keep1 = os.path.join(w1, "PC", "plots", "keep.log")
            with open(stale0, "w") as f:
                f.write("stale\n")
            with open(keep1, "w") as f:
                f.write("keep\n")
            vt.cleanup_run_dir(w0)
            self.assertFalse(os.path.exists(stale0))
            self.assertTrue(os.path.exists(keep1))

    def test_invoke_from_root_and_tests_dir_unknown_selector(self):
        # Unknown test selector must exit non-zero from both repo root and tests/
        r_root = subprocess.run(
            [sys.executable, "tests/validate_tests.py", "--test=nonexistent_xyz"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
        )
        self.assertNotEqual(r_root.returncode, 0)

        r_tests = subprocess.run(
            [sys.executable, "validate_tests.py", "--test=nonexistent_xyz"],
            cwd=os.path.join(REPO_ROOT, "tests"),
            capture_output=True,
            text=True,
        )
        self.assertNotEqual(r_tests.returncode, 0)


class TestCatalogAndCLI(unittest.TestCase):
    def setUp(self):
        self._orig_cwd = os.getcwd()
        os.chdir(REPO_ROOT)

    def tearDown(self):
        os.chdir(self._orig_cwd)

    def test_check_catalog_cli_and_list_all_count(self):
        r_check = subprocess.run(
            [sys.executable, "tests/validate_tests.py", "--check-catalog"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
        )
        self.assertEqual(r_check.returncode, 0, r_check.stdout + r_check.stderr)

        r_list = subprocess.run(
            [sys.executable, "tests/validate_tests.py", "--list", "--all"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
        )
        self.assertEqual(r_list.returncode, 0, r_list.stdout + r_list.stderr)
        expected_cases = 0
        for root, dirs, files in os.walk(os.path.join(REPO_ROOT, "tests")):
            rel_parts = os.path.relpath(root, os.path.join(REPO_ROOT, "tests")).split(os.sep)
            if rel_parts[0] in {"performance", "run_test", "scripts", "runner_tests", "gpu", "__pycache__"}:
                dirs[:] = []
                continue
            if "test.toml" in files:
                expected_cases += sum(
                    1
                    for fn in files
                    if fn == "PARAM.in" or fn.startswith("PARAM.in.")
                )
                dirs[:] = []
        self.assertGreater(expected_cases, 0)
        self.assertIn(f"Total: {expected_cases} case(s)", r_list.stdout)

    def test_group_and_suite_selection_and_rejections(self):
        r_grp = subprocess.run(
            [sys.executable, "tests/validate_tests.py", "--list", "--group=basic"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
        )
        self.assertEqual(r_grp.returncode, 0, r_grp.stdout + r_grp.stderr)
        self.assertIn("singlecell.full", r_grp.stdout)
        self.assertIn("freestream.full", r_grp.stdout)

        r_bad_grp = subprocess.run(
            [sys.executable, "tests/validate_tests.py", "--list", "--group=bogus"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
        )
        self.assertNotEqual(r_bad_grp.returncode, 0)

        r_bench = subprocess.run(
            [sys.executable, "tests/validate_tests.py", "--list", "--suite=benchmark"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
        )
        self.assertEqual(r_bench.returncode, 0, r_bench.stdout + r_bench.stderr)
        self.assertIn("beam.instability", r_bench.stdout)

    def test_manifest_rejects_unknown_keys_and_collisions(self):
        from tests.scripts import selection as sel

        with tempfile.TemporaryDirectory() as tmp:
            fam = os.path.join(tmp, "demo")
            os.makedirs(fam)
            with open(os.path.join(fam, "PARAM.in"), "w") as f:
                f.write("#NCELL\n4 nCellX\n4 nCellY\n1 nCellZ\n")
            with open(os.path.join(fam, "PARAM.in.full"), "w") as f:
                f.write("#NCELL\n4 nCellX\n4 nCellY\n1 nCellZ\n")
            with self.assertRaises(sel.CatalogError):
                sel.load_family_spec(fam, "demo")

        with tempfile.TemporaryDirectory() as tmp:
            fam = os.path.join(tmp, "demo2")
            os.makedirs(fam)
            with open(os.path.join(fam, "PARAM.in"), "w") as f:
                f.write("#NCELL\n4 nCellX\n4 nCellY\n1 nCellZ\n")
            with open(os.path.join(fam, "test.toml"), "w") as f:
                f.write('group = "basic"\nbogus_key = 123\n')
            with self.assertRaises(sel.CatalogError):
                sel.load_family_spec(fam, "demo2")

    def test_col_atol_manifest_validation(self):
        from tests.scripts import selection as sel

        with tempfile.TemporaryDirectory() as tmp:
            fam = os.path.join(tmp, "demo")
            os.makedirs(fam)
            with open(os.path.join(fam, "PARAM.in"), "w") as f:
                f.write("#NCELL\n4 nCellX\n4 nCellY\n1 nCellZ\n")
            with open(os.path.join(fam, "test.toml"), "w") as f:
                f.write(
                    'group = "basic"\n'
                    "[cases.full]\n"
                    'description = "ok"\n'
                    "col_atol = { qBodyAbsorb = 2e-3 }\n"
                )
            spec = sel.load_family_spec(fam, "demo")
            self.assertEqual(spec.cases[0].col_atol, {"qBodyAbsorb": 2e-3})

            for bad_body in (
                'col_atol = { nStep = 1 }\n',
                'col_atol = { Ee = -1.0 }\n',
                'col_atol = { Ee = true }\n',
                "col_atol = 1.0\n",
            ):
                with open(os.path.join(fam, "test.toml"), "w") as f:
                    f.write('group = "basic"\n[cases.full]\ndescription = "bad"\n' + bad_body)
                with self.assertRaises(sel.CatalogError):
                    sel.load_family_spec(fam, "demo")

    def test_col_rtol_manifest_validation(self):
        from tests.scripts import selection as sel

        with tempfile.TemporaryDirectory() as tmp:
            fam = os.path.join(tmp, "demo")
            os.makedirs(fam)
            with open(os.path.join(fam, "PARAM.in"), "w") as f:
                f.write("#NCELL\n4 nCellX\n4 nCellY\n1 nCellZ\n")
            with open(os.path.join(fam, "test.toml"), "w") as f:
                f.write(
                    'group = "basic"\n'
                    "[cases.full]\n"
                    'description = "ok"\n'
                    "col_rtol = { Ee = 0.25 }\n"
                )
            spec = sel.load_family_spec(fam, "demo")
            self.assertEqual(spec.cases[0].col_rtol, {"Ee": 0.25})

            for bad_body in (
                'col_rtol = { nStep = 1 }\n',
                'col_rtol = { Ee = -0.1 }\n',
                'col_rtol = { Ee = true }\n',
                'col_rtol = { Ee = nan }\n',
                "col_rtol = 0.25\n",
            ):
                with open(os.path.join(fam, "test.toml"), "w") as f:
                    f.write('group = "basic"\n[cases.full]\ndescription = "bad"\n' + bad_body)
                with self.assertRaises(sel.CatalogError):
                    sel.load_family_spec(fam, "demo")


class TestBuildDimAndProbeArgs(unittest.TestCase):
    @staticmethod
    def _write_amrex_cfg(base_dir, dim):
        cfg = os.path.join(base_dir, "util", "AMREX", "InstallDir", "include", "AMReX_Config.H")
        os.makedirs(os.path.dirname(cfg), exist_ok=True)
        with open(cfg, "w") as f:
            f.write(f"#define AMREX_SPACEDIM {dim}\n")

    def test_include_parent_makefile_def_moves_ahead_of_stale_local_amrex(self):
        from tests.scripts import build as build_mod

        with tempfile.TemporaryDirectory() as tmp:
            # Simulate SWMF/PC/FLEKS nested layout with stale local AMReX (3D)
            # and active SWMF AMReX (2D) included via ../../Makefile.def.
            swmf_root = tmp
            fleks_root = os.path.join(swmf_root, "PC", "FLEKS")
            os.makedirs(fleks_root, exist_ok=True)
            with open(os.path.join(swmf_root, "Makefile.def"), "w") as f:
                f.write("# swmf\n")
            with open(os.path.join(fleks_root, "Makefile.def"), "w") as f:
                f.write("include ../../Makefile.def\n")
            self._write_amrex_cfg(swmf_root, 2)
            self._write_amrex_cfg(fleks_root, 3)

            with mock.patch.object(build_mod, "repo_root", return_value=fleks_root):
                self.assertEqual(build_mod.configured_amrex_dim(), 2)

    def test_missing_dash_include_is_skipped(self):
        from tests.scripts import build as build_mod

        with tempfile.TemporaryDirectory() as tmp:
            real_swmf = os.path.join(tmp, "real_swmf")
            missing_swmf = os.path.join(tmp, "missing_swmf")
            fleks_root = os.path.join(tmp, "FLEKS")
            os.makedirs(fleks_root, exist_ok=True)
            os.makedirs(real_swmf, exist_ok=True)
            with open(os.path.join(real_swmf, "Makefile.def"), "w") as f:
                f.write("# real\n")
            with open(os.path.join(fleks_root, "Makefile.def"), "w") as f:
                f.write(
                    f"-include {missing_swmf}/Makefile.def\n"
                    f"include {real_swmf}/Makefile.def\n"
                )
            self._write_amrex_cfg(missing_swmf, 3)
            self._write_amrex_cfg(real_swmf, 2)

            with mock.patch.object(build_mod, "repo_root", return_value=fleks_root):
                self.assertEqual(build_mod.configured_amrex_dim(), 2)

    def test_protect_coord_args_stops_at_double_dash(self):
        from tools import extract_probes

        self.assertEqual(
            extract_probes._protect_coord_args(["--", "--point", "-1,2.out"]),
            ["--", "--point", "-1,2.out"],
        )
        self.assertEqual(
            extract_probes._protect_coord_args(
                ["a.out", "--line", "-0.25,0,0", "0.25,0,0", "5", "--", "--point", "-1,2.out"]
            ),
            ["a.out", "--line", " -0.25,0,0", "0.25,0,0", "5", "--", "--point", "-1,2.out"],
        )
        self.assertEqual(
            extract_probes._protect_coord_args(["--line", "--", "-1,2.out"]),
            ["--line", "--", "-1,2.out"],
        )


if __name__ == "__main__":
    unittest.main()
