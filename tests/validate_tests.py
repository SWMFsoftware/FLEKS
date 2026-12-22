#!/usr/bin/env python3
"""Common runner for the standalone FLEKS test suite.

Delegates build probes, catalogue/selection, execution, diagnostic log
handling, and summary reporting to ``tests.scripts.*`` while preserving
the single CLI entry point and backward-compatible module exports.
"""
import argparse
import multiprocessing
import os
import shutil
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)

from tests.scripts import build as _build  # noqa: E402
from tests.scripts import execute as _execute  # noqa: E402
from tests.scripts import logs as _logs  # noqa: E402
from tests.scripts import report as _report  # noqa: E402
from tests.scripts import selection as _selection  # noqa: E402

# ---------------------------------------------------------------------------
# Backward-compatible re-exports (used by capture_memory.py, validators, tests)
# ---------------------------------------------------------------------------
RUN_DIR = _execute.RUN_DIR
logger = _execute.logger

setup_logging = _execute.setup_logging
safe_symlink = _execute.safe_symlink
ensure_postidl = _execute.ensure_postidl
prepare_run_dir = _execute.prepare_run_dir
cleanup_run_dir = _execute.cleanup_run_dir
validate_test_particles = _execute.validate_test_particles
MissingDependency = _execute.MissingDependency
missing_dependency = _execute.missing_dependency
load_validator = _execute.load_validator
_sync_shared_run_dir = _execute._sync_shared_run_dir
_sync_validator_run_dir = _execute._sync_validator_run_dir

EXO_SOURCE_TESTS = _build.EXO_SOURCE_TESTS
AMR_TESTS = _build.AMR_TESTS
AMREX3D_TESTS = _build.AMREX3D_TESTS
MI_COUPLING_TESTS = _build.MI_COUPLING_TESTS
AMREX2D_TESTS = _build.AMREX2D_TESTS
AMREX2D_EXCLUDED_TESTS = _build.AMREX2D_EXCLUDED_TESTS
_read_amrex_spacedim = _build._read_amrex_spacedim
configured_amrex_dim = _build.configured_amrex_dim
configured_user_source_is_exo = _build.configured_user_source_is_exo
configured_nlevmax = _build.configured_nlevmax
configured_mi_coupling = _build.configured_mi_coupling


def preflight_check(test_name, *, case=None):
    return _build.preflight_check(
        test_name,
        case=case,
        is_exo_fn=configured_user_source_is_exo,
        nlevmax_fn=configured_nlevmax,
        amrex_dim_fn=configured_amrex_dim,
        mi_coupling_fn=configured_mi_coupling,
    )

read_pic_log = _logs.read_pic_log
read_pt_log = _logs.read_pt_log

discover_tests = _selection.discover_tests
EXPENSIVE_VARIANTS = _selection.EXPENSIVE_VARIANTS
is_expensive = _selection.is_expensive


def set_worker_run_dir(run_dir):
    global RUN_DIR
    RUN_DIR = run_dir
    _execute.set_worker_run_dir(run_dir)


def _build_arg_parser():
    parser = argparse.ArgumentParser(
        description="Run standalone FLEKS tests.",
        allow_abbrev=False,
    )
    parser.add_argument(
        "-n", "--nprocs", type=int, default=1,
        help="Number of MPI processes per test (default: 1).",
    )
    parser.add_argument(
        "--omp-threads", type=int, default=None,
        help="Set OMP_NUM_THREADS for FLEKS.exe runs.",
    )
    parser.add_argument(
        "-j", "--jobs", nargs="?", const="auto", default="1",
        help="Concurrent worker processes (integer or 'auto'; bare -j means auto).",
    )
    parser.add_argument(
        "--shard", default=None,
        help="Partition selected tests across CI jobs as K/N (1 <= K <= N).",
    )
    parser.add_argument(
        "--summary-file", default=None,
        help="Path to write Markdown summary (default: tests/summary.md).",
    )
    parser.add_argument(
        "--summary-title", default="Standalone FLEKS Test Results",
        help="Markdown heading for summary file.",
    )
    parser.add_argument(
        "--test", action="append", default=[],
        help="Select test(s) or variant(s), comma-separated or repeatable.",
    )
    parser.add_argument(
        "--group", action="append", default=[],
        help="Select test group(s), comma-separated or repeatable.",
    )
    parser.add_argument(
        "--suite", default=None, choices=sorted(_selection.VALID_SUITES),
        help="Named test suite: default, regression, verification, benchmark, all.",
    )
    parser.add_argument(
        "--split-by-dim", action="store_true",
        help="Route 1-cell decks to 2D and 3D decks + smoke_3d to 3D.",
    )
    parser.add_argument(
        "--max-slow-steps", type=int, default=None,
        help="Override step cap for slow cases (positive integer).",
    )
    parser.add_argument(
        "--run-dir", default=None,
        help="Run directory for simulation output (default: run_test).",
    )
    parser.add_argument(
        "-v", "--verbose", action="store_true",
        help="Show DEBUG diagnostics and full per-case summary.",
    )
    parser.add_argument(
        "--all", "--include-expensive", dest="include_expensive",
        action="store_true",
        help="Include expensive / benchmark variants.",
    )
    parser.add_argument(
        "--list", action="store_true",
        help="List selected cases and exit without running.",
    )
    parser.add_argument(
        "--check-catalog", action="store_true",
        help="Validate all family manifests, decks, and invariants, then exit.",
    )
    parser.add_argument(
        "--strict", action="store_true",
        help="Fail on missing Python dependencies, unexpected skips, or zero executed tests "
             "(implied by --require-log-ref and --update-log-ref).",
    )
    parser.add_argument(
        "--require-log-ref", action="store_true",
        help="Require reviewed final-state .ref comparison for every selected case.",
    )
    parser.add_argument(
        "--no-log-ref", action="store_true",
        help="Disable final-state .ref comparison (e.g. OpenMP runs).",
    )
    parser.add_argument(
        "--update-log-ref", action="store_true",
        help="Generate/update two-line .ref files (requires -n 2).",
    )
    return parser


def _parse_csv_list(items):
    out = []
    for item in items:
        for tok in item.split(","):
            tok = tok.strip()
            if tok:
                out.append(tok)
    return out


def _resolve_jobs(jobs_arg, cores_per_worker):
    if str(jobs_arg).lower() == "auto":
        return max(1, (os.cpu_count() or 1) // cores_per_worker)
    try:
        val = int(jobs_arg)
    except ValueError:
        logger.error("Error: -j/--jobs requires an integer or 'auto'.")
        sys.exit(1)
    if val < 1:
        logger.error("Error: Number of jobs must be >= 1.")
        sys.exit(1)
    return val


def main(argv=None):
    global RUN_DIR
    parser = _build_arg_parser()
    args = parser.parse_args(argv)

    if args.nprocs < 1:
        logger.error("Error: Number of processes must be >= 1.")
        sys.exit(1)

    if args.omp_threads is not None:
        if args.omp_threads < 1:
            logger.error("Error: --omp-threads must be a positive integer.")
            sys.exit(1)
        os.environ["OMP_NUM_THREADS"] = str(args.omp_threads)

    try:
        omp_threads_cfg = max(1, int(os.environ.get("OMP_NUM_THREADS", "1")))
    except ValueError:
        logger.error("Error: OMP_NUM_THREADS must be a positive integer.")
        sys.exit(1)
    cores_per_worker = args.nprocs * omp_threads_cfg
    jobs = _resolve_jobs(args.jobs, cores_per_worker)

    if args.run_dir is not None:
        RUN_DIR = args.run_dir
        _execute.RUN_DIR = args.run_dir

    summary_file = (
        os.path.abspath(args.summary_file)
        if args.summary_file is not None
        else None
    )

    setup_logging(verbose=args.verbose)

    os.chdir(REPO_ROOT)
    logger.debug("Working directory set to: %s", os.getcwd())

    if summary_file is None:
        summary_file = os.path.abspath("tests/summary.md")

    _sync_shared_run_dir(RUN_DIR)

    if args.check_catalog:
        errors = _selection.check_catalog("tests")
        if errors:
            for err in errors:
                logger.error("CATALOG ERROR: %s", err)
            sys.exit(1)
        cat = _selection.load_catalog("tests")
        n_cases = sum(len(f.cases) for f in cat.values())
        logger.info("Catalog OK: %d families, %d cases.", len(cat), n_cases)
        sys.exit(0)

    selected_tests = _parse_csv_list(args.test)
    selected_groups = _parse_csv_list(args.group)
    suite = args.suite or ("all" if args.include_expensive and not selected_tests and not selected_groups else "default")
    dim = configured_amrex_dim()

    try:
        catalog = _selection.load_catalog("tests")
        plan = _selection.select_cases(
            catalog,
            suite=suite,
            groups=selected_groups or None,
            selected_tests=selected_tests or None,
            include_expensive=args.include_expensive,
            dim=dim,
            split_by_dim=args.split_by_dim,
            max_slow_steps=args.max_slow_steps,
            shard_str=args.shard,
        )
    except _selection.CatalogError as exc:
        logger.error("Error: %s", exc)
        sys.exit(1)

    if not plan:
        logger.error("Error: selection matched 0 test cases.")
        sys.exit(1)

    if args.no_log_ref and args.require_log_ref:
        logger.error("Error: --no-log-ref cannot be combined with --require-log-ref.")
        sys.exit(1)
    if args.update_log_ref:
        if args.no_log_ref or args.require_log_ref:
            logger.error(
                "Error: --update-log-ref cannot be combined with --no-log-ref or --require-log-ref."
            )
            sys.exit(1)
        if args.nprocs != 2:
            logger.error("Error: --update-log-ref requires -n 2 (2 MPI ranks).")
            sys.exit(1)
        if omp_threads_cfg != 1:
            logger.error("Error: --update-log-ref requires OMP_NUM_THREADS=1.")
            sys.exit(1)
        if args.max_slow_steps is not None:
            logger.error(
                "Error: --max-slow-steps cannot be combined with --update-log-ref; "
                "set max_steps in test.toml and run --suite regression --update-log-ref instead."
            )
            sys.exit(1)
        coll_errors = _selection.check_catalog_ref_collisions(
            catalog, families={c.family for c, _ in plan}
        )
        if coll_errors:
            for err in coll_errors:
                logger.error("CATALOG ERROR: %s", err)
            sys.exit(1)

    if args.no_log_ref and (args.suite == "regression" or args.max_slow_steps is not None):
        logger.error("Error: --no-log-ref cannot be combined with capped runs.")
        sys.exit(1)

    if args.list:
        for case, cap in plan:
            prof = f"cap_{cap}" if cap is not None else "full"
            dims_s = ",".join(f"{d}d" for d in case.supported_dims)
            logger.info(
                "%-36s  group=%-16s  dim=%-5s  home=%dd  profile=%-7s  streams=%s",
                case.case_id,
                case.group,
                dims_s,
                case.dim_home,
                prof,
                ",".join(case.streams),
            )
        logger.info("Total: %d case(s)", len(plan))
        sys.exit(0)

    shard_info = f" (Shard {args.shard})" if args.shard else ""
    results = []
    staged_updates = []
    strict_mode = args.strict or args.require_log_ref or args.update_log_ref
    strict_skips = (suite == "regression") or (bool(selected_tests) and strict_mode)

    is_ref_rank_config = (args.nprocs == 2 and omp_threads_cfg == 1)
    skip_uncapped_refs = (
        not args.no_log_ref
        and not args.require_log_ref
        and not args.update_log_ref
        and not is_ref_rank_config
    )
    if skip_uncapped_refs and any(cap is None for _, cap in plan):
        logger.info(
            "Skipping .ref log comparison for uncapped cases (references are "
            "calibrated for -n 2, OMP_NUM_THREADS=1; pass --require-log-ref "
            "to force comparison)."
        )
    if skip_uncapped_refs and any(
        cap is not None and cap == case.max_steps for case, cap in plan
    ):
        logger.warning(
            "Running capped regression cases on -n %d (OMP_NUM_THREADS=%d); "
            "capped .ref baselines are calibrated for -n 2, OMP_NUM_THREADS=1.",
            args.nprocs,
            omp_threads_cfg,
        )

    if jobs > 1 and len(plan) > 1:
        logger.info(
            "Running standalone tests concurrently with %d workers (nprocs=%d)...",
            jobs,
            args.nprocs,
        )
        ensure_postidl()

        manager = multiprocessing.Manager()
        slot_queue = manager.Queue()
        for s in range(jobs):
            slot_queue.put(s)

        heavy_tests = {
            "shock", "whistler", "reconnection_amr", "reconnection",
            "langmuir", "freestream", "body", "exosphere",
        }
        indexed_plan = list(enumerate(plan))
        scheduled = sorted(
            indexed_plan,
            key=lambda item: (0 if item[1][0].family in heavy_tests else 1, item[0]),
        )
        tasks = [
            (
                idx, case, cap, args.nprocs, dim,
                args.require_log_ref,
                args.no_log_ref or (skip_uncapped_refs and cap is None),
                args.update_log_ref,
                strict_mode, strict_skips,
                slot_queue, args.verbose, RUN_DIR,
            )
            for idx, (case, cap) in scheduled
        ]

        collected_results = {}
        collected_staged = {}
        with ProcessPoolExecutor(max_workers=jobs) as executor:
            future_to_task = {
                executor.submit(_execute._worker_execute_case, t): t[1].case_id
                for t in tasks
            }
            for future in as_completed(future_to_task):
                idx, case_results, case_staged, log_output = future.result()
                if log_output.strip():
                    print(log_output, end="", flush=True)
                collected_results[idx] = case_results
                collected_staged[idx] = case_staged

        for idx, _ in indexed_plan:
            if idx in collected_results:
                results.extend(collected_results[idx])
            if idx in collected_staged:
                staged_updates.extend(collected_staged[idx])

        for s in range(jobs):
            wdir = f"{RUN_DIR}_w{s}"
            if os.path.exists(wdir):
                shutil.rmtree(wdir, ignore_errors=True)
    else:
        for case, cap in plan:
            _execute.run_case(
                case,
                args.nprocs,
                results,
                cap_steps=cap,
                run_dir=RUN_DIR,
                require_log_ref=args.require_log_ref,
                no_log_ref=args.no_log_ref or (skip_uncapped_refs and cap is None),
                update_log_ref=args.update_log_ref,
                strict=strict_mode,
                strict_skips=strict_skips,
                dim=dim,
                staged_updates=staged_updates,
                preflight_fn=preflight_check,
                load_validator_fn=load_validator,
            )

    if args.update_log_ref:
        upd_ok, n_exec, unexp = _report.summarize_outcome(results, strict=True)
        if not upd_ok:
            logger.error(
                "Aborting --update-log-ref: strict check failed "
                "(executed=%d, unexpected_skips=%d); no references written.",
                n_exec,
                len(unexp),
            )
        elif staged_updates:
            _logs.write_references_atomic(staged_updates)
            logger.info(
                "Updated %d reference file(s) atomically.",
                len(staged_updates),
            )

    group_map = {}
    for fam in catalog.values():
        group_map[fam.name.upper()] = fam.group
        for c in fam.cases:
            group_map[c.display_name] = fam.group

    all_passed = _report.print_summary(
        results,
        shard_info=shard_info,
        verbose=args.verbose,
        grouped=True,
        group_map=group_map,
        strict=strict_mode,
    )
    _report.write_markdown_summary(
        results, summary_file, args.summary_title, shard_info=shard_info,
        group_map=group_map, strict=strict_mode,
    )

    if all_passed:
        if sys.stdout.isatty():
            logger.info("\033[92;1m\nALL STANDALONE FLEKS TESTS PASSED SUCCESSFULLY!\033[0m\n")
        else:
            logger.info("\nALL STANDALONE FLEKS TESTS PASSED SUCCESSFULLY!\n")
        sys.exit(0)
    else:
        if sys.stdout.isatty():
            logger.error("\033[91;1m\nSOME TESTS FAILED.\033[0m\n")
        else:
            logger.error("\nSOME TESTS FAILED.\n")
        sys.exit(1)


if __name__ == "__main__":
    main()
