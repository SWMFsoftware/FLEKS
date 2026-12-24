"""Execution, run-directory management, capping, and validator loading for FLEKS tests."""
import glob
import importlib
import io
import logging
import os
import shutil
import subprocess
import sys
import time

from tests.scripts import build as build_mod
from tests.scripts import logs as logs_mod
from tests.scripts import selection as sel_mod

RUN_DIR = "run_test"

logger = logging.getLogger("fleks.validate")


def setup_logging(verbose=False):
    """Configure the root logger used by the runner and per-test modules."""
    level = logging.DEBUG if verbose else logging.INFO
    root = logging.getLogger()
    root.setLevel(level)
    if not root.handlers:
        handler = logging.StreamHandler(sys.stdout)
        handler.setFormatter(logging.Formatter("%(message)s"))
        root.addHandler(handler)
    else:
        for h in root.handlers:
            h.setLevel(level)
    for lname in list(logging.Logger.manager.loggerDict):
        logging.getLogger(lname).propagate = True


def safe_symlink(src, dst):
    if os.path.lexists(dst):
        if os.path.islink(dst) or os.path.isfile(dst):
            os.remove(dst)
        elif os.path.isdir(dst):
            shutil.rmtree(dst)
    os.symlink(src, dst)


def ensure_postidl():
    """Ensure PostIDL.exe is compiled before running any test."""
    postidl_candidates = [
        "bin/PostIDL.exe",
        "../../bin/PostIDL.exe",
    ]

    def _found():
        return any(os.path.isfile(c) for c in postidl_candidates)

    if _found():
        return True

    logger.warning("  [WARN] PostIDL.exe not found. Building it with 'make PIDL'...")
    try:
        build = subprocess.run(
            ["make", "PIDL"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            timeout=900,
        )
        build.stdout = (build.stdout or b"").decode("utf-8", errors="replace")
        build.stderr = (build.stderr or b"").decode("utf-8", errors="replace")
    except subprocess.TimeoutExpired:
        logger.warning("  [WARN] 'make PIDL' timed out; PostIDL.exe may be missing.")
        return False

    if build.returncode != 0 or not _found():
        logger.warning(
            "  [WARN] 'make PIDL' failed; PostIDL.exe is missing. "
            "Tests that check plot output (.out files) will not produce frames."
        )
        if build.stderr:
            logger.warning(build.stderr)
        return False

    logger.info("  [INFO] PostIDL.exe built successfully.")
    return True


def prepare_run_dir(run_dir=None):
    if run_dir is None:
        run_dir = RUN_DIR
    os.makedirs(run_dir, exist_ok=True)

    ensure_postidl()

    if os.path.isfile("share/Scripts/PostProc.pl"):
        postproc_src = os.path.abspath("share/Scripts/PostProc.pl")
        pidl_src = os.path.abspath("share/Scripts/pIDL")
    elif os.path.isfile("../../share/Scripts/PostProc.pl"):
        postproc_src = os.path.abspath("../../share/Scripts/PostProc.pl")
        pidl_src = os.path.abspath("../../share/Scripts/pIDL")
    else:
        postproc_src = os.path.abspath("share/Scripts/PostProc.pl")
        pidl_src = os.path.abspath("share/Scripts/pIDL")

    postidl_candidates = [
        os.path.abspath("bin/PostIDL.exe"),
        os.path.abspath("../../bin/PostIDL.exe"),
    ]
    postidl_src = None
    for candidate in postidl_candidates:
        if os.path.isfile(candidate):
            postidl_src = candidate
            break
    if postidl_src is None:
        postidl_src = os.path.abspath("../../bin/PostIDL.exe")

    run_dir_real = os.path.realpath(run_dir)
    fleks_src = os.path.abspath("bin/FLEKS.exe")
    safe_symlink(os.path.relpath(fleks_src, run_dir_real), os.path.join(run_dir, "FLEKS.exe"))
    safe_symlink(os.path.relpath(postproc_src, run_dir_real), os.path.join(run_dir, "PostProc.pl"))

    pc_dir = os.path.join(run_dir, "PC")
    os.makedirs(pc_dir, exist_ok=True)
    os.makedirs(os.path.join(pc_dir, "plots"), exist_ok=True)
    os.makedirs(os.path.join(pc_dir, "restartOUT"), exist_ok=True)
    pc_dir_real = os.path.realpath(pc_dir)

    safe_symlink(os.path.relpath(pidl_src, pc_dir_real), os.path.join(pc_dir, "pIDL"))
    safe_symlink(os.path.relpath(postidl_src, pc_dir_real), os.path.join(pc_dir, "PostIDL.exe"))


def cleanup_run_dir(run_dir=None):
    """Remove simulation output files from run directory after each test."""
    if run_dir is None:
        run_dir = RUN_DIR
    for subdir in [
        os.path.join(run_dir, "PC", "plots"),
        os.path.join(run_dir, "PC", "restartOUT"),
    ]:
        if os.path.isdir(subdir):
            for entry in os.listdir(subdir):
                entry_path = os.path.join(subdir, entry)
                try:
                    if os.path.islink(entry_path) or os.path.isfile(entry_path):
                        os.remove(entry_path)
                    elif os.path.isdir(entry_path):
                        shutil.rmtree(entry_path)
                except Exception as e:
                    logger.warning("  Could not remove %s: %s", entry_path, e)


def _run_fleks_only(test_dir, nprocs=1, param_text=None, run_dir=None):
    """Prepare run_dir, copy deck & data files, and run FLEKS.exe only."""
    if run_dir is None:
        run_dir = RUN_DIR
    param_file = os.path.join(test_dir, "PARAM.in")
    logger.debug("Running test in %s...", test_dir)
    prepare_run_dir(run_dir)
    cleanup_run_dir(run_dir)

    if param_text is not None:
        with open(os.path.join(run_dir, "PARAM.in"), "w") as f:
            f.write(param_text)
    else:
        if os.path.isfile(param_file):
            shutil.copy(param_file, os.path.join(run_dir, "PARAM.in"))
        else:
            candidates = sorted(glob.glob(os.path.join(test_dir, "PARAM.in*")))
            if candidates:
                shutil.copy(candidates[0], os.path.join(run_dir, "PARAM.in"))

    for entry in sorted(os.listdir(test_dir)):
        if (
            entry.startswith(".")
            or entry.startswith("PARAM.in")
            or entry in ("validate.py", "README.md", "test.toml", "reference")
        ):
            continue
        src = os.path.join(test_dir, entry)
        if os.path.isfile(src):
            shutil.copy(src, os.path.join(run_dir, entry))

    omp_threads = int(os.environ.get("OMP_NUM_THREADS", "1"))
    if nprocs <= 1:
        cmd = ["./FLEKS.exe"]
        logger.debug("  Running in serial MPI mode (omp_threads=%d)...", omp_threads)
    else:
        if omp_threads > 1:
            cmd = ["mpirun", "--bind-to", "none", "-n", str(nprocs), "./FLEKS.exe"]
        else:
            cmd = ["mpirun", "-n", str(nprocs), "./FLEKS.exe"]
        logger.debug(
            "  Running with %d MPI processes (omp_threads=%d)...",
            nprocs,
            omp_threads,
        )

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(omp_threads)
    result = subprocess.run(
        cmd, cwd=run_dir, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE
    )
    result.stdout = (result.stdout or b"").decode("utf-8", errors="replace")
    result.stderr = (result.stderr or b"").decode("utf-8", errors="replace")
    try:
        with open(
            os.path.join(run_dir, "fleks_stdout.log"),
            "w",
            encoding="utf-8",
            errors="replace",
        ) as _f:
            _f.write(result.stdout)
    except OSError:
        pass
    if result.returncode != 0:
        logger.error("Error running FLEKS.exe for %s:", test_dir)
        logger.error("--- FLEKS stdout ---")
        logger.error(result.stdout)
        logger.error("--- FLEKS stderr ---")
        logger.error(result.stderr)
        return None, result.returncode
    return result.stdout, 0


def _run_postproc(run_dir):
    postidl_link = os.path.join(run_dir, "PC", "PostIDL.exe")
    if os.path.islink(postidl_link) and not os.path.exists(postidl_link):
        real = os.path.realpath(postidl_link)
        logger.warning("  [WARN] Broken symlink: %s -> %s", postidl_link, real)
        logger.warning(
            "  [WARN] PostIDL.exe is missing. Build it with 'make PIDL' "
            "before running tests that check plot output (.out files)."
        )
    pp = subprocess.run(
        ["./PostProc.pl", "-v"],
        cwd=run_dir,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    pp.stdout = (pp.stdout or b"").decode("utf-8", errors="replace")
    pp.stderr = (pp.stderr or b"").decode("utf-8", errors="replace")
    if pp.returncode != 0:
        logger.warning("  [WARN] PostProc.pl exited with code %s:", pp.returncode)
        if pp.stdout:
            logger.warning(pp.stdout)
        if pp.stderr:
            logger.warning(pp.stderr)


def validate_test_particles(pt_diags, test_name=None, tol=None):
    """Validate test-particle tracer output from log_pt_n*.log."""
    import math

    tol = tol or {}
    min_rows = int(tol.get("min_rows", 1))
    launch_threshold = float(tol.get("launch_threshold", 0.5))
    max_speed = float(tol.get("max_speed", 10.0))
    expected_active = set(int(s) for s in tol.get("expected_active_species", []))
    min_velocity_change = tol.get("min_velocity_change", None)
    if min_velocity_change is not None:
        min_velocity_change = float(min_velocity_change)

    logger.debug("Validating Test-Particle Tracer Output...")

    if not pt_diags:
        logger.debug("  [PT] No test-particle log (log_pt_n*.log) found.")
        return False, "No test-particle log file"

    n_rows = len(pt_diags)
    n_species = sum(1 for k in pt_diags[0] if k.startswith("mass"))
    logger.debug(
        "  [PT] %d log rows, %d species (from log_pt_n*.log).",
        n_rows,
        n_species,
    )

    passed = True
    reasons = []

    if n_rows < min_rows:
        passed = False
        reasons.append(f"only {n_rows} data rows (< {min_rows})")

    active = set()
    for iS in range(n_species):
        if iS in expected_active:
            active.add(iS)
        elif (
            math.isfinite(pt_diags[0].get(f"mass{iS}", 0.0))
            and pt_diags[0].get(f"mass{iS}", 0.0) > 0
        ):
            active.add(iS)
    logger.debug("  [PT] active (seeded) species: %s", sorted(active))

    if expected_active and not expected_active.issubset(active):
        missing = sorted(expected_active - active)
        passed = False
        reasons.append(f"expected active species {missing} not seeded (mass<=0)")

    for iS in sorted(active):
        for r in pt_diags:
            cyc = r.get("cycle", "?")
            m = r.get(f"mass{iS}", float("nan"))
            if not math.isfinite(m) or m <= 0:
                passed = False
                reasons.append(
                    f"species {iS} non-finite/non-positive mass at cycle {cyc}"
                )
                break
            for ax in ("x", "y", "z"):
                mv = r.get(f"moment_{ax}{iS}", float("nan"))
                if not math.isfinite(mv):
                    passed = False
                    reasons.append(
                        f"species {iS} non-finite moment_{ax} at cycle {cyc}"
                    )
            if not math.isfinite(r.get(f"energy{iS}", float("nan"))):
                passed = False
                reasons.append(f"species {iS} non-finite energy at cycle {cyc}")

    if n_rows >= 2:
        times = [r["time"] for r in pt_diags]
        cycles = [r["cycle"] for r in pt_diags]
        if any(times[i + 1] < times[i] for i in range(n_rows - 1)):
            passed = False
            reasons.append("time not monotonically increasing")
        if any(cycles[i + 1] <= cycles[i] for i in range(n_rows - 1)):
            passed = False
            reasons.append("cycle not strictly increasing")

        for iS in sorted(active):
            m0 = pt_diags[0].get(f"mass{iS}", 0.0)
            if m0 <= 0:
                continue
            for r in pt_diags:
                mr = r.get(f"mass{iS}", 0.0)
                ratio = mr / m0
                if ratio < launch_threshold - 1e-6 or ratio > 1.0 + 1e-6:
                    passed = False
                    reasons.append(
                        f"species {iS} mass ratio {ratio:.3f} outside "
                        f"[{launch_threshold:g}, 1] at cycle {r.get('cycle', '?')}"
                    )
                    break

    for iS in sorted(active):
        for r in pt_diags:
            m = r.get(f"mass{iS}", 0.0)
            if m <= 0:
                continue
            vx = r.get(f"moment_x{iS}", 0.0) / m
            vy = r.get(f"moment_y{iS}", 0.0) / m
            vz = r.get(f"moment_z{iS}", 0.0) / m
            speed = math.sqrt(vx * vx + vy * vy + vz * vz)
            if not math.isfinite(speed) or speed > max_speed:
                passed = False
                reasons.append(
                    f"species {iS} speed {speed:.3f} exceeds max_speed "
                    f"{max_speed:g} at cycle {r.get('cycle', '?')}"
                )
                break

    if min_velocity_change is not None and n_rows >= 2:
        got_change = False
        for iS in sorted(active):
            m0 = pt_diags[0].get(f"mass{iS}", 0.0)
            m1 = pt_diags[-1].get(f"mass{iS}", 0.0)
            if m0 <= 0 or m1 <= 0:
                continue
            v0 = [
                pt_diags[0].get(f"moment_{ax}{iS}", 0.0) / m0
                for ax in ("x", "y", "z")
            ]
            v1 = [
                pt_diags[-1].get(f"moment_{ax}{iS}", 0.0) / m1
                for ax in ("x", "y", "z")
            ]
            speed0 = math.sqrt(sum(c * c for c in v0))
            dv = math.sqrt(sum((a - b) ** 2 for a, b in zip(v1, v0)))
            if speed0 > 1e-30 and dv / speed0 >= min_velocity_change:
                got_change = True
                break
        if not got_change:
            passed = False
            reasons.append(
                f"no active species shows a mean-velocity change >= "
                f"{min_velocity_change:g} (relative); field gather may be "
                "silently disabled"
            )

    if passed:
        logger.debug("Test-Particle Tracer Output: PASSED")
        return True, "Passed"
    return False, "; ".join(reasons)


class MissingDependency(Exception):
    """A validator needs a third-party Python package that is not installed."""

    def __init__(self, package):
        super().__init__(package)
        self.package = package


def missing_dependency(exc):
    """Return top-level package name if exc is for a third-party package, else None."""
    if not isinstance(exc, ImportError) or not exc.name:
        return None
    top = exc.name.split(".")[0]
    tests_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if (
        top == "tests"
        or os.path.isdir(os.path.join(tests_root, top))
        or os.path.isfile(os.path.join(tests_root, top + ".py"))
    ):
        return None
    return top


def _module_name_from_test_dir(test_name, test_dir=None):
    """Derive Python module path for validate.py (flat or grouped layout)."""
    if test_dir is None:
        test_dir = sel_mod.discover_family_dir(test_name)
    if test_dir is not None:
        rel = os.path.relpath(os.path.abspath(test_dir), build_mod.repo_root())
        parts = rel.replace("\\", "/").split("/")
        if parts and parts[0] == "tests":
            return ".".join(parts + ["validate"])
    return f"tests.{test_name}.validate"


def load_validator(test_name, test_dir=None):
    """Dynamically import the validate.py module for test_name (flat or grouped)."""
    module_name = _module_name_from_test_dir(test_name, test_dir=test_dir)
    pkg_name = module_name.rsplit(".", 1)[0]
    try:
        module = importlib.import_module(module_name)
    except ImportError as exc:
        if exc.name in (module_name, pkg_name):
            logger.debug("No per-test module %s; using generic check.", module_name)
            return None
        package = missing_dependency(exc)
        if package is not None:
            raise MissingDependency(package) from exc
        raise

    class _Validator:
        pass

    v = _Validator()
    v.validate_log = getattr(module, "validate_log", None)
    v.plot = getattr(module, "validate_plot", None)
    v.particle_tol = getattr(module, "PARTICLE_TOL", None)
    v.module = module
    return v


def _sync_shared_run_dir(run_dir=None):
    if run_dir is None:
        run_dir = RUN_DIR
    try:
        import tests.scripts.hybrid as _hyb
        _hyb.set_run_dir(run_dir)
    except ImportError:
        pass
    try:
        import tests.scripts.run_dir as _rd
        _rd.set_run_dir(run_dir)
    except ImportError:
        pass


def _sync_validator_run_dir(validator, run_dir=None):
    if run_dir is None:
        run_dir = RUN_DIR
    module = getattr(validator, "module", None) if validator else None
    setter = getattr(module, "set_run_dir", None)
    if callable(setter):
        setter(run_dir)


def set_worker_run_dir(run_dir):
    global RUN_DIR
    RUN_DIR = run_dir
    _sync_shared_run_dir(run_dir)


def _check_or_stage_references(
    case,
    dim,
    cap_steps,
    captured_streams,
    *,
    require_log_ref=False,
    no_log_ref=False,
    update_log_ref=False,
    validator_ran=False,
    staged_updates=None,
):
    """Compare captured final logs against .ref files or collect candidates for update."""
    if no_log_ref:
        return True, "Passed"

    profile = f"cap_{cap_steps}" if cap_steps is not None else "full"

    if cap_steps is None and case.physics_only_full:
        if not validator_ran:
            return (
                False,
                f"{case.case_id}: physics_only_full=true requires an independent "
                "validator to execute and pass",
            )
        if not case.cap_eligible:
            return (
                False,
                f"{case.case_id}: physics_only_full=true requires a capped baseline "
                "(cap_eligible must be true)",
            )
        cap_targets = logs_mod.resolve_ref_targets(case, dim, cap_steps=case.max_steps)
        for _, rel in cap_targets:
            if not os.path.isfile(os.path.join(case.test_dir, rel)):
                return (
                    False,
                    f"{case.case_id}: physics_only_full=true missing capped baseline {rel}",
                )
        return True, "Passed (physics-only full)"

    targets = logs_mod.resolve_ref_targets(case, dim, cap_steps=cap_steps)

    if update_log_ref:
        for stream, rel in targets:
            if stream not in captured_streams:
                return False, f"{case.case_id}: missing captured stream '{stream}'"
            raw_hdr, raw_row, _, _ = captured_streams[stream]
            if staged_updates is not None:
                staged_updates.append(
                    {
                        "family_dir": case.test_dir,
                        "ref_rel_path": rel,
                        "raw_header": raw_hdr,
                        "raw_row": raw_row,
                    }
                )
        return True, "Captured reference candidate"

    # Comparison mode
    for stream, rel in targets:
        ref_path = os.path.join(case.test_dir, rel)
        if not os.path.isfile(ref_path):
            if require_log_ref or (cap_steps is not None and cap_steps == case.max_steps):
                return False, f"{case.case_id}: missing required reference {rel}"
            logger.debug(
                "  [REF] %s not found (optional for local/custom-cap run); skipping ref check.",
                rel,
            )
            continue

        if stream not in captured_streams:
            return False, f"{case.case_id}: missing captured stream '{stream}' for {rel}"

        try:
            _, _, ref_cols, ref_map = logs_mod.parse_ref_file(ref_path)
        except logs_mod.RefError as exc:
            return False, str(exc)

        _, _, act_cols, act_map = captured_streams[stream]
        ok, msg, _ = logs_mod.compare_reference(
            case.case_id,
            dim,
            profile,
            stream,
            ref_cols,
            ref_map,
            act_cols,
            act_map,
            rtol=case.rtol,
            base_atol=case.atol,
            count_atol=case.count_atol,
            count_rtol=case.count_rtol,
            col_atol=case.col_atol,
            col_rtol=case.col_rtol,
            cap_steps=cap_steps,
        )
        if not ok:
            return False, msg

    return True, "Passed"


def _run_physics_validators(validator, run_dir, base_name, has_pt):
    """Run log, test-particle, and plot validators for a full-length run.

    Returns ``(ok, reason, validator_ran)``.
    """
    pic_diags = logs_mod.read_pic_log(run_dir)
    validator_ran = False

    if validator is not None and validator.validate_log is not None:
        val_res, reason = validator.validate_log(
            pic_diags=pic_diags, test_name=base_name
        )
        validator_ran = True
        if not val_res:
            return False, reason, validator_ran

    if validator is not None and validator.particle_tol and has_pt:
        pt_diags = logs_mod.read_pt_log(run_dir)
        pt_res, pt_reason = validate_test_particles(
            pt_diags, test_name=base_name, tol=validator.particle_tol
        )
        validator_ran = True
        if not pt_res:
            return False, f"test-particle check failed: {pt_reason}", validator_ran

    plot_validator = validator.plot if validator is not None else None
    if plot_validator is not None:
        plot_res, plot_reason = plot_validator(base_name)
        validator_ran = True
        if not plot_res:
            return False, f"plot check failed: {plot_reason}", validator_ran

    return True, "Passed", validator_ran


def _detect_pt_in_param(run_dir):
    active_param = os.path.join(run_dir, "PARAM.in")
    if not os.path.isfile(active_param):
        return False
    with open(active_param, "r", errors="ignore") as pf:
        ptext = pf.read()
    if "#PARTICLETRACKER" not in ptext:
        return False
    pt_block = ptext.split("#PARTICLETRACKER", 1)[1].splitlines()
    for ln in pt_block[1:]:
        ln_s = ln.strip()
        if not ln_s or ln_s.startswith("#"):
            continue
        return ln_s.startswith("T")
    return False


def run_case(
    case,
    nprocs,
    results,
    *,
    cap_steps=None,
    run_dir=None,
    require_log_ref=False,
    no_log_ref=False,
    update_log_ref=False,
    strict=False,
    strict_skips=False,
    dim=None,
    staged_updates=None,
    preflight_fn=None,
    load_validator_fn=None,
):
    """Execute one CaseSpec (full or capped), capture final logs, validate, and check refs."""
    if run_dir is None:
        run_dir = RUN_DIR
    if preflight_fn is None:
        preflight_fn = build_mod.preflight_check
    if load_validator_fn is None:
        load_validator_fn = load_validator
    if dim is None:
        dim = build_mod.configured_amrex_dim() or 3

    strict_deps = strict or require_log_ref or update_log_ref or strict_skips

    try:
        ok, preflight_reason, skip = preflight_fn(case.family, case=case)
    except TypeError:
        ok, preflight_reason, skip = preflight_fn(case.family)
    if not ok:
        is_dim_exclusion = bool(skip) and (dim not in case.supported_dims)
        if is_dim_exclusion:
            if not strict_skips:
                results.append(
                    (case.display_name, "SKIPPED", preflight_reason or "", 0.0, case.group, "build_exclusion")
                )
            else:
                logger.error(
                    "FAIL: %s unexpectedly skipped in strict mode (%s).",
                    case.display_name,
                    preflight_reason,
                )
                results.append(
                    (
                        case.display_name,
                        "FAILED",
                        f"unexpected skip in strict mode: {preflight_reason}",
                        0.0,
                        case.group,
                    )
                )
        elif skip:
            if strict_deps:
                logger.error(
                    "FAIL: %s missing required build feature in strict mode (%s).",
                    case.display_name,
                    preflight_reason,
                )
                results.append(
                    (
                        case.display_name,
                        "FAILED",
                        f"missing required build feature in strict mode: {preflight_reason}",
                        0.0,
                        case.group,
                    )
                )
            else:
                results.append(
                    (case.display_name, "SKIPPED", preflight_reason or "", 0.0, case.group, "missing_build_feature")
                )
        else:
            logger.warning("SKIP: %s cannot run with the configured build.", case.display_name)
            logger.warning(preflight_reason)
            results.append(
                (
                    case.display_name,
                    "FAILED",
                    f"build misconfigured: {preflight_reason}",
                    0.0,
                    case.group,
                )
            )
        return

    with open(case.param_file, "r", encoding="utf-8", errors="replace") as f:
        orig_param_text = f.read()

    if cap_steps is not None:
        try:
            eff_param_text = patch_param_for_cap(orig_param_text, cap_steps)
        except ValueError as exc:
            results.append(
                (case.display_name, "FAILED", f"capping error: {exc}", 0.0, case.group)
            )
            return
    else:
        eff_param_text = orig_param_text

    validator = None
    if cap_steps is None:
        try:
            validator = load_validator_fn(case.family, test_dir=case.test_dir)
        except MissingDependency as exc:
            if strict_deps:
                logger.error(
                    "FAIL: %s requires Python package '%s', which is not installed.",
                    case.display_name,
                    exc.package,
                )
                results.append(
                    (
                        case.display_name,
                        "FAILED",
                        f"missing required Python package '{exc.package}'",
                        0.0,
                        case.group,
                    )
                )
            else:
                logger.warning(
                    "SKIP: %s needs the Python package '%s', which is not installed.",
                    case.display_name,
                    exc.package,
                )
                results.append(
                    (
                        case.display_name,
                        "SKIPPED",
                        f"needs the Python package '{exc.package}'",
                        0.0,
                        case.group,
                        "missing_dependency",
                    )
                )
            return

    logger.info("")
    logger.info("=" * 50)
    if cap_steps is not None:
        logger.info("Starting test: %s [cap_%d]", case.display_name, cap_steps)
    else:
        logger.info("Starting test: %s", case.display_name)
    logger.info("=" * 50)
    t0 = time.time()

    try:
        _sync_shared_run_dir(run_dir)
        _sync_validator_run_dir(validator, run_dir)

        stdout, code = _run_fleks_only(
            case.test_dir, nprocs=nprocs, param_text=eff_param_text, run_dir=run_dir
        )
        dt = time.time() - t0
        if code != 0 or stdout is None:
            logger.error(
                "FAIL: %s execution failed with exit code %s (%.2fs)",
                case.display_name,
                code,
                dt,
            )
            results.append(
                (case.display_name, "FAILED", f"Execution failed (code {code})", dt, case.group)
            )
            return

        # Capture strict final-state logs BEFORE PostProc.pl or validator.validate_log
        # (restart and bc_wave move PC/plots and launch a second FLEKS run).
        need_ref_capture = (not no_log_ref) or (cap_steps is not None) or update_log_ref
        captured_streams = {}
        if need_ref_capture:
            try:
                final_cycle, final_time = logs_mod.parse_final_state(stdout)
                if cap_steps is not None and final_cycle != cap_steps:
                    raise logs_mod.RefError(
                        f"{case.case_id}: capped run stopped at cycle {final_cycle}, "
                        f"expected exact cap_steps={cap_steps}"
                    )
                for stream in case.streams:
                    captured_streams[stream] = logs_mod.capture_final_log(
                        run_dir,
                        stream,
                        expected_cycle=final_cycle,
                        expected_time=final_time,
                    )
            except logs_mod.RefError as exc:
                if require_log_ref or update_log_ref or cap_steps is not None:
                    dt = time.time() - t0
                    logger.error("%s: FAILED (%s) (%.2fs)", case.display_name, exc, dt)
                    results.append((case.display_name, "FAILED", str(exc), dt, case.group))
                    return
                logger.debug("  [REF] capture skipped/failed in optional mode: %s", exc)

        # Capped runs skip PostProc and full-duration physics validators.
        if cap_steps is not None:
            if update_log_ref:
                ver_ok, ver_msg = verify_capped_candidate(
                    case,
                    cap_steps,
                    nprocs,
                    orig_param_text,
                    captured_streams,
                    dim,
                )
                if not ver_ok:
                    dt = time.time() - t0
                    logger.error(
                        "%s [cap_%d]: FAILED independent parity check (%s) (%.2fs)",
                        case.display_name,
                        cap_steps,
                        ver_msg,
                        dt,
                    )
                    results.append(
                        (
                            case.display_name,
                            "FAILED",
                            f"capped parity verification failed: {ver_msg}",
                            dt,
                            case.group,
                        )
                    )
                    return
            ref_ok, ref_msg = _check_or_stage_references(
                case,
                dim,
                cap_steps,
                captured_streams,
                require_log_ref=require_log_ref,
                no_log_ref=no_log_ref,
                update_log_ref=update_log_ref,
                validator_ran=False,
                staged_updates=staged_updates,
            )
            dt = time.time() - t0
            if not ref_ok:
                logger.error("%s: FAILED (%s) (%.2fs)", case.display_name, ref_msg, dt)
                results.append((case.display_name, "FAILED", ref_msg, dt, case.group))
            else:
                logger.info("%s [cap_%d]: CAPPED (%.2fs)", case.display_name, cap_steps, dt)
                results.append(
                    (case.display_name, "CAPPED", f"capped at step {cap_steps}", dt, case.group)
                )
            return

        # Full run: PostProc + physics validators
        if case.postproc:
            _run_postproc(run_dir)

        val_ok, val_reason, validator_ran = _run_physics_validators(
            validator, run_dir, case.base_name, has_pt=("pt" in case.streams)
        )
        if not val_ok:
            dt = time.time() - t0
            logger.error("%s: FAILED (%s) (%.2fs)", case.display_name, val_reason, dt)
            results.append((case.display_name, "FAILED", val_reason, dt, case.group))
            return

        # Reference check (using streams captured before validator ran)
        ref_ok, ref_msg = _check_or_stage_references(
            case,
            dim,
            None,
            captured_streams,
            require_log_ref=require_log_ref,
            no_log_ref=no_log_ref,
            update_log_ref=update_log_ref,
            validator_ran=validator_ran,
            staged_updates=staged_updates,
        )
        dt = time.time() - t0
        if not ref_ok:
            logger.error("%s: FAILED (%s) (%.2fs)", case.display_name, ref_msg, dt)
            results.append((case.display_name, "FAILED", ref_msg, dt, case.group))
        else:
            logger.info("%s: PASSED (%.2fs)", case.display_name, dt)
            results.append((case.display_name, "PASSED", "Passed", dt, case.group))

    except ImportError as exc:
        dt = time.time() - t0
        package = missing_dependency(exc)
        if package is None:
            raise
        if strict_deps:
            logger.error(
                "FAIL: %s requires Python package '%s', which is not installed. (%.2fs)",
                case.display_name,
                package,
                dt,
            )
            results.append(
                (
                    case.display_name,
                    "FAILED",
                    f"missing required Python package '{package}'",
                    dt,
                    case.group,
                )
            )
        else:
            logger.warning(
                "SKIP: %s needs the Python package '%s', which is not installed. (%.2fs)",
                case.display_name,
                package,
                dt,
            )
            results.append(
                (
                    case.display_name,
                    "SKIPPED",
                    f"needs the Python package '{package}'",
                    dt,
                    case.group,
                    "missing_dependency",
                )
            )
    finally:
        logger.debug("  Cleaning up output for %s...", case.display_name)
        cleanup_run_dir(run_dir)


def _parse_session1_blocks(param_text):
    """Split session 1 (before #RUN) into (cmd_or_None, lines) blocks."""
    lines = param_text.splitlines()
    session1_lines = []
    has_later_session = False
    for i, ln in enumerate(lines):
        s = ln.strip()
        if s.startswith("#") and not s.startswith("##"):
            cmd = s.split()[0].upper()
            if cmd == "#RUN":
                rest = [l for l in lines[i + 1:] if l.strip()]
                if rest:
                    has_later_session = True
                break
        session1_lines.append(ln)

    blocks = []
    cur_cmd = None
    cur_lines = []
    for ln in session1_lines:
        s = ln.strip()
        if s.startswith("#") and not s.startswith("##"):
            if cur_cmd is not None or cur_lines:
                blocks.append((cur_cmd, cur_lines))
            cur_cmd = s.split()[0].upper()
            cur_lines = [ln]
        else:
            cur_lines.append(ln)
    if cur_cmd is not None or cur_lines:
        blocks.append((cur_cmd, cur_lines))
    return blocks, has_later_session


def patch_param_for_cap(param_text, max_steps):
    """In-memory patcher for slow-deck capping.

    Preserves the original TimeMax so a capped run can never extend a
    time-limited simulation past its original endpoint, and statically rejects
    caps that reach or exceed fixed-dt TimeMax/dt or MaxIter endpoints.
    """
    if not isinstance(max_steps, int) or isinstance(max_steps, bool) or max_steps <= 0:
        raise ValueError(f"max_steps must be a positive integer, got {max_steps!r}")

    blocks, has_later_session = _parse_session1_blocks(param_text)
    if has_later_session:
        raise ValueError("Cannot cap a multi-session (#RUN) deck without explicit justification")

    # Inspect original #STOP in session 1
    orig_time_max_str = "-1.0"
    orig_time_max = -1.0
    stop_blocks = [bl for cmd, bl in blocks if cmd == "#STOP"]
    if stop_blocks:
        first_stop_vals = [l.strip().split()[0] for l in stop_blocks[0][1:] if l.strip()]
        if first_stop_vals:
            try:
                orig_max_iter = int(first_stop_vals[0])
                if orig_max_iter > 0 and orig_max_iter <= max_steps:
                    raise ValueError(
                        f"Deck already stops at MaxIter={orig_max_iter} <= cap {max_steps}; "
                        "capping must never extend a short test"
                    )
            except ValueError as exc:
                if "never extend" in str(exc):
                    raise
        if len(first_stop_vals) >= 2:
            try:
                orig_time_max = float(first_stop_vals[1])
                orig_time_max_str = first_stop_vals[1]
            except ValueError:
                orig_time_max = -1.0
                orig_time_max_str = "-1.0"

    # Reject fixed-dt decks whose TimeMax finishes at or before max_steps
    if orig_time_max > 0.0:
        for cmd, bl in blocks:
            if cmd == "#TIMESTEPPING":
                vals = [l.strip().split()[0] for l in bl[1:] if l.strip()]
                if len(vals) >= 2 and vals[0].upper() == "T":
                    try:
                        dt_fixed = float(vals[1])
                        if dt_fixed > 0.0:
                            est_steps = int(round(orig_time_max / dt_fixed))
                            if max_steps >= est_steps:
                                raise ValueError(
                                    f"Deck already reaches TimeMax={orig_time_max_str} in "
                                    f"~{est_steps} steps <= cap {max_steps}; capping must "
                                    "never extend a time-limited test"
                                )
                    except ValueError as exc:
                        if "never extend" in str(exc):
                            raise
                break

    # Check disabled #SAVELOG
    for cmd, bl in blocks:
        if cmd == "#SAVELOG":
            vals = [l.strip().split()[0] for l in bl[1:] if l.strip()]
            if len(vals) >= 2:
                try:
                    if int(vals[0]) <= 0 and int(vals[1]) <= 0:
                        raise ValueError("Cannot cap deck with disabled #SAVELOG")
                except ValueError as exc:
                    if "disabled #SAVELOG" in str(exc):
                        raise

    kept = []
    for cmd, bl in blocks:
        if cmd in ("#SAVEPLOT", "#SAVEIDL", "#SAVERESTART", "#STOP"):
            continue
        kept.append("\n".join(bl))

    stop_block = (
        f"#STOP\n"
        f"{max_steps:<24d}MaxIter\n"
        f"{orig_time_max_str:<24s}TimeMax"
    )
    kept.append(stop_block)
    return "\n".join(kept).rstrip("\n") + "\n"


def build_unmodified_probe_param(orig_param_text, cap_steps):
    """Build a probe deck keeping original #SAVEPLOT/#SAVERESTART/TimeMax intact.

    Used during --update-log-ref for capped cases to verify that stripping
    plot/restart blocks and capping at *cap_steps* produces the exact same
    state as the unmodified simulation at cycle *cap_steps*.
    """
    blocks, has_later_session = _parse_session1_blocks(orig_param_text)
    if has_later_session:
        raise ValueError("Cannot build unmodified probe for multi-session deck")

    orig_time_max_str = "-1.0"
    stop_blocks = [bl for cmd, bl in blocks if cmd == "#STOP"]
    if stop_blocks:
        vals = [l.strip().split()[0] for l in stop_blocks[0][1:] if l.strip()]
        if len(vals) >= 2:
            orig_time_max_str = vals[1]

    kept = []
    for cmd, bl in blocks:
        if cmd == "#STOP":
            continue
        kept.append("\n".join(bl))

    kept.append(
        f"#STOP\n"
        f"{cap_steps:<24d}MaxIter\n"
        f"{orig_time_max_str:<24s}TimeMax"
    )
    return "\n".join(kept).rstrip("\n") + "\n"


def verify_capped_candidate(
    case, cap_steps, nprocs, orig_param_text, capped_captured_streams, dim
):
    """Verify a capped reference candidate against an unmodified-schedule run at cap_steps.

    Returns ``(ok: bool, message: str)``.
    """
    import tempfile

    try:
        probe_param = build_unmodified_probe_param(orig_param_text, cap_steps)
    except ValueError as exc:
        return False, str(exc)

    with tempfile.TemporaryDirectory(prefix="fleks_cap_verify_") as probe_dir:
        stdout, code = _run_fleks_only(
            case.test_dir, nprocs=nprocs, param_text=probe_param, run_dir=probe_dir
        )
        if code != 0 or stdout is None:
            return False, f"unmodified-schedule probe exited with code {code}"

        try:
            probe_cycle, probe_time = logs_mod.parse_final_state(stdout)
        except logs_mod.RefError as exc:
            return False, f"unmodified-schedule probe completion error: {exc}"

        if probe_cycle != cap_steps:
            return (
                False,
                f"unmodified-schedule probe stopped at cycle {probe_cycle} != cap_steps={cap_steps} "
                "(original TimeMax may be shorter than cap)",
            )

        profile = f"cap_{cap_steps}"
        for stream in case.streams:
            if stream not in capped_captured_streams:
                return False, f"missing capped stream '{stream}'"
            try:
                _, _, probe_cols, probe_map = logs_mod.capture_final_log(
                    probe_dir,
                    stream,
                    expected_cycle=probe_cycle,
                    expected_time=probe_time,
                )
            except logs_mod.RefError as exc:
                return False, f"unmodified-schedule probe log error: {exc}"

            _, _, cap_cols, cap_map = capped_captured_streams[stream]
            ok, msg, _ = logs_mod.compare_reference(
                case.case_id,
                dim,
                profile,
                stream,
                probe_cols,
                probe_map,
                cap_cols,
                cap_map,
                rtol=case.rtol,
                base_atol=case.atol,
                count_atol=case.count_atol,
                count_rtol=case.count_rtol,
                col_atol=case.col_atol,
                col_rtol=case.col_rtol,
                cap_steps=cap_steps,
            )
            if not ok:
                return (
                    False,
                    f"capped run diverged from unmodified schedule at step {cap_steps}: {msg}",
                )

    return True, "Parity verified against unmodified schedule"


def _worker_execute_case(task):
    """Worker task executing one (CaseSpec, cap_steps) in a subprocess."""
    (
        idx,
        case,
        cap_steps,
        nprocs,
        dim,
        require_log_ref,
        no_log_ref,
        update_log_ref,
        strict_mode,
        strict_skips,
        queue,
        verbose,
        base_run_dir,
    ) = task
    slot = queue.get()
    worker_dir = f"{base_run_dir}_w{slot}"

    log_stream = io.StringIO()
    handler = logging.StreamHandler(log_stream)
    handler.setFormatter(logging.Formatter("%(message)s"))
    worker_logger = logging.getLogger()
    worker_logger.setLevel(logging.DEBUG if verbose else logging.INFO)
    worker_logger.handlers = [handler]

    set_worker_run_dir(worker_dir)

    res = []
    staged = []
    try:
        run_case(
            case,
            nprocs,
            res,
            cap_steps=cap_steps,
            run_dir=worker_dir,
            require_log_ref=require_log_ref,
            no_log_ref=no_log_ref,
            update_log_ref=update_log_ref,
            strict=strict_mode,
            strict_skips=strict_skips,
            dim=dim,
            staged_updates=staged,
        )
    except Exception as e:
        res.append(
            (case.display_name, "FAILED", f"Worker execution error: {e}", 0.0, case.group)
        )
        import traceback
        traceback.print_exc(file=log_stream)
    finally:
        cleanup_run_dir(worker_dir)
        queue.put(slot)

    return idx, res, staged, log_stream.getvalue()
