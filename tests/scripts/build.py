"""Build-configuration probes and pre-flight checks for standalone FLEKS tests."""
import os
import re

# Tests that exercise the Exosphere ionization source (-u=Exo).
EXO_SOURCE_TESTS = {
    "reactions",
    "exosphere",
}

# Tests that require AMR (nLevMax >= 2).
AMR_TESTS = {
    "amr_divb", "amr_dive_inflow", "amr_equilibrium", "dynamic_amr", "lightwave",
    "particle_tracker", "reconnection_amr", "wave_amr_3d", "constantppv",
}

# Tests needing a true-3D AMReX library (real z-grid, nCellZ > 1).
AMREX3D_TESTS = {
    "amr_divb", "amr_dive_inflow", "lightwave", "particle_tracker",
    "wave_amr_3d", "exosphere", "ionosphereemission", "constantppv", "mi",
}

# Tests requiring the self-contained MI coupling module (-mi).
MI_COUPLING_TESTS = {"mi"}

# Tests needing a true-2D AMReX library (built with -amrex2d).
AMREX2D_TESTS = {"body", "body_rarefaction", "openboundary"}

# Tests excluded from the 2D suite.
AMREX2D_EXCLUDED_TESTS = {
    "reactions",
}


def repo_root():
    """Return the FLEKS repository root directory."""
    from tests.scripts.repo import find_repo_root
    return find_repo_root(__file__)


def _read_amrex_spacedim(path):
    """Return AMREX_SPACEDIM from an AMReX_Config.H file, or None.

    Robust to a broken "InstallDir" symlink (which GitHub Actions cache does not
    reliably preserve): even if InstallDir/... is unreadable, we can still read
    the dimension-specific InstallDir2D/ or InstallDir3D/ directory directly.
    """
    try:
        with open(path, "r") as f:
            content = f.read()
    except (OSError, IOError):
        return None
    m = re.search(r"#define\s+AMREX_SPACEDIM\s+(\d+)", content)
    return int(m.group(1)) if m else None


def configured_amrex_dim():
    """AMReX dimension (2 or 3) the binary was built with, or None."""
    root = repo_root()
    layouts = [
        os.path.normpath(os.path.join(root, "util", "AMREX")),
        os.path.normpath(os.path.join(root, "..", "..", "util", "AMREX")),
    ]
    makefile_def = os.path.join(root, "Makefile.def")
    if os.path.isfile(makefile_def):
        try:
            with open(makefile_def, "r") as f:
                for line in f:
                    m = re.match(r"^\s*-?include\s+(\S+/Makefile\.def)\s*$", line)
                    if m:
                        inc_path = m.group(1)
                        if not os.path.isabs(inc_path):
                            inc_path = os.path.join(root, inc_path)
                        inc_path = os.path.normpath(inc_path)
                        if not os.path.isfile(inc_path):
                            continue
                        extra = os.path.normpath(
                            os.path.join(os.path.dirname(inc_path), "util", "AMREX")
                        )
                        layouts = [extra] + [p for p in layouts if p != extra]
                        break
        except (OSError, IOError):
            pass
    for base in layouts:
        for sub in ("InstallDir", "InstallDir3D", "InstallDir2D"):
            dim = _read_amrex_spacedim(
                os.path.join(base, sub, "include", "AMReX_Config.H")
            )
            if dim is not None:
                return dim
    return None


def configured_user_source_is_exo():
    """Return True if include/UserSource.h is the Exo source."""
    path = os.path.join(repo_root(), "include", "UserSource.h")
    if not os.path.isfile(path):
        path = "include/UserSource.h"
    try:
        with open(path, "r") as f:
            content = f.read()
    except (OSError, IOError):
        return False
    if "_EXOSOURCE_H_" in content or "useFluidSource = true" in content:
        return True
    return False


def configured_nlevmax():
    """Return the configured nLevMax from include/Constants.h (int) or None."""
    path = os.path.join(repo_root(), "include", "Constants.h")
    if not os.path.isfile(path):
        path = "include/Constants.h"
    try:
        with open(path, "r") as f:
            content = f.read()
    except (OSError, IOError):
        return None
    m = re.search(r"nLevMax\s*=\s*(\d+)", content)
    return int(m.group(1)) if m else None


def configured_mi_coupling():
    """Return True if MI coupling (-mi) is enabled in src/Makefile."""
    try:
        with open(os.path.join(repo_root(), "src", "Makefile"), "r") as f:
            content = f.read()
    except (OSError, IOError):
        return False
    return bool(re.search(r"^\s*USE_MI_COUPLING\s*=\s*yes\b", content, re.M))


def _load_manifest_requirements(test_name):
    """Read (requires_set, required_dim_or_None, exclude_dims_set) from test.toml.

    Returns None if no test.toml exists for *test_name* (e.g. when running
    capture_memory.py against an older flat base tree without manifests).
    """
    try:
        import tomllib
    except ImportError:  # pragma: no cover
        import tomli as tomllib  # type: ignore

    tests_dir = os.path.join(repo_root(), "tests")
    candidates = [os.path.join(tests_dir, test_name, "test.toml")]
    if os.path.isdir(tests_dir):
        for entry in os.listdir(tests_dir):
            cand = os.path.join(tests_dir, entry, test_name, "test.toml")
            if os.path.isfile(cand):
                candidates.insert(0, cand)
                break

    for path in candidates:
        if os.path.isfile(path):
            try:
                with open(path, "rb") as f:
                    raw = tomllib.load(f)
            except OSError:
                return None
            reqs = set(raw.get("requires", []))
            dim_str = raw.get("dim", "both")
            req_dim = 2 if dim_str == "2d" else (3 if dim_str == "3d" else None)
            ex_dims = set()
            for d in raw.get("exclude_dim", []):
                if d == "2d":
                    ex_dims.add(2)
                elif d == "3d":
                    ex_dims.add(3)
            return reqs, req_dim, ex_dims
    return None


def preflight_check(
    test_name,
    *,
    case=None,
    is_exo_fn=None,
    nlevmax_fn=None,
    amrex_dim_fn=None,
    mi_coupling_fn=None,
):
    """Fail fast if the configured binary cannot run `test_name` or `case`.

    When a resolved ``CaseSpec`` is provided (either as ``case`` or directly
    as ``test_name``), its resolved per-variant ``requires`` and
    ``supported_dims`` are checked directly. Otherwise, falls back to the
    family's ``test.toml`` (or the legacy hardcoded sets when no manifest
    exists, e.g. older flat checkouts in memory_test.yml).

    Returns (ok, reason, skip).  ok=False means do not run: skip=True -> record
    as SKIPPED (needs a different AMReX dimension); skip=False -> FAILED.
    """
    is_exo_fn = is_exo_fn or configured_user_source_is_exo
    nlevmax_fn = nlevmax_fn or configured_nlevmax
    amrex_dim_fn = amrex_dim_fn or configured_amrex_dim
    mi_coupling_fn = mi_coupling_fn or configured_mi_coupling

    if (
        case is None
        and hasattr(test_name, "family")
        and hasattr(test_name, "requires")
        and hasattr(test_name, "supported_dims")
    ):
        case = test_name

    if case is not None:
        label = getattr(case, "case_id", getattr(case, "family", str(test_name)))
        reqs = set(case.requires)
        needs_mi = "mi" in reqs
        needs_exo = "exo" in reqs
        needs_amr = "amr" in reqs
        supported = set(case.supported_dims)
        if supported == {2}:
            required, ex_dims = 2, set()
        elif supported == {3}:
            required, ex_dims = 3, set()
        elif supported == {2, 3}:
            required, ex_dims = None, set()
        else:
            required, ex_dims = None, {2, 3}
    else:
        label = test_name
        manifest_req = _load_manifest_requirements(test_name)
        if manifest_req is not None:
            reqs, required, ex_dims = manifest_req
            needs_mi = "mi" in reqs
            needs_exo = "exo" in reqs
            needs_amr = "amr" in reqs
        else:
            needs_mi = test_name in MI_COUPLING_TESTS
            needs_exo = test_name in EXO_SOURCE_TESTS
            needs_amr = test_name in AMR_TESTS
            required = 2 if test_name in AMREX2D_TESTS else (3 if test_name in AMREX3D_TESTS else None)
            ex_dims = {2} if test_name in AMREX2D_EXCLUDED_TESTS else set()

    dim = amrex_dim_fn()
    if required is not None:
        if dim is None:
            return False, (
                f"Test '{label}' needs a {required}D AMReX library, but the "
                "configured AMReX dimension could not be determined "
                "(util/AMREX/InstallDir/include/AMReX_Config.H missing).\n"
                f"  Rebuild with:  ./Config.pl -amrex{required}d -lev=2 -u=Exo && make"
            ), False
        if dim != required:
            return False, f"needs a {required}D AMReX library (binary is {dim}D)", True

    if dim in ex_dims:
        return False, f"not part of the {dim}D AMReX suite", True

    if needs_mi and not mi_coupling_fn():
        return False, "requires -mi build (./Config.pl -amrex3d -mi)", True
    if needs_exo and not is_exo_fn():
        return False, (
            f"Test '{label}' needs the Exosphere user source, but "
            "include/UserSource.h is the default empty source.\n"
            "  Rebuild with:  ./Config.pl -lev=2 -u=Exo && make"
        ), False

    if needs_amr:
        nlev = nlevmax_fn()
        if nlev is None:
            return False, (
                f"Test '{label}' needs AMR (nLevMax >= 2), but "
                "include/Constants.h could not be read.\n"
                "  Rebuild with:  ./Config.pl -lev=2 -u=Exo && make"
            ), False
        if nlev < 2:
            return False, (
                f"Test '{label}' needs AMR (nLevMax >= 2), but the "
                f"binary is configured with nLevMax = {nlev}.\n"
                "  Rebuild with:  ./Config.pl -lev=2 -u=Exo && make"
            ), False

    return True, None, False
