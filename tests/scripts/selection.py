"""Test discovery, declarative TOML catalogue, and suite/dimension selection."""
from dataclasses import dataclass, field
import glob
import math
import os
import re

try:
    import tomllib
except ImportError:  # pragma: no cover - Python < 3.11 fallback
    import tomli as tomllib  # type: ignore

from tests.scripts import build as build_mod

# Valid logical groups (matching the 10-group taxonomy).
VALID_GROUPS = (
    "basic",
    "waves",
    "instability",
    "hybrid",
    "amr",
    "boundary",
    "sources",
    "planetary",
    "particle_tracker",
    "applications",
)

IGNORED_DIRS = {
    "performance",
    "run_test",
    "scripts",
    "runner_tests",
    "gpu",
    "__pycache__",
}

# Variants excluded from the default local run unless --all / --include-expensive
# or explicit --test=NAME.VARIANT is given.
EXPENSIVE_VARIANTS = {
    "reconnection.fadeev_hybrid",
    "reconnection.fadeev_hybrid_long",
    "reconnection.fadeev_pic",
    "reconnection.gem_hybrid",
    "reconnection.gem_pic",
    "reconnection.asym_pic",
    "beam.instability",
    "iaw.landau",
}

ALLOWED_FAMILY_KEYS = {
    "group",
    "requires",
    "dim",
    "exclude_dim",
    "benchmark",
    "smoke_3d",
    "slow",
    "postproc",
    "cases",
}

ALLOWED_CASE_KEYS = {
    "description",
    "slow",
    "max_steps",
    "cap_eligible",
    "benchmark",
    "smoke_3d",
    "requires",
    "dim",
    "exclude_dim",
    "streams",
    "postproc",
    "rtol",
    "atol",
    "count_atol",
    "count_rtol",
    "col_atol",
    "col_rtol",
    "physics_only_full",
    "physics_only_reason",
}

VALID_REQUIRES = {"exo", "amr", "mi"}
VALID_DIMS = {"2d", "3d", "both"}
VALID_STREAMS = {"pic", "pt"}
VALID_SUITES = {"default", "regression", "verification", "benchmark", "all"}


class CatalogError(ValueError):
    """Raised when a family manifest or catalogue violates schema/invariants."""


@dataclass
class CaseSpec:
    family: str
    variant: str
    group: str
    test_dir: str
    param_file: str
    display_name: str
    base_name: str
    requires: tuple = ()
    supported_dims: tuple = (2, 3)
    dim_home: int = 2
    smoke_3d: bool = False
    benchmark: bool = False
    slow: bool = False
    max_steps: int = 50
    cap_eligible: bool = True
    postproc: bool = True
    streams: tuple = ("pic",)
    description: str = ""
    rtol: float = 1e-6
    atol: float = 1e-12
    count_atol: int = 0
    count_rtol: float = 0.0
    col_atol: dict = field(default_factory=dict)
    col_rtol: dict = field(default_factory=dict)
    physics_only_full: bool = False
    physics_only_reason: str = ""
    ncell_z: int = 1
    multi_session: bool = False

    @property
    def case_id(self):
        return f"{self.family}.{self.variant}"


@dataclass
class FamilySpec:
    name: str
    group: str
    test_dir: str
    requires: tuple = ()
    supported_dims: tuple = (2, 3)
    cases: list = field(default_factory=list)


def variant_token_from_path(param_file):
    """Map PARAM.in -> 'full', PARAM.in.<suffix> -> '<suffix>' verbatim."""
    base = os.path.basename(param_file)
    if not base.startswith("PARAM.in"):
        raise CatalogError(f"Not a PARAM.in file: {param_file}")
    suffix = base[len("PARAM.in"):]
    if not suffix:
        return "full"
    if not suffix.startswith("."):
        raise CatalogError(f"Unexpected PARAM filename without dot separator: {param_file}")
    return suffix[1:]


def discover_tests(tests_dir="tests"):
    """Return a sorted list of (test_dir, name) for directories with any
    PARAM.in variant, supporting both flat (tests/<family>) and grouped
    (tests/<group>/<family>) layouts.
    """
    if not os.path.isdir(tests_dir):
        return []

    found = {}
    for entry in sorted(os.listdir(tests_dir)):
        if entry in IGNORED_DIRS or entry.startswith("."):
            continue
        path = os.path.join(tests_dir, entry)
        if not os.path.isdir(path):
            continue
        if glob.glob(os.path.join(path, "PARAM.in*")):
            if entry in found:
                raise CatalogError(
                    f"Duplicate family '{entry}' at {found[entry]} and {path}"
                )
            found[entry] = path
        elif entry in VALID_GROUPS:
            for sub in sorted(os.listdir(path)):
                if sub in IGNORED_DIRS or sub.startswith("."):
                    continue
                sub_path = os.path.join(path, sub)
                if os.path.isdir(sub_path) and glob.glob(
                    os.path.join(sub_path, "PARAM.in*")
                ):
                    if sub in found:
                        raise CatalogError(
                            f"Duplicate family '{sub}' at {found[sub]} and {sub_path}"
                        )
                    found[sub] = sub_path

    return [(found[name], name) for name in sorted(found)]


def discover_family_dir(family_name, tests_dir="tests"):
    """Locate a family directory whether flat (tests/<name>) or grouped."""
    direct = os.path.join(tests_dir, family_name)
    if os.path.isdir(direct) and glob.glob(os.path.join(direct, "PARAM.in*")):
        return direct
    for grp in VALID_GROUPS:
        cand = os.path.join(tests_dir, grp, family_name)
        if os.path.isdir(cand) and glob.glob(os.path.join(cand, "PARAM.in*")):
            return cand
    return None


def is_expensive(name, variant_token, test_dir=None):
    """Check whether a test variant is marked as expensive (legacy + .expensive)."""
    full_token = f"{name}.{variant_token}"
    if full_token in EXPENSIVE_VARIANTS or name in EXPENSIVE_VARIANTS:
        return True
    if test_dir is not None:
        expensive_marker = os.path.join(test_dir, ".expensive")
        if os.path.isfile(expensive_marker):
            try:
                with open(expensive_marker) as f:
                    marked = [
                        ln.strip()
                        for ln in f
                        if ln.strip() and not ln.startswith("#")
                    ]
                if not marked or variant_token in marked or name in marked:
                    return True
            except Exception:
                return True
    return False


def _inspect_param_file(param_file):
    """Inspect a PARAM.in deck for nCellZ, PIC/PT streams, and #RUN sessions."""
    with open(param_file, "r", errors="replace") as f:
        lines = f.read().splitlines()

    blocks = []
    cur_cmd = None
    cur_lines = []
    for ln in lines:
        s = ln.strip()
        if s.startswith("#") and not s.startswith("##"):
            if cur_cmd is not None:
                blocks.append((cur_cmd, cur_lines))
            cur_cmd = s.split()[0].upper()
            cur_lines = []
        elif cur_cmd is not None:
            cur_lines.append(ln)
    if cur_cmd is not None:
        blocks.append((cur_cmd, cur_lines))

    def _first_val(cmd):
        for c, bl in blocks:
            if c == cmd:
                for l in bl:
                    s = l.strip()
                    if s:
                        return s.split()[0]
        return None

    ncell_z = None
    for c, bl in blocks:
        if c == "#NCELL":
            vals = [l.strip().split()[0] for l in bl if l.strip()]
            if len(vals) >= 3:
                try:
                    ncell_z = int(vals[2])
                except ValueError:
                    ncell_z = None
            break

    use_pic = (_first_val("#PIC") or "T").upper() != "F"
    use_pt = (_first_val("#PARTICLETRACKER") or "F").upper() == "T"
    streams = []
    if use_pic:
        streams.append("pic")
    if use_pt:
        streams.append("pt")
    if not streams:
        streams = ["pic"]

    n_runs = sum(1 for c, _ in blocks if c == "#RUN")
    return {
        "ncell_z": ncell_z,
        "streams": tuple(streams),
        "multi_session": n_runs > 0,
    }


def _display_and_base_name(family, param_file):
    """Compute legacy display_name and base_name for a PARAM file."""
    if family == "freestream":
        freestream_map = {
            "PARAM.in.full": ("FREESTREAM (FULL PIC GMRES)", "freestream_full"),
            "PARAM.in.upwind": ("FREESTREAM (FULL PIC UPWIND)", "freestream_upwind"),
            "PARAM.in.hybrid": ("FREESTREAM (HYBRID HALL-OFF)", "freestream_hybrid"),
            "PARAM.in.hybrid_2d": ("FREESTREAM (HYBRID 2D INFLOW)", "freestream_hybrid_2d"),
            "PARAM.in.hybrid_inflow": (
                "FREESTREAM (HYBRID INFLOW LAYER)",
                "freestream_hybrid_inflow",
            ),
        }
        bn = os.path.basename(param_file)
        if bn in freestream_map:
            return freestream_map[bn]

    suffix = os.path.basename(param_file)[len("PARAM.in"):]
    if not suffix:
        return family.upper(), family
    tag = suffix.lstrip(".").upper()
    return f"{family.upper()} ({tag})", f"{family}{suffix.replace('.', '_')}"


def _supported_dims_from_spec(dim_str, exclude_dims):
    if dim_str not in VALID_DIMS:
        raise CatalogError(f"Invalid dim '{dim_str}' (expected one of {sorted(VALID_DIMS)})")
    if dim_str == "2d":
        dims = {2}
    elif dim_str == "3d":
        dims = {3}
    else:
        dims = {2, 3}
    for ex in exclude_dims:
        if ex == "2d":
            dims.discard(2)
        elif ex == "3d":
            dims.discard(3)
        else:
            raise CatalogError(f"Invalid exclude_dim entry '{ex}'")
    if not dims:
        raise CatalogError(f"Conflicting dim='{dim_str}' and exclude_dim={exclude_dims}")
    return tuple(sorted(dims))


def _check_positive_int(val, label):
    if not isinstance(val, int) or isinstance(val, bool) or val <= 0:
        raise CatalogError(f"{label} must be a positive integer, got {val!r}")


def _check_nonneg_float(val, label):
    if (
        not isinstance(val, (int, float))
        or isinstance(val, bool)
        or not math.isfinite(val)
        or val < 0
    ):
        raise CatalogError(f"{label} must be a finite nonnegative number, got {val!r}")


def load_family_spec(test_dir, family_name):
    """Load a family's decks and optional/required test.toml manifest."""
    param_files = sorted(glob.glob(os.path.join(test_dir, "PARAM.in*")))
    if not param_files:
        raise CatalogError(f"No PARAM.in* files found in {test_dir}")

    # Preserve freestream's canonical ordering if present
    if family_name == "freestream":
        order = [
            "PARAM.in.full",
            "PARAM.in.upwind",
            "PARAM.in.hybrid",
            "PARAM.in.hybrid_2d",
            "PARAM.in.hybrid_inflow",
        ]
        by_bn = {os.path.basename(p): p for p in param_files}
        ordered = [by_bn[k] for k in order if k in by_bn]
        rest = [p for p in param_files if os.path.basename(p) not in order]
        param_files = ordered + rest

    # Check variant token collisions (e.g. bare PARAM.in and PARAM.in.full)
    seen_tokens = {}
    for pf in param_files:
        tok = variant_token_from_path(pf)
        if tok in seen_tokens:
            raise CatalogError(
                f"Variant token collision '{tok}' in {test_dir}: "
                f"{os.path.basename(seen_tokens[tok])} vs {os.path.basename(pf)}"
            )
        seen_tokens[tok] = pf

    manifest_path = os.path.join(test_dir, "test.toml")
    if os.path.isfile(manifest_path):
        with open(manifest_path, "rb") as f:
            raw = tomllib.load(f)
    else:
        raw = {}

    unknown_top = set(raw.keys()) - ALLOWED_FAMILY_KEYS
    if unknown_top:
        raise CatalogError(
            f"{manifest_path}: unknown top-level keys: {sorted(unknown_top)}"
        )

    group = raw.get("group", "other")
    if os.path.isfile(manifest_path) and group not in VALID_GROUPS:
        raise CatalogError(
            f"{manifest_path}: invalid group '{group}' (expected one of {VALID_GROUPS})"
        )

    fam_requires = raw.get("requires", [])
    if not isinstance(fam_requires, list) or not all(
        isinstance(r, str) and r in VALID_REQUIRES for r in fam_requires
    ):
        raise CatalogError(f"{manifest_path}: invalid requires={fam_requires!r}")

    fam_dim = raw.get("dim", "both")
    fam_exclude_dim = raw.get("exclude_dim", [])
    if not isinstance(fam_exclude_dim, list):
        raise CatalogError(f"{manifest_path}: exclude_dim must be a list")
    fam_supported_dims = _supported_dims_from_spec(fam_dim, fam_exclude_dim)

    fam_benchmark = raw.get("benchmark", [])
    fam_smoke_3d = raw.get("smoke_3d", [])
    fam_slow = raw.get("slow", [])
    for list_name, vals in (
        ("benchmark", fam_benchmark),
        ("smoke_3d", fam_smoke_3d),
        ("slow", fam_slow),
    ):
        if not isinstance(vals, list) or not all(isinstance(v, str) for v in vals):
            raise CatalogError(f"{manifest_path}: {list_name} must be a list of strings")
        for v in vals:
            if v not in seen_tokens:
                raise CatalogError(
                    f"{manifest_path}: {list_name} references unknown variant '{v}' "
                    f"(available: {sorted(seen_tokens)})"
                )

    fam_postproc = raw.get("postproc", True)
    if not isinstance(fam_postproc, bool):
        raise CatalogError(f"{manifest_path}: postproc must be boolean")

    cases_tbl = raw.get("cases", {})
    if not isinstance(cases_tbl, dict):
        raise CatalogError(f"{manifest_path}: [cases] must be a table")
    for k in cases_tbl:
        if k not in seen_tokens:
            raise CatalogError(
                f"{manifest_path}: [cases.{k}] references unknown variant '{k}' "
                f"(available: {sorted(seen_tokens)})"
            )

    cases = []
    for pf in param_files:
        tok = variant_token_from_path(pf)
        ov = cases_tbl.get(tok, {})
        if not isinstance(ov, dict):
            raise CatalogError(f"{manifest_path}: [cases.{tok}] must be a table")
        unknown_c = set(ov.keys()) - ALLOWED_CASE_KEYS
        if unknown_c:
            raise CatalogError(
                f"{manifest_path}: [cases.{tok}] unknown keys: {sorted(unknown_c)}"
            )

        info = _inspect_param_file(pf)
        display_name, base_name = _display_and_base_name(family_name, pf)

        c_req = ov.get("requires", fam_requires)
        if not isinstance(c_req, list) or not all(
            isinstance(r, str) and r in VALID_REQUIRES for r in c_req
        ):
            raise CatalogError(f"{manifest_path}: [cases.{tok}] invalid requires={c_req!r}")

        c_dim = ov.get("dim", fam_dim)
        c_ex_dim = ov.get("exclude_dim", fam_exclude_dim)
        supported_dims = _supported_dims_from_spec(c_dim, c_ex_dim)

        c_bench = ov.get("benchmark", tok in fam_benchmark)
        if not isinstance(c_bench, bool):
            raise CatalogError(f"{manifest_path}: [cases.{tok}].benchmark must be bool")
        # Keep backward compat if no test.toml exists yet
        if not os.path.isfile(manifest_path):
            c_bench = is_expensive(family_name, tok, test_dir)

        c_smoke = ov.get("smoke_3d", tok in fam_smoke_3d)
        if not isinstance(c_smoke, bool):
            raise CatalogError(f"{manifest_path}: [cases.{tok}].smoke_3d must be bool")
        if c_smoke and 3 not in supported_dims:
            raise CatalogError(
                f"{manifest_path}: [cases.{tok}] has smoke_3d=true but 3D is not supported"
            )
        if c_smoke and c_bench:
            raise CatalogError(
                f"{manifest_path}: [cases.{tok}] cannot be both benchmark and smoke_3d"
            )

        c_slow = ov.get("slow", tok in fam_slow)
        if not isinstance(c_slow, bool):
            raise CatalogError(f"{manifest_path}: [cases.{tok}].slow must be bool")

        c_max_steps = ov.get("max_steps", 50)
        _check_positive_int(c_max_steps, f"{manifest_path}: [cases.{tok}].max_steps")

        c_cap_eligible = ov.get("cap_eligible", c_slow)
        if not isinstance(c_cap_eligible, bool):
            raise CatalogError(f"{manifest_path}: [cases.{tok}].cap_eligible must be bool")

        c_postproc = ov.get("postproc", fam_postproc)
        if not isinstance(c_postproc, bool):
            raise CatalogError(f"{manifest_path}: [cases.{tok}].postproc must be bool")

        if "streams" in ov:
            s_list = ov["streams"]
            if (
                not isinstance(s_list, list)
                or not s_list
                or not all(isinstance(s, str) and s in VALID_STREAMS for s in s_list)
            ):
                raise CatalogError(
                    f"{manifest_path}: [cases.{tok}].streams invalid: {s_list!r}"
                )
            streams = tuple(s_list)
        else:
            streams = info["streams"]

        rtol = float(ov.get("rtol", 1e-6))
        atol = float(ov.get("atol", 1e-12))
        count_atol = ov.get("count_atol", 0)
        count_rtol = float(ov.get("count_rtol", 0.0))
        _check_nonneg_float(rtol, f"{manifest_path}: [cases.{tok}].rtol")
        _check_nonneg_float(atol, f"{manifest_path}: [cases.{tok}].atol")
        if not isinstance(count_atol, int) or isinstance(count_atol, bool) or count_atol < 0:
            raise CatalogError(
                f"{manifest_path}: [cases.{tok}].count_atol must be a nonnegative int"
            )
        _check_nonneg_float(count_rtol, f"{manifest_path}: [cases.{tok}].count_rtol")
        raw_col_atol = ov.get("col_atol", {})
        if not isinstance(raw_col_atol, dict):
            raise CatalogError(
                f"{manifest_path}: [cases.{tok}].col_atol must be a table of column -> float"
            )
        col_atol = {}
        for col_name, col_val in raw_col_atol.items():
            if not isinstance(col_name, str) or not col_name or col_name == "nStep":
                raise CatalogError(
                    f"{manifest_path}: [cases.{tok}].col_atol has invalid column name {col_name!r}"
                )
            if isinstance(col_val, bool) or not isinstance(col_val, (int, float)):
                raise CatalogError(
                    f"{manifest_path}: [cases.{tok}].col_atol.{col_name} must be a nonnegative number"
                )
            fval = float(col_val)
            _check_nonneg_float(fval, f"{manifest_path}: [cases.{tok}].col_atol.{col_name}")
            col_atol[col_name] = fval

        raw_col_rtol = ov.get("col_rtol", {})
        if not isinstance(raw_col_rtol, dict):
            raise CatalogError(
                f"{manifest_path}: [cases.{tok}].col_rtol must be a table of column -> float"
            )
        col_rtol = {}
        for col_name, col_val in raw_col_rtol.items():
            if not isinstance(col_name, str) or not col_name or col_name == "nStep":
                raise CatalogError(
                    f"{manifest_path}: [cases.{tok}].col_rtol has invalid column name {col_name!r}"
                )
            if isinstance(col_val, bool) or not isinstance(col_val, (int, float)):
                raise CatalogError(
                    f"{manifest_path}: [cases.{tok}].col_rtol.{col_name} must be a nonnegative number"
                )
            fval = float(col_val)
            _check_nonneg_float(fval, f"{manifest_path}: [cases.{tok}].col_rtol.{col_name}")
            col_rtol[col_name] = fval

        phys_only = ov.get("physics_only_full", False)
        phys_reason = ov.get("physics_only_reason", "")
        if not isinstance(phys_only, bool):
            raise CatalogError(f"{manifest_path}: [cases.{tok}].physics_only_full must be bool")
        if phys_only and not str(phys_reason).strip():
            raise CatalogError(
                f"{manifest_path}: [cases.{tok}] sets physics_only_full=true without physics_only_reason"
            )

        # Home dimension under --split-by-dim:
        # Build constraints first, then nCellZ > 1 -> 3D, else 2D.
        if supported_dims == (2,):
            dim_home = 2
        elif supported_dims == (3,):
            dim_home = 3
        else:
            if info["ncell_z"] is None:
                dim_home = 3
            else:
                dim_home = 3 if info["ncell_z"] > 1 else 2

        cases.append(
            CaseSpec(
                family=family_name,
                variant=tok,
                group=group,
                test_dir=test_dir,
                param_file=pf,
                display_name=display_name,
                base_name=base_name,
                requires=tuple(sorted(set(c_req))),
                supported_dims=supported_dims,
                dim_home=dim_home,
                smoke_3d=c_smoke,
                benchmark=c_bench,
                slow=c_slow,
                max_steps=c_max_steps,
                cap_eligible=c_cap_eligible and c_slow,
                postproc=c_postproc,
                streams=streams,
                description=str(ov.get("description", "")),
                rtol=rtol,
                atol=atol,
                count_atol=count_atol,
                count_rtol=count_rtol,
                col_atol=col_atol,
                col_rtol=col_rtol,
                physics_only_full=phys_only,
                physics_only_reason=str(phys_reason),
                ncell_z=info["ncell_z"] if info["ncell_z"] is not None else -1,
                multi_session=info["multi_session"],
            )
        )

    return FamilySpec(
        name=family_name,
        group=group,
        test_dir=test_dir,
        requires=tuple(sorted(set(fam_requires))),
        supported_dims=fam_supported_dims,
        cases=cases,
    )


def load_catalog(tests_dir="tests"):
    """Discover and validate all standalone families and their CaseSpecs."""
    discovered = discover_tests(tests_dir)
    families = {}
    for td, name in discovered:
        families[name] = load_family_spec(td, name)
    return families


def resolve_legacy_alias(name, variant_filter, available_tokens):
    """Apply legacy variant aliases preserving backward compatibility."""
    if variant_filter is None:
        return None
    vf = variant_filter
    if name == "freestream" and vf == "gmres":
        vf = "full"
    elif name == "whistler" and vf == "hybrid":
        vf = "rk4"
    elif name == "bc_reflecting":
        if vf == "full":
            vf = "particles"
        elif vf == "hybrid":
            vf = "hybrid.particles"

    if vf == "full" and "full" not in available_tokens and "implicit" in available_tokens:
        vf = "implicit"
    elif vf == "implicit" and "implicit" not in available_tokens and "full" in available_tokens:
        vf = "full"
    return vf


def check_family_ref_ownership(fam):
    """Compute reference filenames for *fam* and detect cross-variant collisions.

    Returns ``(expected_refs, required_refs, ref_owners, collision_errors)``.
    """
    from tests.scripts import logs as logs_mod

    expected_refs = set()
    required_refs = set()
    ref_owners = {}
    collision_errors = []

    def _record_owner(rel_path, owner, required_flag):
        bn = os.path.basename(rel_path)
        prev = ref_owners.get(rel_path)
        if prev is not None and prev != owner:
            collision_errors.append(
                f"{fam.name}: reference filename collision '{rel_path}' "
                f"between {prev} and {owner}"
            )
        else:
            ref_owners[rel_path] = owner
        expected_refs.add(bn)
        if required_flag:
            required_refs.add(bn)

    for c in fam.cases:
        for d in c.supported_dims:
            if not c.physics_only_full:
                for stream, rel in logs_mod.resolve_ref_targets(c, d, cap_steps=None):
                    _record_owner(rel, (c.case_id, d, "full", stream), True)
            if c.cap_eligible:
                in_pr_dim = (
                    (d == 2 and c.dim_home == 2)
                    or (d == 3 and (c.dim_home == 3 or c.smoke_3d))
                )
                prof = f"cap_{c.max_steps}"
                for stream, rel in logs_mod.resolve_ref_targets(c, d, cap_steps=c.max_steps):
                    _record_owner(
                        rel,
                        (c.case_id, d, prof, stream),
                        bool(in_pr_dim or c.physics_only_full),
                    )

    return expected_refs, required_refs, ref_owners, collision_errors


def check_catalog_ref_collisions(catalog, families=None):
    """Return reference filename collision errors across *catalog* (or *families*)."""
    errors = []
    target_names = sorted(catalog.keys()) if families is None else sorted(set(families))
    for name in target_names:
        fam = catalog.get(name)
        if fam is None:
            continue
        _, _, _, coll = check_family_ref_ownership(fam)
        errors.extend(coll)
    return errors


def check_catalog(tests_dir="tests", require_refs=True):
    """Validate all manifests, decks, and reference file integrity.

    Returns a list of error strings (empty list means valid).
    """
    errors = []
    try:
        catalog = load_catalog(tests_dir)
    except CatalogError as exc:
        return [str(exc)]

    if not catalog:
        return [f"No standalone test families discovered under {tests_dir}"]

    seen_ids = set()
    for name, fam in catalog.items():
        manifest_path = os.path.join(fam.test_dir, "test.toml")
        if not os.path.isfile(manifest_path):
            errors.append(f"Missing manifest: {manifest_path}")
            continue

        for case in fam.cases:
            if case.case_id in seen_ids:
                errors.append(f"Duplicate case ID: {case.case_id}")
            seen_ids.add(case.case_id)
            if case.ncell_z <= 0 and len(case.supported_dims) > 1:
                errors.append(
                    f"{case.case_id}: missing or invalid #NCELL nCellZ in {case.param_file}"
                )

    # Verify regression split invariants: union == all non-benchmark, intersection == smoke_3d
    non_bench = {
        c.case_id for fam in catalog.values() for c in fam.cases if not c.benchmark
    }
    reg_2d = set()
    reg_3d = set()
    smoke = set()
    for fam in catalog.values():
        for c in fam.cases:
            if c.benchmark:
                continue
            if c.smoke_3d:
                smoke.add(c.case_id)
            if c.dim_home == 2 and 2 in c.supported_dims:
                reg_2d.add(c.case_id)
            if (c.dim_home == 3 or c.smoke_3d) and 3 in c.supported_dims:
                reg_3d.add(c.case_id)

    if (reg_2d | reg_3d) != non_bench:
        missing = sorted(non_bench - (reg_2d | reg_3d))
        extra = sorted((reg_2d | reg_3d) - non_bench)
        errors.append(
            f"Regression 2D|3D union mismatch: missing={missing}, extra={extra}"
        )
    if (reg_2d & reg_3d) != smoke:
        errors.append(
            f"Regression 2D&3D intersection {sorted(reg_2d & reg_3d)} != smoke_3d {sorted(smoke)}"
        )

    # Validate reference/ directories whenever present (or required)
    from tests.scripts import logs as logs_mod

    for name, fam in catalog.items():
        expected_refs, required_refs, _, coll_errors = check_family_ref_ownership(fam)
        errors.extend(coll_errors)

        ref_dir = os.path.join(fam.test_dir, "reference")
        if not os.path.isdir(ref_dir):
            if require_refs:
                errors.append(f"{name}: missing reference directory {ref_dir}")
            continue

        actual_refs = sorted(
            f for f in os.listdir(ref_dir) if f.endswith(".ref")
        )
        actual_set = set(actual_refs)
        for req_rf in sorted(required_refs - actual_set):
            errors.append(f"{name}: missing required reference file reference/{req_rf}")

        for rf in actual_refs:
            if rf not in expected_refs:
                errors.append(f"{name}: orphaned reference file reference/{rf}")
                continue
            ref_path = os.path.join(ref_dir, rf)
            try:
                logs_mod.parse_ref_file(ref_path)
            except logs_mod.RefError as exc:
                errors.append(f"{name}: {exc}")

    return errors


def select_cases(
    catalog,
    suite="default",
    groups=None,
    selected_tests=None,
    include_expensive=False,
    dim=None,
    split_by_dim=False,
    max_slow_steps=None,
    shard_str=None,
):
    """Select CaseSpec items and their effective cap_steps (None for full).

    Returns list of (CaseSpec, cap_steps_or_None).
    Raises CatalogError on invalid selectors, groups, or incompatible flags.
    """
    if suite not in VALID_SUITES:
        raise CatalogError(f"Unknown suite '{suite}' (expected one of {sorted(VALID_SUITES)})")

    if max_slow_steps is not None:
        if max_slow_steps <= 0:
            raise CatalogError(f"--max-slow-steps must be positive, got {max_slow_steps}")
        if suite in ("verification", "benchmark", "all"):
            raise CatalogError(f"--max-slow-steps cannot be combined with --suite {suite}")

    if suite == "regression":
        split_by_dim = True

    if groups:
        bad_groups = [g for g in groups if g not in VALID_GROUPS]
        if bad_groups:
            raise CatalogError(
                f"Unknown group(s): {', '.join(bad_groups)}. Valid: {', '.join(VALID_GROUPS)}"
            )

    # Build initial candidate list
    candidates = []
    if selected_tests:
        for spec in selected_tests:
            if "." in spec:
                fam_name, v_filter = spec.split(".", 1)
            else:
                fam_name, v_filter = spec, None
            if fam_name not in catalog:
                available = ", ".join(sorted(catalog))
                raise CatalogError(
                    f"Test '{spec}' not found. Available tests: {available}"
                )
            fam = catalog[fam_name]
            avail_toks = {c.variant for c in fam.cases}
            if v_filter is not None:
                resolved = resolve_legacy_alias(fam_name, v_filter, avail_toks)
                matched = [c for c in fam.cases if c.variant == resolved]
                if not matched:
                    raise CatalogError(
                        f"No variant '{v_filter}' in test '{fam_name}'. "
                        f"Available variants: {', '.join(sorted(avail_toks))}"
                    )
                candidates.extend(matched)
            else:
                for c in fam.cases:
                    if suite == "benchmark" and not c.benchmark:
                        continue
                    if suite in ("default", "regression", "verification") and not include_expensive and c.benchmark:
                        continue
                    candidates.append(c)
    else:
        for fam in catalog.values():
            if groups and fam.group not in groups:
                continue
            for c in fam.cases:
                if suite == "benchmark":
                    if not c.benchmark:
                        continue
                elif suite in ("default", "regression", "verification"):
                    if not include_expensive and c.benchmark:
                        continue
                # suite == "all" includes everything
                candidates.append(c)

    # Apply dimension filtering when split_by_dim is active and dim is known
    filtered = []
    for c in candidates:
        if split_by_dim and dim in (2, 3) and not selected_tests:
            if dim not in c.supported_dims:
                continue
            if dim == 2 and c.dim_home != 2:
                continue
            if dim == 3 and not (c.dim_home == 3 or c.smoke_3d):
                continue
        filtered.append(c)

    # Apply shard K/N if provided
    if shard_str is not None:
        try:
            k_str, n_str = shard_str.split("/")
            shard_k, shard_n = int(k_str), int(n_str)
            if shard_k < 1 or shard_k > shard_n:
                raise ValueError()
        except ValueError as exc:
            raise CatalogError(
                "--shard must be in format K/N (e.g. 1/2) with 1 <= K <= N."
            ) from exc
        filtered = [c for idx, c in enumerate(filtered) if idx % shard_n == (shard_k - 1)]

    # Determine effective cap per case
    plan = []
    for c in filtered:
        cap = None
        if suite == "regression" or max_slow_steps is not None:
            if c.slow and c.cap_eligible:
                cap = max_slow_steps if max_slow_steps is not None else c.max_steps
        plan.append((c, cap))

    return plan
