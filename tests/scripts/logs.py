"""Diagnostic log readers, two-line .ref storage, and scaled numerical comparison.

Permissive history readers (``read_pic_log``, ``read_pt_log``) are kept for
existing physics validators. Strict final-state capture, deterministic pre-launch
reference resolution, and scaled numerical comparison are implemented here.
"""
from collections.abc import Mapping
import glob
import math
import os
import re
import tempfile

_COUNT_COL_RE = re.compile(r"^(nParticles|nPart\d+|nBodyAbsorb|nBodyInject)$")
_ENERGY_COL_RE = re.compile(r"^(Etot|Ee|Eb|Epart|Epart\d+)$")
_FACE_MASS_RE = re.compile(r"^m(?:In|Out)_[xyz][mp]_S(\d+)$")
_BODY_Q_RE = re.compile(r"^(qBodyAbsorb|qBodyS\d+)$")
_PT_MOMENT_RE = re.compile(r"^moment_[xyz]_(\d+)$")
_LOG_SEG_RE = {
    "pic": re.compile(r"^log_pic_n(\d+)\.log$"),
    "pt": re.compile(r"^log_pt_n(\d+)\.log$"),
}
_FINAL_STATE_RE = re.compile(
    r"FLEKS_FINAL_STATE\s+cycle=(-?\d+)\s+time_si=([0-9eE+\-.nanNaNinfInf]+)"
)


class RefError(ValueError):
    """Raised when a diagnostic log or reference file is invalid."""


# ---------------------------------------------------------------------------
# Permissive history readers (for existing physics validators)
# ---------------------------------------------------------------------------
def read_pic_log(run_dir):
    """Read the energy diagnostic log file written by Pic::write_log."""
    pc_plots = os.path.join(run_dir, "PC", "plots")
    log_files = _sorted_log_segments(pc_plots, "pic")
    if not log_files:
        return []

    log_file = log_files[-1]
    pic_diags = []

    with open(log_file, "r") as f:
        lines = f.readlines()

    if len(lines) < 2:
        return []

    header = [col.strip() for col in lines[0].strip().split("\t")]
    n_species = sum(1 for col in header if col.startswith("Epart") and col != "Epart")

    for line in lines[1:]:
        line = line.strip()
        if not line:
            continue
        vals = line.split("\t")
        if len(vals) < 5 + n_species:
            continue
        try:
            entry = {
                "time": float(vals[0]),
                "cycle": int(vals[1]),
                "Etot": float(vals[2]),
                "Ee": float(vals[3]),
                "Eb": float(vals[4]),
                "Epart": float(vals[5]),
            }
            for iS in range(n_species):
                entry[f"Epart{iS}"] = float(vals[6 + iS])
            for iCol in range(6 + n_species, min(len(vals), len(header))):
                name = header[iCol]
                if name and name not in entry:
                    try:
                        entry[name] = float(vals[iCol])
                    except ValueError:
                        continue
            pic_diags.append(entry)
        except (ValueError, IndexError):
            continue

    return pic_diags


def read_pt_log(run_dir):
    """Read the test-particle tracer diagnostic log (log_pt_n*.log)."""
    pc_plots = os.path.join(run_dir, "PC", "plots")
    log_files = _sorted_log_segments(pc_plots, "pt")
    if not log_files:
        return []

    log_file = log_files[-1]
    diags = []
    with open(log_file, "r") as f:
        lines = f.readlines()

    if len(lines) < 2:
        return []

    header = lines[0].strip().split()
    n_species = sum(1 for col in header if col.startswith("mass_"))
    if n_species == 0 or "time" not in header or "nStep" not in header:
        return []

    for line in lines[1:]:
        line = line.strip()
        if not line:
            continue
        vals = line.split()
        if len(vals) < 2 + 5 * n_species:
            continue
        try:
            entry = {
                "time": float(vals[0]),
                "cycle": int(vals[1]),
            }
            idx = 2
            for iS in range(n_species):
                entry[f"mass{iS}"] = float(vals[idx]); idx += 1
                entry[f"moment_x{iS}"] = float(vals[idx]); idx += 1
                entry[f"moment_y{iS}"] = float(vals[idx]); idx += 1
                entry[f"moment_z{iS}"] = float(vals[idx]); idx += 1
                entry[f"energy{iS}"] = float(vals[idx]); idx += 1
            diags.append(entry)
        except (ValueError, IndexError):
            continue

    return diags


# ---------------------------------------------------------------------------
# Helpers: driver completion record, segment sorting
# ---------------------------------------------------------------------------
def parse_final_state(stdout_text):
    """Parse (cycle, time_si) from FLEKS_FINAL_STATE line in stdout.

    Raises RefError if missing or nonfinite.
    """
    if not stdout_text:
        raise RefError("Empty FLEKS stdout; missing FLEKS_FINAL_STATE record")
    matches = _FINAL_STATE_RE.findall(stdout_text)
    if not matches:
        raise RefError("Missing FLEKS_FINAL_STATE completion record in stdout")
    cyc_s, time_s = matches[-1]
    try:
        cyc = int(cyc_s)
        t_si = float(time_s)
    except ValueError as exc:
        raise RefError(f"Malformed FLEKS_FINAL_STATE: cycle={cyc_s!r} time_si={time_s!r}") from exc
    if not math.isfinite(t_si):
        raise RefError(f"Non-finite time_si in FLEKS_FINAL_STATE: {time_s!r}")
    return cyc, t_si


def _sorted_log_segments(pc_plots, stream):
    """Return log segment paths for *stream* sorted by numeric starting cycle."""
    if not os.path.isdir(pc_plots):
        return []
    pat = _LOG_SEG_RE[stream]
    found = []
    for entry in os.listdir(pc_plots):
        m = pat.match(entry)
        if m:
            found.append((int(m.group(1)), os.path.join(pc_plots, entry)))
    found.sort(key=lambda pair: (pair[0], pair[1]))
    return [p for _, p in found]


# ---------------------------------------------------------------------------
# Pre-launch deterministic reference path resolution
# ---------------------------------------------------------------------------
def resolve_ref_targets(case, dim, cap_steps=None):
    """Resolve deterministic reference targets BEFORE launching FLEKS.exe.

    Returns a list of ``(stream, rel_path)`` pairs relative to the family
    directory, e.g. ``[("pic", "reference/rk4.2d.cap_50.ref")]``.
    Qualifiers are computed solely from the complete CaseSpec (never from an
    observed cycle or subset selection).
    """
    if dim not in (2, 3):
        raise RefError(f"Invalid AMReX dim {dim!r} for reference resolution")
    if not case.streams:
        raise RefError(f"{case.case_id}: no diagnostic streams declared")

    parts = [case.variant]
    if len(case.supported_dims) > 1:
        parts.append(f"{dim}d")

    if cap_steps is not None:
        if not isinstance(cap_steps, int) or isinstance(cap_steps, bool) or cap_steps <= 0:
            raise RefError(f"{case.case_id}: invalid cap_steps={cap_steps!r}")
        parts.append(f"cap_{cap_steps}")
    elif case.cap_eligible:
        parts.append("full")

    targets = []
    seen = set()
    for stream in case.streams:
        if stream not in ("pic", "pt"):
            raise RefError(f"{case.case_id}: undeclared stream '{stream}'")
        sparts = list(parts)
        if len(case.streams) > 1 or stream == "pt":
            sparts.append(stream)
        fname = ".".join(sparts) + ".ref"
        rel = os.path.join("reference", fname).replace("\\", "/")
        if rel in seen:
            raise RefError(f"{case.case_id}: reference filename collision '{rel}'")
        seen.add(rel)
        targets.append((stream, rel))

    return targets


# ---------------------------------------------------------------------------
# Strict log and .ref parsing
# ---------------------------------------------------------------------------
def parse_exact_int(token, col_name):
    """Parse an integer token, accepting integral scientific notation (e.g. 1.28e+02).

    Rejects nonfinite values and non-integral floats (e.g. 1.285e+02 or 12.3).
    """
    s = token.strip()
    if not s:
        raise RefError(f"Empty integer value for column '{col_name}'")
    try:
        return int(s)
    except ValueError:
        pass
    try:
        val = float(s)
    except ValueError as exc:
        raise RefError(f"Non-numeric value {token!r} for integer column '{col_name}'") from exc
    if not math.isfinite(val):
        raise RefError(f"Non-finite value {token!r} for integer column '{col_name}'")
    rounded = round(val)
    if val != float(rounded):
        raise RefError(f"Non-integral value {token!r} for integer column '{col_name}'")
    return int(rounded)


def parse_finite_float(token, col_name):
    """Parse a finite floating-point token."""
    try:
        val = float(token)
    except ValueError as exc:
        raise RefError(f"Non-numeric value {token!r} for float column '{col_name}'") from exc
    if not math.isfinite(val):
        raise RefError(f"Non-finite value {token!r} for float column '{col_name}'")
    return val


def _parse_header_and_row_lines(header_line, row_line, source_label):
    """Validate and split header + data row on whitespace."""
    cols = header_line.strip().split()
    vals = row_line.strip().split()
    if not cols:
        raise RefError(f"{source_label}: empty header line")
    if len(set(cols)) != len(cols):
        dups = sorted({c for c in cols if cols.count(c) > 1})
        raise RefError(f"{source_label}: duplicate column name(s): {dups}")
    if len(vals) != len(cols):
        raise RefError(
            f"{source_label}: header has {len(cols)} column(s) but data row has {len(vals)}"
        )
    if "time" not in cols or "nStep" not in cols:
        raise RefError(f"{source_label}: missing required 'time' or 'nStep' column")

    row_map = dict(zip(cols, vals))
    # Validate all tokens parse cleanly (exact ints for nStep & counts, finite floats for rest)
    for col, tok in row_map.items():
        if col == "nStep" or _COUNT_COL_RE.match(col):
            parse_exact_int(tok, col)
        else:
            parse_finite_float(tok, col)

    return cols, row_map


def capture_final_log(
    run_dir,
    stream,
    expected_cycle=None,
    expected_time=None,
    pre_existing_files=None,
):
    """Strictly read the final nonblank row of the current run's latest segment.

    Returns ``(raw_header_line, raw_last_row_line, cols, row_map)``.
    Raw lines preserve original spacing/separators without trailing newlines.
    """
    if stream not in _LOG_SEG_RE:
        raise RefError(f"Unsupported diagnostic stream '{stream}'")
    pc_plots = os.path.join(run_dir, "PC", "plots")
    segments = _sorted_log_segments(pc_plots, stream)
    if pre_existing_files:
        pre_set = {os.path.abspath(p) for p in pre_existing_files}
        segments = [p for p in segments if os.path.abspath(p) not in pre_set]
    if not segments:
        raise RefError(f"Missing {stream} diagnostic log in {pc_plots}")

    latest = segments[-1]
    with open(latest, "r", encoding="utf-8", errors="replace") as f:
        raw_lines = [ln.rstrip("\r\n") for ln in f.readlines()]

    nonblank = [ln for ln in raw_lines if ln.strip()]
    if len(nonblank) < 2:
        raise RefError(f"{os.path.basename(latest)}: missing data rows")

    raw_header = nonblank[0]
    raw_last = nonblank[-1]
    cols, row_map = _parse_header_and_row_lines(
        raw_header, raw_last, os.path.basename(latest)
    )

    obs_cycle = parse_exact_int(row_map["nStep"], "nStep")
    obs_time = parse_finite_float(row_map["time"], "time")

    if expected_cycle is not None and obs_cycle != expected_cycle:
        raise RefError(
            f"{os.path.basename(latest)}: final log nStep={obs_cycle} does not match "
            f"driver FLEKS_FINAL_STATE cycle={expected_cycle}"
        )
    if expected_time is not None:
        t_tol = max(1e-12, 1e-10 * max(abs(expected_time), abs(obs_time)))
        if abs(obs_time - expected_time) > t_tol:
            raise RefError(
                f"{os.path.basename(latest)}: final log time={obs_time:.15e} does not match "
                f"driver FLEKS_FINAL_STATE time_si={expected_time:.15e} (tol={t_tol:.2e})"
            )

    return raw_header, raw_last, cols, row_map


def parse_ref_file(ref_path):
    """Strictly parse a two-line plain-text .ref file.

    Returns ``(raw_header_line, raw_data_line, cols, row_map)``.
    """
    if not os.path.isfile(ref_path):
        raise RefError(f"Missing reference file: {ref_path}")
    with open(ref_path, "r", encoding="utf-8", errors="replace") as f:
        content = f.read()
    if not content.endswith("\n"):
        raise RefError(f"{ref_path}: reference file must end with a newline")
    lines = content.splitlines()
    if len(lines) != 2:
        raise RefError(
            f"{ref_path}: expected exactly 2 lines (header + final row), found {len(lines)}"
        )
    if not lines[0].strip() or not lines[1].strip():
        raise RefError(f"{ref_path}: blank header or data row")
    cols, row_map = _parse_header_and_row_lines(lines[0], lines[1], ref_path)
    return lines[0], lines[1], cols, row_map


# ---------------------------------------------------------------------------
# Atomic two-phase reference writer
# ---------------------------------------------------------------------------
def write_references_atomic(updates):
    """Two-phase staged update of .ref files with rollback.

    Phase 1 stages and strictly validates every candidate .ref file across all
    affected families before touching any target file. Phase 2 snapshots
    existing target bytes and applies per-file atomic ``os.replace()`` calls;
    if any replacement fails mid-way, all previously replaced files across all
    families are restored from their snapshots (and newly created files are
    removed) before re-raising.
    """
    by_family = {}
    for item in updates:
        by_family.setdefault(item["family_dir"], []).append(item)

    staged_files = []  # list of (tmp_path, target_path)
    try:
        # Phase 1: stage and validate every candidate across all families
        seen_targets = set()
        for fam_dir, fam_updates in by_family.items():
            if os.path.isfile(os.path.join(fam_dir, "test.toml")):
                from tests.scripts import selection as sel_mod

                fam_spec = sel_mod.load_family_spec(
                    fam_dir, os.path.basename(os.path.abspath(fam_dir))
                )
                _, _, _, coll_errors = sel_mod.check_family_ref_ownership(fam_spec)
                if coll_errors:
                    raise RefError("; ".join(coll_errors))

            ref_dir = os.path.join(fam_dir, "reference")
            os.makedirs(ref_dir, exist_ok=True)

            for u in fam_updates:
                rel = u["ref_rel_path"]
                target = os.path.join(fam_dir, rel)
                abs_target = os.path.abspath(target)
                if abs_target in seen_targets:
                    raise RefError(
                        f"Duplicate reference target path in update batch: {target}"
                    )
                seen_targets.add(abs_target)
                content = f"{u['raw_header']}\n{u['raw_row']}\n"

                fd, tmp_path = tempfile.mkstemp(prefix=".tmp_ref_", dir=ref_dir)
                try:
                    with os.fdopen(fd, "w", encoding="utf-8") as f:
                        f.write(content)
                except Exception:
                    os.unlink(tmp_path)
                    raise
                parse_ref_file(tmp_path)
                staged_files.append((tmp_path, target))

        # Phase 2: snapshot originals and commit with rollback on any error
        backups = {}
        committed = []
        for _, target in staged_files:
            if target not in backups:
                if os.path.isfile(target):
                    with open(target, "rb") as f:
                        backups[target] = f.read()
                else:
                    backups[target] = None

        try:
            for tmp_path, target in staged_files:
                os.replace(tmp_path, target)
                committed.append(target)
        except Exception:
            for target in reversed(committed):
                orig = backups.get(target)
                try:
                    if orig is None:
                        if os.path.exists(target):
                            os.unlink(target)
                    else:
                        with open(target, "wb") as f:
                            f.write(orig)
                except OSError:
                    pass
            raise
        staged_files.clear()
    finally:
        for tmp_path, _ in staged_files:
            if os.path.exists(tmp_path):
                try:
                    os.unlink(tmp_path)
                except OSError:
                    pass


# ---------------------------------------------------------------------------
# Scaled numerical comparison
# ---------------------------------------------------------------------------
def _scale_floor_for_column(col, ref_floats):
    """Compute category scale floor using REFERENCE values only."""
    if _ENERGY_COL_RE.match(col):
        etot = ref_floats.get("Etot")
        if etot is not None:
            return 1e-12 * abs(etot)
        return 0.0

    m_face = _FACE_MASS_RE.match(col)
    if m_face:
        s_idx = m_face.group(1)
        mpart = ref_floats.get(f"Mpart{s_idx}")
        if mpart is not None:
            return 1e-12 * abs(mpart)
        return 0.0

    if _BODY_Q_RE.match(col):
        q_sum = sum(
            abs(v) for k, v in ref_floats.items() if re.match(r"^qBodyS\d+$", k)
        )
        return 1e-8 * q_sum

    m_pt = _PT_MOMENT_RE.match(col)
    if m_pt:
        s_idx = m_pt.group(1)
        mass_s = ref_floats.get(f"mass_{s_idx}")
        energy_s = ref_floats.get(f"energy_{s_idx}")
        if mass_s is not None and energy_s is not None:
            return 1e-8 * math.sqrt(2.0 * abs(mass_s * energy_s))
        return 0.0

    return 0.0


def compare_reference(
    case_id,
    dim,
    profile,
    stream,
    ref_cols,
    ref_row_map,
    actual_cols,
    actual_row_map,
    *,
    rtol=1e-6,
    base_atol=1e-12,
    count_atol=0,
    count_rtol=0.0,
    col_atol=None,
    col_rtol=None,
    cap_steps=None,
):
    """Compare actual final row against reference by header name.

    Returns ``(passed: bool, message: str, max_rel_err: float)``.
    """
    for name, val in (
        ("rtol", rtol),
        ("base_atol", base_atol),
        ("count_atol", count_atol),
        ("count_rtol", count_rtol),
    ):
        if not math.isfinite(val) or val < 0:
            raise RefError(f"{case_id}: tolerance {name}={val!r} must be finite and nonnegative")

    validated_col_atol = {}
    if col_atol is not None:
        if not isinstance(col_atol, Mapping):
            raise RefError(f"{case_id}: tolerance col_atol must be a mapping")
        for col_name, col_val in col_atol.items():
            if col_name == "nStep":
                raise RefError(f"{case_id}: col_atol cannot override exact column 'nStep'")
            if isinstance(col_val, bool) or not isinstance(col_val, (int, float)):
                raise RefError(
                    f"{case_id}: tolerance col_atol[{col_name!r}]={col_val!r} must be a finite nonnegative number"
                )
            fval = float(col_val)
            if not math.isfinite(fval) or fval < 0:
                raise RefError(
                    f"{case_id}: tolerance col_atol[{col_name!r}]={col_val!r} must be finite and nonnegative"
                )
            validated_col_atol[col_name] = fval

    validated_col_rtol = {}
    if col_rtol is not None:
        if not isinstance(col_rtol, Mapping):
            raise RefError(f"{case_id}: tolerance col_rtol must be a mapping")
        for col_name, col_val in col_rtol.items():
            if col_name == "nStep":
                raise RefError(f"{case_id}: col_rtol cannot override exact column 'nStep'")
            if isinstance(col_val, bool) or not isinstance(col_val, (int, float)):
                raise RefError(
                    f"{case_id}: tolerance col_rtol[{col_name!r}]={col_val!r} must be a finite nonnegative number"
                )
            fval = float(col_val)
            if not math.isfinite(fval) or fval < 0:
                raise RefError(
                    f"{case_id}: tolerance col_rtol[{col_name!r}]={col_val!r} must be finite and nonnegative"
                )
            validated_col_rtol[col_name] = fval

    ref_set = set(ref_cols)
    act_set = set(actual_cols)
    if ref_set != act_set:
        missing = sorted(ref_set - act_set)
        extra = sorted(act_set - ref_set)
        return (
            False,
            f"{case_id} [{dim}d/{profile}/{stream}]: column mismatch "
            f"(missing={missing}, unexpected={extra})",
            float("inf"),
        )

    # Parse reference floats once so scale_floor uses reference values only
    ref_floats = {}
    for col in ref_cols:
        if col != "nStep" and not _COUNT_COL_RE.match(col):
            ref_floats[col] = parse_finite_float(ref_row_map[col], col)

    # 1. Exact nStep comparison (never relaxed by count tolerances)
    exp_step = parse_exact_int(ref_row_map["nStep"], "nStep")
    act_step = parse_exact_int(actual_row_map["nStep"], "nStep")
    if cap_steps is not None and act_step != cap_steps:
        return (
            False,
            f"{case_id} [{dim}d/{profile}/{stream}] col=nStep: "
            f"expected cap_steps={cap_steps}, actual={act_step}, "
            f"error={abs(act_step - cap_steps)}, limit=0",
            float("inf"),
        )
    if act_step != exp_step:
        return (
            False,
            f"{case_id} [{dim}d/{profile}/{stream}] col=nStep: "
            f"expected={exp_step}, actual={act_step}, "
            f"error={abs(act_step - exp_step)}, limit=0",
            float("inf"),
        )

    max_rel = 0.0
    for col in ref_cols:
        if col == "nStep":
            continue
        if _COUNT_COL_RE.match(col):
            exp_i = parse_exact_int(ref_row_map[col], col)
            act_i = parse_exact_int(actual_row_map[col], col)
            err = abs(act_i - exp_i)
            limit = count_atol + count_rtol * abs(exp_i)
            if err > limit:
                return (
                    False,
                    f"{case_id} [{dim}d/{profile}/{stream}] col={col}: "
                    f"expected={exp_i}, actual={act_i}, error={err}, limit={limit:g}",
                    float("inf"),
                )
            continue

        exp_f = ref_floats[col]
        act_f = parse_finite_float(actual_row_map[col], col)
        err = abs(act_f - exp_f)
        scale_floor = _scale_floor_for_column(col, ref_floats)
        eff_atol = (
            max(base_atol, validated_col_atol.get(col, 0.0))
            if validated_col_atol
            else base_atol
        )
        eff_rtol = (
            max(rtol, validated_col_rtol.get(col, 0.0))
            if validated_col_rtol
            else rtol
        )
        limit = max(eff_atol, scale_floor) + eff_rtol * abs(exp_f)
        if abs(exp_f) > 0:
            max_rel = max(max_rel, err / abs(exp_f))
        if err > limit:
            return (
                False,
                f"{case_id} [{dim}d/{profile}/{stream}] col={col}: "
                f"expected={exp_f:.15e}, actual={act_f:.15e}, "
                f"error={err:.3e}, limit={limit:.3e}",
                max_rel,
            )

    return True, "Passed", max_rel
