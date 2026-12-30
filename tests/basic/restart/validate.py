#!/usr/bin/env python3
"""Validator for tests/restart (implicit, explicit, hybrid PIC restarts).

Flow per variant:
  1. Verify the uninterrupted two-session run reached cycle 10 with valid logs.
  2. Verify cycle-5 checkpoint files exist in PC/restartOUT/.
  3. Snapshot the uninterrupted cycle-10 real8 plot fields from PC/plots/.
  4. Copy PC/restartOUT/ -> PC/restartIN/, generate a standalone restart
     PARAM.in using `#INCLUDE PC/restartIN/FLEKS1_restart.H`, run FLEKS.exe
     (matching the MPI rank count in fleks_stdout.log) + PostProc.pl -v in a
     clean PC/plots/ directory.
  5. Compare overlapping energy-log cycles (5..10) and cycle-10 plot fields
     between the restarted run and uninterrupted reference (< 1e-10 rel diff).
"""
import glob
import logging
import math
import os
import re
import shutil
import struct
import subprocess

import numpy as np

logger = logging.getLogger(__name__)

RUN_DIR = "run_test"
_PLOT_RESULT = None

RTOL = 1e-10
ATOL = 1e-14

_EXCLUDED_RESTART_COMMANDS = {
    "#RESTART",
    "#NSTEP",
    "#TIMESIMULATION",
    "#TIMESTEP",
    "#DT",
    "#GEOMETRY",
    "#NCELL",
    "#MAXBLOCKSIZE",
    "#ELECTRON",
    "#PARTICLES",
    "#SUPID",
    "#TIMESTEPPING",
    "#TESTCASE",
    "#WAVEPERTURBATION",
    "#WAVEIC",
    "#GEMIC",
    "#BEAMIC",
    "#TOPHAT",
    "#FADEEV",
    "#FORCEFREE",
    "#SAVERESTART",
    "#STOP",
    "#RUN",
}


def set_run_dir(run_dir):
    """Point validator at the current run directory and reset cached state."""
    global RUN_DIR, _PLOT_RESULT
    RUN_DIR = run_dir
    _PLOT_RESULT = None


def _rel_close(a, b, rtol=RTOL, atol=ATOL):
    """Return True if arrays/scalars a and b are finite and match within rtol/atol."""
    a_arr = np.asarray(a, dtype=np.float64)
    b_arr = np.asarray(b, dtype=np.float64)
    if not (np.all(np.isfinite(a_arr)) and np.all(np.isfinite(b_arr))):
        return False
    diff = np.abs(a_arr - b_arr)
    scale = np.maximum(np.abs(a_arr), np.abs(b_arr))
    return bool(np.all(diff <= atol + rtol * scale))


def _max_rel_err(a, b):
    """Return max relative difference with ATOL floor, or inf if non-finite."""
    a_arr = np.asarray(a, dtype=np.float64)
    b_arr = np.asarray(b, dtype=np.float64)
    if not (np.all(np.isfinite(a_arr)) and np.all(np.isfinite(b_arr))):
        return float("inf")
    diff = np.abs(a_arr - b_arr)
    denom = np.maximum(np.maximum(np.abs(a_arr), np.abs(b_arr)), ATOL)
    return float(np.max(diff / denom))


def _read_rec(f):
    """Read one Fortran unformatted sequential record."""
    hdr = f.read(4)
    if len(hdr) < 4:
        raise ValueError("Unexpected EOF reading Fortran record header")
    (nbytes,) = struct.unpack("<i", hdr)
    payload = f.read(nbytes)
    if len(payload) < nbytes:
        raise ValueError(
            f"Truncated Fortran record payload: expected {nbytes}, got {len(payload)}"
        )
    ftr = f.read(4)
    if len(ftr) < 4:
        raise ValueError("Unexpected EOF reading Fortran record trailer")
    (nbytes2,) = struct.unpack("<i", ftr)
    if nbytes2 != nbytes:
        raise ValueError(f"Record marker mismatch: {nbytes} != {nbytes2}")
    return payload


def _read_real8_out(path):
    """Parse a real8 Fortran unformatted IDL .out plot file."""
    with open(path, "rb") as f:
        _header_str = _read_rec(f)
        n_step, sim_time, n_dim_out, n_param, n_var = struct.unpack(
            "<idiii", _read_rec(f)
        )
        n_dim = abs(n_dim_out)
        n_sizes = struct.unpack(f"<{n_dim}i", _read_rec(f))
        n_point = math.prod(n_sizes)
        params = (
            np.frombuffer(_read_rec(f), dtype="<f8").copy()
            if n_param > 0
            else np.array([], dtype=np.float64)
        )
        names = _read_rec(f).decode("ascii", errors="replace").split()
        coords = (
            np.frombuffer(_read_rec(f), dtype="<f8")
            .reshape(n_dim, n_point)
            .copy()
        )
        fields = [
            np.frombuffer(_read_rec(f), dtype="<f8").copy()
            for _ in range(n_var)
        ]

    return {
        "nStep": n_step,
        "time": sim_time,
        "dims": n_sizes,
        "params": params,
        "names": names[: n_dim + n_var],
        "coords": coords,
        "fields": fields,
    }


def _find_cycle10_out(plots_dir):
    """Locate the cycle-10 .out plot file inside plots_dir."""
    candidates = sorted(glob.glob(os.path.join(plots_dir, "*n*10.out")))
    if not candidates:
        candidates = sorted(glob.glob(os.path.join(plots_dir, "*.out")))
    for path in reversed(candidates):
        data = _read_real8_out(path)
        if data["nStep"] == 10:
            return path, data
    raise FileNotFoundError(
        f"No cycle-10 real8 .out plot file found in {plots_dir} "
        f"(candidates: {[os.path.basename(p) for p in candidates]})"
    )


def _read_pic_log_file(log_path):
    """Parse a FLEKS PC/plots/log_*.log diagnostic table into row dicts."""
    with open(log_path, "r") as f:
        lines = [ln.strip() for ln in f if ln.strip()]
    if len(lines) < 2:
        raise ValueError(f"Diagnostic log {log_path} has too few lines")

    def _is_number(tok):
        try:
            float(tok)
            return True
        except ValueError:
            return False

    # Find the column header row (last non-numeric row before data).
    hdr_idx = 0
    for idx, ln in enumerate(lines):
        toks = ln.split()
        if toks and _is_number(toks[0]):
            hdr_idx = max(0, idx - 1)
            break

    cols = lines[hdr_idx].split()
    rows = []
    for ln in lines[hdr_idx + 1 :]:
        parts = ln.split()
        if len(parts) < min(len(cols), 6) or not _is_number(parts[0]):
            continue
        row = {}
        for idx, (name, tok) in enumerate(zip(cols, parts)):
            if idx == 1 or name.lower() in ("it", "cycle", "step", "nstep", "istep"):
                row["cycle"] = int(float(tok))
            else:
                row[name] = float(tok)
        if "cycle" not in row and len(parts) >= 2:
            row["cycle"] = int(float(parts[1]))
        # Standard energy columns (indices 2..5: Etot, Ee, Eb, Epart).
        if len(parts) >= 6:
            row.setdefault("Etot", float(parts[2]))
            row.setdefault("Ee", float(parts[3]))
            row.setdefault("Eb", float(parts[4]))
            row.setdefault("Epart", float(parts[5]))
        rows.append(row)
    return rows


def _check_restart_out(restart_out_dir, test_name):
    """Verify required checkpoint header and MultiFab/particle files exist."""
    if not os.path.isdir(restart_out_dir):
        return f"Missing restart output directory {restart_out_dir}"

    required_files = ["FLEKS1_restart.H", "FLEKS1_amrex_restart.H"]
    for fname in required_files:
        if not os.path.isfile(os.path.join(restart_out_dir, fname)):
            return f"Missing {fname} in {restart_out_dir}"

    mf_prefixes = ["FLEKS1_nodeE", "FLEKS1_nodeB", "FLEKS1_centerB"]
    if test_name and "hybrid" in test_name.lower():
        mf_prefixes.extend(["FLEKS1_nodeHybridMomentsPrev", "FLEKS1_centerPeState"])

    for prefix in mf_prefixes:
        matches = glob.glob(os.path.join(restart_out_dir, f"{prefix}*_H"))
        if not matches:
            return f"Missing MultiFab header matching {prefix}*_H in {restart_out_dir}"

    if test_name and "momentfluid" in test_name.lower():
        # The fluid state replaces the particles of a species. With a PIC region
        # there are both, and the balance of the exchange between them.
        is_mixed = "mixed" in test_name.lower()
        is_region = "region" in test_name.lower()
        prefixes = ["FLEKS1_fluid1"]
        if not is_mixed:
            prefixes.append("FLEKS1_fluid0")
        if is_region:
            prefixes.extend(["FLEKS1_exchange0", "FLEKS1_exchange1"])
        for prefix in prefixes:
            if not glob.glob(os.path.join(restart_out_dir, f"{prefix}*_H")):
                return f"Missing {prefix}*_H in {restart_out_dir}"
        # The map of a region that changes.
        region_map = os.path.join(restart_out_dir, "FLEKS1_picRegion.txt")
        if os.path.isfile(region_map) != test_name.lower().endswith("region_move"):
            return f"{region_map} exists for a fixed region or is missing"
        if not (is_mixed or is_region):
            return None

    part_hdr = os.path.join(restart_out_dir, "FLEKS1_particles0", "Header")
    if not os.path.isfile(part_hdr):
        return f"Missing particle checkpoint header {part_hdr}"

    tallies_file = os.path.join(restart_out_dir, "FLEKS1_tallies.dat")
    if not os.path.isfile(tallies_file):
        return f"Missing restart tally file {tallies_file}"

    if test_name and "body" in test_name.lower():
        bnc_matches = glob.glob(os.path.join(restart_out_dir, "FLEKS1_bodyNetCharge*_H"))
        if not bnc_matches:
            return f"Missing MultiFab header matching FLEKS1_bodyNetCharge*_H in {restart_out_dir}"

    return None


def _detect_nprocs(run_dir):
    """Detect MPI process count used by the initial run from fleks_stdout.log."""
    stdout_log = os.path.join(run_dir, "fleks_stdout.log")
    if os.path.isfile(stdout_log):
        with open(stdout_log, "r", errors="replace") as f:
            text = f.read()
        m = re.search(r"MPI initialized with\s+(\d+)\s+MPI\s+process", text)
        if m:
            return max(1, int(m.group(1)))
    return 1


def _build_restart_param(orig_param_text):
    """Construct standalone restart PARAM.in text from session 1 of orig_param_text."""
    lines = orig_param_text.splitlines()
    session1_lines = []
    for ln in lines:
        toks = ln.split()
        if toks and toks[0].upper() == "#RUN":
            break
        session1_lines.append(ln)

    blocks = []
    cur_cmd = None
    cur_lines = []
    for ln in session1_lines:
        stripped = ln.strip()
        if stripped.startswith("#"):
            if cur_cmd is not None or cur_lines:
                blocks.append((cur_cmd, cur_lines))
            cur_cmd = stripped.split()[0].upper()
            cur_lines = [ln]
        else:
            cur_lines.append(ln)
    if cur_cmd is not None or cur_lines:
        blocks.append((cur_cmd, cur_lines))

    kept = []
    for cmd, blines in blocks:
        if cmd in _EXCLUDED_RESTART_COMMANDS:
            continue
        kept.append("\n".join(blines))

    parts = [
        "#INCLUDE\nPC/restartIN/FLEKS1_restart.H",
        *kept,
        "#SAVERESTART\nF                       doSaveRestart",
        "#STOP\n10                      MaxIter\n-1.0                    TimeMax",
    ]
    return "\n\n".join(parts) + "\n"


def _run_extra(param, restart_in=None):
    """Run a deck in a folder of its own.

    Returns the exit code, the output and the path of a copy of the restart files.
    """
    path = os.path.join(RUN_DIR, "extra")
    shutil.rmtree(path, ignore_errors=True)
    saved = os.path.join(RUN_DIR, "extra_restart")
    try:
        for folder in ("plots", "restartOUT"):
            os.makedirs(os.path.join(path, "PC", folder))
        if restart_in:
            shutil.copytree(restart_in, os.path.join(path, "PC", "restartIN"))
        with open(os.path.join(path, "PARAM.in"), "w") as f:
            f.write(param)
        res = subprocess.run(
            [os.path.realpath(os.path.join(RUN_DIR, "FLEKS.exe"))],
            cwd=path,
            capture_output=True,
            text=True,
            timeout=120,
        )
        shutil.rmtree(saved, ignore_errors=True)
        shutil.move(os.path.join(path, "PC", "restartOUT"), saved)
        return res.returncode, res.stdout + res.stderr, saved
    finally:
        shutil.rmtree(path, ignore_errors=True)


def _check_needs_commands(restart_param, restart_out, commands, message):
    """A restart without these commands must stop with a message. None if it does."""
    param = restart_param
    for command in commands:
        param, n = re.subn(rf"(?m)^{command}\n(?:(?!#).*\n)*", "", param)
        if n != 1:
            return f"The deck has no {command}"
    code, out, saved = _run_extra(param, restart_out)
    shutil.rmtree(saved)
    if code == 0 or message not in out:
        return f"A restart without {commands} did not stop as expected"
    return None


def _check_former_fluid(orig_param, restart_param):
    """Fluids that became particles leave old files in the restart folder. A
    restart with fluids must not use them. None if it stops."""
    # The second session also writes restart files, now without fluids.
    param, n = re.subn(
        r"(?ms)^#RUN\n.*?^#STOP",
        "#RUN\n\n#MOMENTFLUID\nF\t\tuseMomentFluid\n\n#STOP",
        orig_param,
    )
    if n != 1:
        return "The deck needs one later session"
    code, out, saved = _run_extra(param)
    try:
        if code != 0:
            return "The change from fluids to particles failed"
        if not glob.glob(os.path.join(saved, "*_fluid0_*")):
            return "The restart folder has no old fluid files"
        restart_in = saved + "_in"
        shutil.rmtree(restart_in, ignore_errors=True)
        os.rename(saved, restart_in)
        code, out, saved = _run_extra(restart_param, restart_in)
        shutil.rmtree(restart_in)
        if code == 0 or "#MOMENTFLUID does not match" not in out:
            return "A restart used the old files of fluids that became particles"
        return None
    finally:
        shutil.rmtree(saved, ignore_errors=True)


def validate_log(pic_diags=None, test_name=None):
    """Run checkpoint-restart comparison and validate energy logs (cycles 5..10)."""
    global _PLOT_RESULT
    _PLOT_RESULT = None

    if not pic_diags or len(pic_diags) < 11:
        got = len(pic_diags) if pic_diags else 0
        return False, f"Uninterrupted run log incomplete (expected >= 11 entries, got {got})"

    if pic_diags[-1].get("cycle") != 10:
        return False, f"Expected final uninterrupted cycle 10, got {pic_diags[-1].get('cycle')}"

    for row in pic_diags:
        for key in ("Etot", "Eb", "Ee", "Epart"):
            if key in row and not math.isfinite(row[key]):
                return False, f"Non-finite {key} in uninterrupted log at cycle {row.get('cycle')}"

    restart_out = os.path.join(RUN_DIR, "PC", "restartOUT")
    err = _check_restart_out(restart_out, test_name)
    if err is not None:
        return False, err

    plots_dir = os.path.join(RUN_DIR, "PC", "plots")
    try:
        _, ref_plot = _find_cycle10_out(plots_dir)
    except Exception as exc:
        return False, f"Failed to read uninterrupted cycle-10 plot: {exc}"

    param_path = os.path.join(RUN_DIR, "PARAM.in")
    with open(param_path, "r") as f:
        orig_param = f.read()

    restart_param = _build_restart_param(orig_param)
    restart_in = os.path.join(RUN_DIR, "PC", "restartIN")
    plots_backup = os.path.join(RUN_DIR, "PC", "plots_uninterrupted")
    nprocs = _detect_nprocs(RUN_DIR)

    try:
        if os.path.exists(restart_in):
            shutil.rmtree(restart_in)
        shutil.copytree(restart_out, restart_in)

        if os.path.exists(plots_backup):
            shutil.rmtree(plots_backup)
        shutil.move(plots_dir, plots_backup)
        os.makedirs(plots_dir, exist_ok=True)

        with open(param_path, "w") as f:
            f.write(restart_param)

        cmd = (
            ["mpirun", "-n", str(nprocs), "./FLEKS.exe"]
            if nprocs > 1
            else ["./FLEKS.exe"]
        )
        logger.debug("Running restart phase in %s: %s", RUN_DIR, " ".join(cmd))
        res = subprocess.run(
            cmd,
            cwd=RUN_DIR,
            capture_output=True,
            text=True,
            timeout=120,
        )
        if res.returncode != 0:
            tail = (res.stdout + "\n" + res.stderr)[-1200:]
            return False, f"Restarted FLEKS.exe failed (rc={res.returncode}):\n{tail}"

        pp_cmd = ["./PostProc.pl", "-v"]
        if not os.path.exists(os.path.join(RUN_DIR, "PostProc.pl")):
            pp_cmd = ["perl", "PostProc.pl", "-v"]
        pp_res = subprocess.run(
            pp_cmd,
            cwd=RUN_DIR,
            capture_output=True,
            text=True,
            timeout=60,
        )
        if pp_res.returncode != 0:
            tail = (pp_res.stdout + "\n" + pp_res.stderr)[-1200:]
            return False, f"PostProc.pl failed after restart (rc={pp_res.returncode}):\n{tail}"

        log_files = sorted(glob.glob(os.path.join(plots_dir, "log_*.log")))
        if not log_files:
            return False, "No diagnostic log_*.log written by restarted run"

        rst_rows = _read_pic_log_file(log_files[-1])
        if not rst_rows or rst_rows[-1]["cycle"] != 10:
            last_c = rst_rows[-1]["cycle"] if rst_rows else None
            return False, f"Restarted run ended at cycle {last_c} (expected 10)"

        ref_by_cycle = {r["cycle"]: r for r in pic_diags}
        expected_cycles = list(range(5, 11))
        overlap_cycles = [r["cycle"] for r in rst_rows]
        if overlap_cycles != expected_cycles:
            return (
                False,
                f"Expected restarted log cycles {expected_cycles}, got {overlap_cycles}",
            )

        if test_name and "region" in test_name.lower():
            # Without both commands the run would be full PIC and lose the fluid.
            cases = [(["#PICREGION"], "#PICREGION")]
            cases.append((["#PICREGION", "#MOMENTFLUID"], "#MOMENTFLUID"))
            if test_name.lower().endswith("region_move"):
                # The region would jump back to its first position.
                cases = [(["#DYNAMICREGION"] + c, name) for c, name in cases]
                cases.append((["#DYNAMICREGION"], "#PICREGION"))
            for commands, name in cases:
                err = _check_needs_commands(
                    restart_param, restart_out, commands, f"{name} does not match"
                )
                if err is not None:
                    return False, err

        if test_name and test_name.lower().endswith("momentfluid"):
            err = _check_former_fluid(orig_param, restart_param)
            if err is not None:
                return False, err

        def _read_tallies_file(path):
            with open(path, "r") as tf:
                tokens = tf.read().split()
            if len(tokens) < 3 or tokens[0] != "FLEKS_TALLIES_V1":
                raise ValueError(f"Invalid header in tally file {path}")
            f_spec, f_num = int(tokens[1]), int(tokens[2])
            vals = [float(t) for t in tokens[3:]]
            if len(vals) != f_spec * f_num or not all(math.isfinite(v) for v in vals):
                raise ValueError(
                    f"Unexpected tally count or non-finite value in {path}: "
                    f"expected {f_spec * f_num}, got {len(vals)}"
                )
            return f_spec, f_num, [vals[i * f_num : (i + 1) * f_num] for i in range(f_spec)]

        is_body = bool(test_name and "body" in test_name.lower())
        required_body_tallies = (
            "nBodyAbsorb",
            "qBodyAbsorb",
            "mBodyAbsorb",
            "qBodyS0",
            "qBodyS1",
        )

        def _is_tally_col(name):
            return (
                name in (
                    "nBodyAbsorb",
                    "qBodyAbsorb",
                    "mBodyAbsorb",
                    "nBodyInject",
                    "mBodyInject",
                )
                or name.startswith(("mIn_", "mOut_", "qBodyS"))
            )

        max_log_err = 0.0
        checked_tallies = 0
        for rrow in rst_rows:
            cyc = rrow["cycle"]
            if cyc not in ref_by_cycle:
                return False, f"Cycle {cyc} missing from uninterrupted reference log"
            urow = ref_by_cycle[cyc]
            for key in ("Etot", "Eb", "Ee", "Epart"):
                if key not in rrow or key not in urow:
                    return (
                        False,
                        f"Missing required energy column '{key}' at cycle {cyc}",
                    )
                err_val = _max_rel_err(rrow[key], urow[key])
                max_log_err = max(max_log_err, err_val)
                if not _rel_close(rrow[key], urow[key]):
                    return (
                        False,
                        f"Log mismatch at cycle {cyc} {key}: "
                        f"restart={rrow[key]:.15e}, uninterrupted={urow[key]:.15e} "
                        f"(rel_err={err_val:.2e})",
                    )
            if is_body:
                for key in required_body_tallies:
                    if key not in rrow or key not in urow:
                        return (
                            False,
                            f"Missing required body/face tally column '{key}' at cycle {cyc}",
                        )
            tally_union = sorted({k for k in rrow if _is_tally_col(k)} | {k for k in urow if _is_tally_col(k)})
            for key in tally_union:
                if key not in rrow or key not in urow:
                    return (
                        False,
                        f"Tally column '{key}' missing from "
                        f"{'restarted' if key not in rrow else 'uninterrupted'} "
                        f"log at cycle {cyc}",
                    )
                err_val = _max_rel_err(rrow[key], urow[key])
                max_log_err = max(max_log_err, err_val)
                checked_tallies += 1
                if not _rel_close(rrow[key], urow[key]):
                    return (
                        False,
                        f"Tally mismatch at cycle {cyc} {key}: "
                        f"restart={rrow[key]:.15e}, uninterrupted={urow[key]:.15e} "
                        f"(rel_err={err_val:.2e})",
                    )
        if is_body:
            last_r = rst_rows[-1]
            if not (last_r["nBodyAbsorb"] > 0.0):
                return (
                    False,
                    f"Expected positive nBodyAbsorb at cycle 10 in body restart test, "
                    f"got {last_r['nBodyAbsorb']}",
                )
            # Verify cycle-5 checkpoint tallies recorded nonzero x- face absorption
            # for both species (absorb BCs do not emit mOut_* log columns).
            c5_path = os.path.join(restart_in, "FLEKS1_tallies.dat")
            c5_spec, c5_num, c5_vals = _read_tallies_file(c5_path)
            if c5_spec != 2 or c5_num != 35:
                return (
                    False,
                    f"Unexpected tally table shape in {c5_path}: {c5_spec}x{c5_num}",
                )
            for s in range(c5_spec):
                qom_sign = -1.0 if s == 0 else 1.0
                if not (
                    c5_vals[s][11] > 0.0
                    and c5_vals[s][17] > 0.0
                    and c5_vals[s][29] > 0.0
                    and qom_sign * c5_vals[s][23] > 0.0
                ):
                    return (
                        False,
                        f"Unexpected x- tally sign for species {s} at cycle 5: "
                        f"faceOutMass={c5_vals[s][11]}, count={c5_vals[s][17]}, "
                        f"charge={c5_vals[s][23]}, mass={c5_vals[s][29]}",
                    )
                if not _rel_close(c5_vals[s][29], c5_vals[s][11], rtol=1e-12, atol=1e-12):
                    return (
                        False,
                        f"Cycle-5 x- absorbTallyMass (slot 29) mismatch vs "
                        f"faceOutMass (slot 11) for species {s}: "
                        f"{c5_vals[s][29]:.15e} vs {c5_vals[s][11]:.15e}",
                    )

        try:
            _, rst_plot = _find_cycle10_out(plots_dir)
        except Exception as exc:
            _PLOT_RESULT = (False, f"Failed to read restarted cycle-10 plot: {exc}")
        else:
            if not _rel_close(rst_plot["coords"], ref_plot["coords"]):
                _PLOT_RESULT = (False, "Cycle-10 plot coordinates differ after restart")
            elif len(rst_plot["fields"]) != len(ref_plot["fields"]):
                _PLOT_RESULT = (
                    False,
                    f"Cycle-10 variable count mismatch: {len(rst_plot['fields'])} vs {len(ref_plot['fields'])}",
                )
            else:
                # For body_implicit, depleted wake cells behind the sphere with
                # light electrons (m_e=0.04) and EFieldTol=1e-12 can amplify
                # sub-1e-12 GMRES/round-off to ~1e-10..1e-9 pointwise; scale
                # the floor by the field peak while keeping logs/tallies at 1e-10.
                max_field_err = 0.0
                worst_var = ""
                for idx, (ra, ua) in enumerate(zip(rst_plot["fields"], ref_plot["fields"])):
                    field_rtol = 1e-9 if is_body else RTOL
                    field_peak = float(np.max(np.abs(ua))) if np.size(ua) else 0.0
                    field_atol = max(ATOL, 1e-9 * field_peak) if is_body else ATOL
                    denom = np.maximum(np.maximum(np.abs(ra), np.abs(ua)), field_atol)
                    if not (np.all(np.isfinite(ra)) and np.all(np.isfinite(ua))):
                        verr = float("inf")
                    else:
                        verr = float(np.max(np.abs(ra - ua) / denom))
                    if verr > max_field_err:
                        max_field_err = verr
                        n_dim = rst_plot["coords"].shape[0]
                        worst_var = (
                            rst_plot["names"][n_dim + idx]
                            if n_dim + idx < len(rst_plot["names"])
                            else f"var{idx}"
                        )
                    if not _rel_close(ra, ua, rtol=field_rtol, atol=field_atol):
                        _PLOT_RESULT = (
                            False,
                            f"Cycle-10 field mismatch in {worst_var}: "
                            f"max_rel_err={verr:.2e} > {field_rtol:.1e}",
                        )
                        break
                if _PLOT_RESULT is None:
                    _PLOT_RESULT = (
                        True,
                        f"Passed (cycle-10 {len(rst_plot['fields'])} real8 fields match; "
                        f"max rel diff {max_field_err:.2e} in {worst_var})",
                    )

        # Deterministically verify all 35x2 restart tally slots round-trip
        # across load -> 1-step advance -> save -> load, and confirm a present
        # but corrupt/truncated tally checkpoint is rejected.
        if is_body:
            tally_in_path = os.path.join(restart_in, "FLEKS1_tallies.dat")
            seeded = [
                [1000.0 + 100.0 * s + 1.5 * j for j in range(c5_num)]
                for s in range(c5_spec)
            ]
            with open(tally_in_path, "w") as tf:
                tf.write(f"FLEKS_TALLIES_V1 {c5_spec} {c5_num}\n")
                for s in range(c5_spec):
                    tf.write(" ".join(f"{v:.17e}" for v in seeded[s]) + "\n")

            seed_param = re.sub(
                r"#SAVERESTART\s*\n.*?\n(?=#STOP)",
                "#SAVERESTART\nT                       doSaveRestart\n"
                "1                       dnSaveRestart\n"
                "-1.0                    dtSaveRestart\n\n",
                restart_param,
                flags=re.DOTALL,
            )
            seed_param = re.sub(
                r"#STOP\s*\n\s*10\s+",
                "#STOP\n6                       ",
                seed_param,
            )
            with open(param_path, "w") as f:
                f.write(seed_param)

            for old_log in glob.glob(os.path.join(plots_dir, "log_*.log")):
                os.remove(old_log)
            tally_out_path = os.path.join(restart_out, "FLEKS1_tallies.dat")
            if os.path.exists(tally_out_path):
                os.remove(tally_out_path)

            seed_res = subprocess.run(
                cmd,
                cwd=RUN_DIR,
                capture_output=True,
                text=True,
                timeout=60,
            )
            if seed_res.returncode != 0:
                tail = (seed_res.stdout + "\n" + seed_res.stderr)[-1200:]
                return False, f"Seeded tally round-trip restart failed (rc={seed_res.returncode}):\n{tail}"

            seed_logs = sorted(glob.glob(os.path.join(plots_dir, "log_*.log")))
            if not seed_logs:
                return False, "No diagnostic log_*.log written by seeded tally round-trip run"
            seed_rows = _read_pic_log_file(seed_logs[-1])
            if [r["cycle"] for r in seed_rows] != [5, 6]:
                return (
                    False,
                    f"Expected seeded round-trip log cycles [5, 6], got {[r['cycle'] for r in seed_rows]}",
                )

            seed_c5 = seed_rows[0]
            expected_c5 = {
                "nBodyAbsorb": sum(seeded[s][0] for s in range(c5_spec)),
                "qBodyAbsorb": sum(seeded[s][1] for s in range(c5_spec)),
                "mBodyAbsorb": sum(seeded[s][2] for s in range(c5_spec)),
                "qBodyS0": seeded[0][1],
                "qBodyS1": seeded[1][1],
            }
            for key, exp_val in expected_c5.items():
                if not _rel_close(seed_c5[key], exp_val, rtol=1e-12, atol=1e-12):
                    return (
                        False,
                        f"Seeded cycle-5 log {key} mismatch: got {seed_c5[key]:.15e}, "
                        f"expected {exp_val:.15e}",
                    )

            if not os.path.isfile(tally_out_path):
                return False, f"Seeded round-trip run did not write {tally_out_path}"
            o_spec, o_num, o_vals = _read_tallies_file(tally_out_path)
            if o_spec != c5_spec or o_num != c5_num:
                return (
                    False,
                    f"Seeded output tally table shape mismatch: {o_spec}x{o_num} vs {c5_spec}x{c5_num}",
                )

            # Untouched slots: bodyInject (3..4), faceInMass (5..10), y/z faces
            # for faceOutMass (13..16), absorbTallyCount (19..22),
            # absorbTallyCharge (25..28), absorbTallyMass (31..34).
            untouched_slots = (
                (3, 4)
                + tuple(range(5, 11))
                + tuple(range(13, 17))
                + tuple(range(19, 23))
                + tuple(range(25, 29))
                + tuple(range(31, 35))
            )
            for s in range(c5_spec):
                for j in untouched_slots:
                    if not _rel_close(o_vals[s][j], seeded[s][j], rtol=1e-12, atol=1e-12):
                        return (
                            False,
                            f"Tally slot ({s}, {j}) changed unexpectedly during round-trip: "
                            f"got {o_vals[s][j]:.15e}, expected {seeded[s][j]:.15e}",
                        )
                # Body-absorb slots accumulate monotonically (charge may be +/-).
                if not (o_vals[s][0] >= seeded[s][0] and o_vals[s][2] >= seeded[s][2]):
                    return (
                        False,
                        f"Body absorb count/mass decreased for species {s}: "
                        f"({o_vals[s][0]}, {o_vals[s][2]}) < ({seeded[s][0]}, {seeded[s][2]})",
                    )
                # x- absorbing face must accumulate strictly on cycle 6 for both
                # species, with negative electron charge and positive mass matching
                # faceOutMass.
                qom_sign = -1.0 if s == 0 else 1.0
                for j in (11, 17, 29):
                    if not (o_vals[s][j] > seeded[s][j]):
                        return (
                            False,
                            f"Expected x- tally slot ({s}, {j}) to increase above seeded "
                            f"{seeded[s][j]:.15e}, got {o_vals[s][j]:.15e}",
                        )
                if not (qom_sign * (o_vals[s][23] - seeded[s][23]) > 0.0):
                    return (
                        False,
                        f"Expected x- absorbTallyCharge slot ({s}, 23) to move by sign "
                        f"{qom_sign:+.0f} from seeded {seeded[s][23]:.15e}, "
                        f"got {o_vals[s][23]:.15e}",
                    )
                if not _rel_close(
                    o_vals[s][29] - seeded[s][29],
                    o_vals[s][11] - seeded[s][11],
                    rtol=1e-12,
                    atol=1e-12,
                ):
                    return (
                        False,
                        f"x- absorbTallyMass delta (slot 29) mismatch vs "
                        f"faceOutMass delta (slot 11) for species {s}: "
                        f"{o_vals[s][29] - seeded[s][29]:.15e} vs "
                        f"{o_vals[s][11] - seeded[s][11]:.15e}",
                    )
                # x+ absorbing face must remain monotonic relative to seeded, with
                # charge signed by qomSign and mass delta matching faceOutMass.
                for j in (12, 18, 30):
                    if not (o_vals[s][j] >= seeded[s][j]):
                        return (
                            False,
                            f"Expected x+ tally slot ({s}, {j}) >= seeded "
                            f"{seeded[s][j]:.15e}, got {o_vals[s][j]:.15e}",
                        )
                if not (qom_sign * (o_vals[s][24] - seeded[s][24]) >= 0.0):
                    return (
                        False,
                        f"Expected x+ absorbTallyCharge slot ({s}, 24) to move monotonically "
                        f"by sign {qom_sign:+.0f} from seeded {seeded[s][24]:.15e}, "
                        f"got {o_vals[s][24]:.15e}",
                    )
                if not _rel_close(
                    o_vals[s][30] - seeded[s][30],
                    o_vals[s][12] - seeded[s][12],
                    rtol=1e-12,
                    atol=1e-12,
                ):
                    return (
                        False,
                        f"x+ absorbTallyMass delta (slot 30) mismatch vs "
                        f"faceOutMass delta (slot 12) for species {s}: "
                        f"{o_vals[s][30] - seeded[s][30]:.15e} vs "
                        f"{o_vals[s][12] - seeded[s][12]:.15e}",
                    )

            # Summed body-absorb deltas over step 5->6 must match uninterrupted log deltas.
            ref_c5, ref_c6 = ref_by_cycle[5], ref_by_cycle[6]
            for slot_idx, col in ((0, "nBodyAbsorb"), (1, "qBodyAbsorb"), (2, "mBodyAbsorb")):
                exp_total = sum(seeded[s][slot_idx] for s in range(c5_spec)) + (ref_c6[col] - ref_c5[col])
                got_total = sum(o_vals[s][slot_idx] for s in range(c5_spec))
                if not _rel_close(got_total, exp_total, rtol=1e-10, atol=1e-12):
                    return (
                        False,
                        f"Seeded round-trip summed {col} mismatch at cycle 6: "
                        f"got {got_total:.15e}, expected {exp_total:.15e}",
                    )
            for s, qcol in ((0, "qBodyS0"), (1, "qBodyS1")):
                exp_q = seeded[s][1] + (ref_c6[qcol] - ref_c5[qcol])
                if not _rel_close(o_vals[s][1], exp_q, rtol=1e-10, atol=1e-12):
                    return (
                        False,
                        f"Seeded round-trip {qcol} mismatch at cycle 6: "
                        f"got {o_vals[s][1]:.15e}, expected {exp_q:.15e}",
                    )

            with open(param_path, "w") as f:
                f.write(restart_param)
            with open(tally_in_path, "w") as tf:
                tf.write("FLEKS_TALLIES_V1 2 35\n1.0 2.0\n")
            bad_res = subprocess.run(
                cmd,
                cwd=RUN_DIR,
                capture_output=True,
                text=True,
                timeout=60,
            )
            if bad_res.returncode == 0:
                return (
                    False,
                    "Restart silently accepted a truncated FLEKS1_tallies.dat",
                )

        return (
            True,
            f"Passed (cycles {overlap_cycles[0]}..{overlap_cycles[-1]} log energies "
            f"and {checked_tallies} tally checks match uninterrupted run, "
            f"nprocs={nprocs}, max rel diff={max_log_err:.2e})",
        )
    finally:
        with open(param_path, "w") as f:
            f.write(orig_param)
        if os.path.exists(restart_in):
            shutil.rmtree(restart_in)
        if os.path.exists(plots_backup):
            shutil.rmtree(plots_backup)


def validate_plot(test_name=None):
    """Return cached cycle-10 real8 plot comparison from validate_log()."""
    if _PLOT_RESULT is not None:
        return _PLOT_RESULT
    return False, "Plot comparison was not completed during validate_log()"
