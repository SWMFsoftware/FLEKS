#!/usr/bin/env python3
"""Validator for tests/resample_cfl."""

import logging
import math
import os
import re
import statistics
import struct

from tests._shared import run_dir as _run_dir

logger = logging.getLogger(__name__)

set_run_dir = _run_dir.set_run_dir

_CYCLE_RE = re.compile(
    r"Cycle\s+(\d+)\s+\|\s+t\s*=\s*([0-9.eE+-]+)\s*\(s\)\s*\|\s+"
    r"dt\s*=\s*([0-9.eE+-]+)\s*\(s\).*?max\(uth\)\s*=\s*\[([^\]]+)\]"
)
_MERGE_ACC_RE = re.compile(r"Pts::merge_particles_accurate\s+(\d+)")


def _read_stdout_info():
    run_dir = _run_dir.RUN_DIR
    log_path = os.path.join(run_dir, "fleks_stdout.log")
    if not os.path.isfile(log_path):
        return [], 0
    cycles = []
    merge_calls = 0
    with open(log_path, "r", errors="replace") as f:
        for line in f:
            m = _CYCLE_RE.search(line)
            if m:
                uth = [float(tok.strip()) for tok in m.group(4).split(",")]
                cycles.append(
                    (int(m.group(1)), float(m.group(2)), float(m.group(3)), uth)
                )
            m2 = _MERGE_ACC_RE.search(line)
            if m2:
                merge_calls = max(merge_calls, int(m2.group(1)))
    return cycles, merge_calls


def _read_restart_species_weights(species_idx):
    run_dir = _run_dir.RUN_DIR
    pdir = os.path.join(
        run_dir, "PC", "restartOUT", f"FLEKS1_particles{species_idx}"
    )
    hdr_path = os.path.join(pdir, "Header")
    if not os.path.isfile(hdr_path):
        return []
    with open(hdr_path, "r") as f:
        lines = [ln.strip() for ln in f if ln.strip() != ""]

    ndim = int(lines[1])
    nreal = int(lines[2])
    pos = 3 + nreal
    nint = int(lines[pos])
    pos += 1 + nint
    ngrids = int(lines[pos + 4])
    int_bytes = (2 + nint) * 4
    nfloat = ndim + nreal
    rec_fmt = f"<{nfloat}d"

    weights = []
    files_cache = {}
    for g in range(ngrids):
        which, count, offset = map(int, lines[pos + 5 + g].split())
        if count <= 0:
            continue
        files_cache.setdefault(which, []).append((count, offset))

    for which, chunks in files_cache.items():
        data_path = os.path.join(pdir, "Level_0", f"DATA_{which:05d}")
        with open(data_path, "rb") as f:
            for count, offset in chunks:
                f.seek(offset + count * int_bytes)
                buf = f.read(count * nfloat * 8)
                for row in struct.iter_unpack(rec_fmt, buf):
                    weights.append(abs(row[ndim + 3]))
    return weights


def validate_log(pic_diags=None, test_name=None):
    if not pic_diags or len(pic_diags) < 5:
        return False, "missing or incomplete PIC log"

    for entry in pic_diags:
        for k, v in entry.items():
            if isinstance(v, float) and not math.isfinite(v):
                return False, f"non-finite log entry in {k}"

    cycles, merge_calls = _read_stdout_info()
    if len(cycles) < 5:
        return False, f"expected >= 5 reported cycles in stdout.log, got {len(cycles)}"

    reasons = []

    def check(cond, msg):
        logger.debug("    %s: %s", "OK  " if cond else "FAIL", msg)
        if not cond:
            reasons.append(msg)

    dts = [c[2] for c in cycles]
    check(
        all(math.isfinite(dt) and dt > 0.0 for dt in dts),
        "non-positive or non-finite dt",
    )

    tname = test_name or ""
    growth_lim = 1.15 if tname.endswith("hybrid_cfl") else 1.10
    max_ratio = max(dts[k] / dts[k - 1] for k in range(1, len(dts)))
    check(
        max_ratio <= growth_lim + 1.0e-4,
        f"dt growth ratio {max_ratio:.6f} exceeded {growth_lim}",
    )

    if tname.endswith("fallback"):
        # cflDensityFloorRatio = 2.0 puts 100% of active nodes below nFloor, so
        # fallback runs and uMaxCap = 0.5 c_sim sets dt = (cfl*dx/0.5)*(lNorm/uNorm)
        # = (0.2*0.5/0.5)*(1e5/3e6) = 0.006667 s (vs ~0.00098 s uncapped at T=5e7 K).
        check(
            0.0063 <= min(dts) <= 0.0070,
            f"fallback dt outside expected uMaxCap value (~0.00667 s): min={min(dts):.5f}",
        )
    elif tname.endswith("hybrid_cfl"):
        check(
            min(dts) > 0.01,
            f"hybrid dt unexpectedly small: min={min(dts):.5f}",
        )
    elif tname.endswith("accurate_merge"):
        check(
            merge_calls > 0,
            f"expected Pts::merge_particles_accurate calls > 0, got {merge_calls}",
        )
        for sp in (0, 1):
            weights = _read_restart_species_weights(sp)
            check(len(weights) > 0, f"missing restart weights for species {sp}")
            if weights:
                w_min = min(weights)
                w_med = statistics.median(weights)
                check(
                    w_med > 0.0 and (w_min / w_med) > 1.0e-2,
                    f"species {sp} dust weight collapse: min={w_min:.3e}, median={w_med:.3e}",
                )
    else:
        # Base variant: at Cycle 1 (before #BODYRESERVOIR injects), all cells have
        # n = 0.002 < #VACUUM = 0.01 so fallback runs. From Cycle 2 onward, the
        # T = 1e5 K reservoir (n = 2.0 > #VACUUM) masks out the T = 5e7 K ambient
        # electrons (> 1 c) and dt ramps upward smoothly at dtGrowthMax = 1.10x.
        post_uthe = [c[3][1] for c in cycles[2:]]
        check(
            bool(post_uthe) and max(post_uthe) < 0.35,
            f"sub-vacuum hot ambient electrons leaked into post-fill max(uth_e)={max(post_uthe or [99.0]):.4f}c",
        )
        check(
            dts[-1] > 2.0 * dts[0],
            f"expected dt to ramp upward after reservoir masked sub-vacuum ambient: start={dts[0]:.5f}s, end={dts[-1]:.5f}s",
        )

        # Open boundary at x- and x+ has n = 0.002 < #VACUUM = 0.01 -> zero open influx.
        last = pic_diags[-1]
        in_xm = last.get("mIn_xm_S1", 0.0)
        in_xp = last.get("mIn_xp_S1", 0.0)
        check(
            in_xm == 0.0 and in_xp == 0.0,
            f"open BC injected below #VACUUM: mIn_xm_S1={in_xm:.3e}, mIn_xp_S1={in_xp:.3e}",
        )

        weights = _read_restart_species_weights(1)
        check(len(weights) > 0, "missing restart electron particle weights")
        if weights:
            w_min = min(weights)
            w_med = statistics.median(weights)
            # #BODYRESERVOIR injects small incremental top-up weights (~1e-3..1e-2 of
            # nominal), whereas dust collapse produces weights << 1e-6 of median.
            check(
                w_med > 0.0 and (w_min / w_med) > 1.0e-4,
                f"collapsed electron dust weights detected: min={w_min:.3e}, median={w_med:.3e}",
            )

    if reasons:
        return False, "; ".join(reasons)
    return (
        True,
        f"Passed ({len(cycles)} cycles, dt=[{min(dts):.4g}, {max(dts):.4g}]s, "
        f"max_growth={max_ratio:.4f}x, merge_calls={merge_calls})",
    )
