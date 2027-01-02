#!/usr/bin/env python3
"""Validator for tests/amr_dive_inflow (AMR + div(E) + inflow + co-moving B0)."""
import glob
import logging
import math
import os

import numpy as np

RUN_DIR = "run_test"
NHEADER = 5
ME = 0.0625
MI = 1.0
MAX_ETOT_DRIFT = 0.15
COMOVING_MAX_ETOT_DRIFT = 0.05
COMOVING_MAX_EE_RATIO = 10.0
WARNING_PREFIX = "WARNING [Pic::SetTargetPPC]"
WARNING_NEEDLE = (
    f"{WARNING_PREFIX}: L1 refinement is only 2 L0 cell(s) "
    "from the inflow face (x+)"
)

logger = logging.getLogger(__name__)


def set_run_dir(run_dir):
    """Point the validator at the current run directory."""
    global RUN_DIR
    RUN_DIR = run_dir


def _is_comoving_b0(test_name):
    return bool(test_name and "comoving_b0" in test_name)


def _is_comoving_b0_implicit1(test_name):
    return bool(test_name and "comoving_b0_implicit1" in test_name)


def _is_hybrid_presplit(test_name):
    return bool(test_name and "hybrid_presplit" in test_name)


def _load_frame(path):
    """Parse one PostIDL ASCII .out frame with upper-cased column keys."""
    with open(path, "r", encoding="latin-1") as f:
        lines = f.read().splitlines()
    if len(lines) <= NHEADER:
        return None
    names = [tok.upper() for tok in lines[NHEADER - 1].split()]
    rows = []
    for ln in lines[NHEADER:]:
        cols = ln.split()
        if len(cols) >= 5:
            rows.append(cols)
    if len(rows) < 4:
        return None
    # PostIDL appends scalar footer parameter names after column names on line 5.
    ncol = min(len(rows[0]), len(names))
    arr = np.array([r[:ncol] for r in rows], dtype=float)
    return {names[i]: arr[:, i] for i in range(ncol)}


def _read_level_particles(run_dir, species_idx, level=1, return_weights=False):
    """Read 3D (x, y, z[, q]) restart particle data from *level*."""
    pdir = os.path.join(
        run_dir, "PC", "restartOUT", f"FLEKS1_particles{species_idx}"
    )
    hdr_path = os.path.join(pdir, "Header")
    if not os.path.isfile(hdr_path):
        return None, f"Missing restart Header at {hdr_path}"
    with open(hdr_path, "r", encoding="utf-8") as f:
        lines = [ln.strip() for ln in f if ln.strip() != ""]

    ndim = int(lines[1])
    nreal = int(lines[2])
    pos = 3 + nreal
    nint = int(lines[pos])
    pos += 1 + nint
    # Header fields: is_checkpoint, nparticles, maxnextid, finest_level.
    finest_lev = int(lines[pos + 3])
    pos += 4
    if finest_lev < level or ndim != 3:
        return None, (
            f"Expected 3D restart with level >= {level}, "
            f"got ndim={ndim}, finest_lev={finest_lev}"
        )
    ngrids = [int(lines[pos + lev]) for lev in range(finest_lev + 1)]
    pos += finest_lev + 1
    for lev in range(level):
        pos += ngrids[lev]

    int_bytes = (2 + nint) * 4
    nfloat = ndim + nreal
    chunks = {}
    for g in range(ngrids[level]):
        which, count, offset = map(int, lines[pos + g].split())
        if count > 0:
            chunks.setdefault(which, []).append((count, offset))

    xs, ys, zs, qs = [], [], [], []
    for which, clist in chunks.items():
        data_path = os.path.join(pdir, f"Level_{level}", f"DATA_{which:05d}")
        if not os.path.isfile(data_path):
            return None, f"Missing restart data file at {data_path}"
        with open(data_path, "rb") as f:
            for count, offset in clist:
                f.seek(offset + count * int_bytes)
                raw = f.read(count * nfloat * 8)
                if len(raw) != count * nfloat * 8:
                    return None, f"Short read in {data_path} (got {len(raw)} bytes)"
                arr = np.frombuffer(raw, dtype="<f8").reshape(count, nfloat)
                xs.append(arr[:, 0])
                ys.append(arr[:, 1])
                zs.append(arr[:, 2])
                if return_weights:
                    qs.append(arr[:, 6])

    if not xs:
        return None, f"No Level_{level} particles found for species {species_idx}"

    if return_weights:
        return (
            np.concatenate(xs),
            np.concatenate(ys),
            np.concatenate(zs),
            np.concatenate(qs),
        ), None
    return (np.concatenate(xs), np.concatenate(ys), np.concatenate(zs)), None


def _face_pileup_frac(coord, spacing, tol_frac=0.01):
    """Fraction of positions within *tol_frac* * *spacing* of k * *spacing*."""
    dist = np.abs(coord / spacing - np.round(coord / spacing))
    return float(np.mean(dist < tol_frac))


def _read_l1_cell_counts(
    run_dir,
    species_idx,
    x_range=(0.25, 1.0),
    y_range=(-0.875, 0.875),
    z_range=(-0.875, 0.875),
    dx=0.125,
    return_coords=False,
):
    """Bin Level_1 restart particle positions into true 3D cell counts."""
    coords, err = _read_level_particles(run_dir, species_idx, level=1)
    if err is not None:
        return (None, None, err) if return_coords else (None, err)
    x, y, z = coords

    x0, x1 = x_range
    y0, y1 = y_range
    z0, z1 = z_range
    nx = int(round((x1 - x0) / dx))
    ny = int(round((y1 - y0) / dx))
    nz = int(round((z1 - z0) / dx))
    mask = (x >= x0) & (x < x1) & (y >= y0) & (y < y1) & (z >= z0) & (z < z1)
    if not np.any(mask):
        err = f"No Level_1 particles in inflow box for species {species_idx}"
        return (None, None, err) if return_coords else (None, err)

    xm, ym, zm = x[mask], y[mask], z[mask]
    ix = np.clip(np.floor((xm - x0) / dx).astype(int), 0, nx - 1)
    iy = np.clip(np.floor((ym - y0) / dx).astype(int), 0, ny - 1)
    iz = np.clip(np.floor((zm - z0) / dx).astype(int), 0, nz - 1)
    counts = np.zeros((nx, ny, nz), dtype=np.int64)
    np.add.at(counts, (ix, iy, iz), 1)
    if return_coords:
        return counts, (xm, ym, zm), None
    return counts, None


def _per_x_means(x, ne, ni, mask):
    """Return per-x-plane transverse-averaged (ne, ni) arrays on *mask*."""
    xs = np.round(x[mask], 6)
    unique_x = np.unique(xs)
    ne_m = np.array([float(np.mean(ne[mask][xs == xv])) for xv in unique_x])
    ni_m = np.array([float(np.mean(ni[mask][xs == xv])) for xv in unique_x])
    return unique_x, ne_m, ni_m


def validate_log(pic_diags=None, test_name=None):
    """Verify energy boundedness and SetTargetPPC inflow clearance warning."""
    if not pic_diags or len(pic_diags) < 2:
        n_got = len(pic_diags) if pic_diags else 0
        return False, f"Insufficient log entries (expected >= 2, got {n_got})"

    is_comoving_b0 = _is_comoving_b0(test_name)
    drift_limit = COMOVING_MAX_ETOT_DRIFT if is_comoving_b0 else MAX_ETOT_DRIFT

    e0 = pic_diags[0].get("Etot", 0.0)
    ee0 = pic_diags[0].get("Ee", 0.0)
    if not math.isfinite(e0) or e0 <= 0.0:
        return False, f"Invalid initial Etot={e0}"

    max_ee = 0.0
    for r in pic_diags:
        cyc = r["cycle"]
        etot = r.get("Etot", 0.0)
        ee = r.get("Ee", 0.0)
        eb = r.get("Eb", 0.0)
        ep = r.get("Epart", 0.0)
        for name, val in [("Etot", etot), ("Ee", ee), ("Eb", eb), ("Epart", ep)]:
            if not math.isfinite(val):
                return False, f"Non-finite {name} at cycle {cyc}"
        if etot <= 0.0 or eb <= 0.0 or ep <= 0.0 or ee < 0.0:
            return False, (
                f"Invalid energy at cycle {cyc}: "
                f"Etot={etot}, Ee={ee}, Eb={eb}, Epart={ep}"
            )
        max_ee = max(max_ee, ee)
        drift = abs(etot - e0) / e0
        if drift > drift_limit:
            return False, (
                f"Total energy drift {drift * 100:.2f}% at cycle {cyc} "
                f"(limit {drift_limit * 100:.0f}%)"
            )

    if is_comoving_b0:
        ee_limit = COMOVING_MAX_EE_RATIO * max(ee0, 1e-6)
        if max_ee > ee_limit:
            return False, (
                f"Electric energy grew to {max_ee:.3e} (limit {ee_limit:.3e})"
            )

    stdout_path = os.path.join(RUN_DIR, "fleks_stdout.log")
    if not os.path.isfile(stdout_path):
        return False, f"Missing stdout log at {stdout_path}"
    with open(stdout_path, "r", encoding="utf-8", errors="replace") as f:
        stdout_text = f.read()

    if is_comoving_b0:
        if WARNING_PREFIX in stdout_text:
            return False, f"Unexpected clearance warning in stdout: {WARNING_PREFIX}"
        return True, "Co-moving B0 log verified (bounded Etot/Ee, no clearance warning)"

    if _is_hybrid_presplit(test_name):
        if WARNING_PREFIX in stdout_text:
            return False, f"Unexpected clearance warning in stdout: {WARNING_PREFIX}"
        return True, "Hybrid pre-split log verified (bounded Etot, no clearance warning)"

    if WARNING_NEEDLE not in stdout_text:
        return False, f"Expected warning not found in stdout: {WARNING_NEEDLE}"

    return True, "Log and SetTargetPPC warning verified"


def _validate_plot_comoving_b0(frame):
    """Validate non-periodic coarse-fine div(E), #BODY, and co-moving B0 fields."""
    required = (
        "X",
        "Y",
        "RHOS0",
        "RHOS1",
        "EX",
        "EY",
        "EZ",
        "B0Z",
        "QC",
        "BODY",
        "PPCS0",
        "PPCS1",
    )
    missing = [k for k in required if k not in frame]
    if missing:
        return False, f"Missing required plot columns: {', '.join(missing)}"

    x = frame["X"]
    y = frame["Y"]
    r = np.hypot(x, y)
    ne = frame["RHOS0"] / ME
    ni = frame["RHOS1"] / MI
    qc = frame["QC"]
    body = frame["BODY"]
    emag = np.sqrt(frame["EX"] ** 2 + frame["EY"] ** 2 + frame["EZ"] ** 2)

    inside = body > 0.5
    if not np.any(inside):
        return False, "No points inside #BODY mask (BODY > 0.5)"
    max_ne_in = float(np.max(np.abs(ne[inside])))
    max_ni_in = float(np.max(np.abs(ni[inside])))
    max_e_in = float(np.max(emag[inside]))
    if max_ne_in > 1e-10 or max_ni_in > 1e-10 or max_e_in > 1e-8:
        return False, (
            f"Non-zero fields/plasma inside #BODY: "
            f"max|ne|={max_ne_in:.2e}, max|ni|={max_ni_in:.2e}, max|E|={max_e_in:.2e}"
        )

    ext_inner = (r > 0.65) & (np.abs(x) < 1.85) & (np.abs(y) < 1.85)
    if not np.any(ext_inner):
        return False, "No exterior interior points (r > 0.65, |x|,|y| < 1.85)"
    max_qc_all = float(np.max(np.abs(qc)))
    max_qc_ext = float(np.max(np.abs(qc[ext_inner])))
    if max_qc_ext >= 8.0e4 or max_qc_all >= 3.0e6:
        return False, (
            f"Excessive net charge |QC|: exterior={max_qc_ext:.2e} (limit 8.0e4), "
            f"overall={max_qc_all:.2e} (limit 3.0e6)"
        )

    strips = [
        ("side", (np.abs(y) >= 0.80) & (np.abs(y) <= 1.25) & (np.abs(x) < 0.70), 1.6, 2.4),
        ("upstream", (x >= 0.80) & (x <= 1.35) & (np.abs(y) < 0.70), 1.6, 2.4),
        ("tail", (x >= -1.25) & (x <= -0.80) & (np.abs(y) < 0.60), 1.4, 2.2),
    ]
    strip_msgs = []
    for label, mask, n_lo, n_hi in strips:
        if not np.any(mask):
            return False, f"No points in {label} coarse-fine transition strip"
        mean_ne = float(np.mean(ne[mask]))
        mean_ni = float(np.mean(ni[mask]))
        mean_dn = float(np.mean(np.abs(ni[mask] - ne[mask])))
        max_qc_strip = float(np.max(np.abs(qc[mask])))
        logger.debug(
            "  %s strip: mean_ne=%.3f, mean_ni=%.3f, mean|ni-ne|=%.3f, max|QC|=%.1f",
            label,
            mean_ne,
            mean_ni,
            mean_dn,
            max_qc_strip,
        )
        if not (n_lo <= mean_ne <= n_hi and n_lo <= mean_ni <= n_hi):
            return False, (
                f"{label} strip density out of range [{n_lo}, {n_hi}]: "
                f"mean_ne={mean_ne:.3f}, mean_ni={mean_ni:.3f}"
            )
        if mean_dn >= 0.45 or max_qc_strip >= 2.0e4:
            return False, (
                f"{label} coarse-fine charge artifact: "
                f"mean|ni-ne|={mean_dn:.3f}, max|QC|={max_qc_strip:.1f}"
            )
        strip_msgs.append(f"{label} dn={mean_dn:.2f}")

    dayside = (x >= 0.60) & (x <= 1.05) & (np.abs(y) <= 0.25)
    if not np.any(dayside):
        return False, "No points in dayside subsolar band"
    mean_b0z = float(np.mean(frame["B0Z"][dayside]))
    mean_ey = float(np.mean(frame["EY"][dayside]))
    if mean_b0z >= -3.0 or mean_ey <= 100.0:
        return False, (
            f"Co-moving B0 motional Ey mismatch on dayside: "
            f"mean(B0Z)={mean_b0z:.2f} nT (< -3.0), mean(EY)={mean_ey:.1f} uV/m (> 100)"
        )

    up_ez = (x >= 1.15) & (x <= 1.75) & (np.abs(y) <= 0.50)
    if not np.any(up_ez):
        return False, "No points in upstream convection band"
    mean_ez = float(np.mean(frame["EZ"][up_ez]))
    if not (350.0 <= mean_ez <= 550.0):
        return False, (
            f"Upstream convection EZ={mean_ez:.1f} uV/m outside [350, 550]"
        )

    return True, (
        f"Verified: ext max|QC|={max_qc_ext:.1e}, {', '.join(strip_msgs)}, "
        f"dayside EY={mean_ey:.1f} uV/m, upstream EZ={mean_ez:.1f} uV/m"
    )


def _validate_plot_comoving_b0_implicit1(plots_dir):
    """Validate implicit1 wake-interface stabilization on z=0 and y=0 slices."""
    required = (
        "X",
        "RHOS0",
        "RHOS1",
        "BX",
        "BY",
        "BZ",
        "EX",
        "EY",
        "EZ",
        "DIVB",
        "DIVBC",
        "QC",
        "BODY",
    )
    summaries = []
    for cut in ("z=0", "y=0"):
        out_files = sorted(glob.glob(os.path.join(plots_dir, f"{cut}*.out")))
        if not out_files:
            return False, f"No {cut}*.out plot files found in {plots_dir}"
        frame = _load_frame(out_files[-1])
        if frame is None:
            return False, f"Failed to parse plot frame {out_files[-1]}"
        missing = [k for k in required if k not in frame]
        if missing:
            return False, f"Missing {cut} plot columns: {', '.join(missing)}"
        ykey = "Z" if (cut == "y=0" and "Z" in frame) else "Y"
        if ykey not in frame:
            return False, f"Missing {cut} transverse coordinate column {ykey}"
        for col in (*required, ykey):
            if not np.all(np.isfinite(frame[col])):
                return False, f"{cut}: non-finite values in column {col}"

        x = frame["X"]
        y = frame[ykey]
        r = np.hypot(x, y)
        ne = frame["RHOS0"] / ME
        ni = frame["RHOS1"] / MI
        body = frame["BODY"]
        emag = np.sqrt(frame["EX"] ** 2 + frame["EY"] ** 2 + frame["EZ"] ** 2)
        bmag = np.sqrt(frame["BX"] ** 2 + frame["BY"] ** 2 + frame["BZ"] ** 2)
        b1mag = np.sqrt(
            frame["BX"] ** 2 + (frame["BY"] - 1.5) ** 2 + frame["BZ"] ** 2
        )
        divb = np.abs(frame["DIVB"])
        divbc = np.abs(frame["DIVBC"])
        qc = frame["QC"]

        inside = body > 0.5
        if not np.any(inside):
            return False, f"{cut}: no points inside #BODY mask"
        if (
            np.max(np.abs(ne[inside])) > 1e-10
            or np.max(np.abs(ni[inside])) > 1e-10
            or np.max(emag[inside]) > 1e-8
        ):
            return False, f"{cut}: non-zero plasma/E inside #BODY"

        dx = x[:, None] - x[None, :]
        dy = y[:, None] - y[None, :]
        d2 = dx * dx + dy * dy
        d2 = np.where(d2 > 1e-18, d2, np.inf)
        h_raw = np.sqrt(np.min(d2, axis=1))
        if not np.all(np.isfinite(h_raw)):
            return False, f"{cut}: unable to determine finite cell spacing"
        h = np.where(h_raw < 0.17, 0.125, 0.25)
        divb_norm = divb * h / np.maximum(bmag, 1e-4)

        ext = (r > 0.55) & (np.abs(x) < 1.75) & (np.abs(y) < 1.75)
        if not np.any(ext):
            return False, f"{cut}: no exterior interior points"
        max_divb_norm = float(np.max(divb_norm[ext]))
        if not (max_divb_norm < 1e-10):
            return False, (
                f"{cut}: |divB|*h/|B|={max_divb_norm:.3e} exceeds 1e-10"
            )

        wake = (x >= -1.05) & (x <= -0.55) & (np.abs(y) < 0.35)
        if not np.any(wake):
            return False, f"{cut}: no nightside wake points"
        min_ne_wake = float(np.min(ne[wake]))
        if not (min_ne_wake < 0.1):
            return False, (
                f"{cut}: nightside wake not evacuated (min_ne={min_ne_wake:.3f} >= 0.1)"
            )

        seam = (np.abs(x + 1.0) < 0.03) & (np.abs(y) < 0.60)
        if not np.any(seam):
            return False, f"{cut}: no nightside L0/L1 seam points at x=-1.0"
        max_b1_seam = float(np.max(b1mag[seam]))
        max_divbc_seam = float(np.max(divbc[seam]))
        if not (max_b1_seam < 3.0 and max_divbc_seam < 2.0):
            return False, (
                f"{cut}: nightside L0/L1 seam artifact at x=-1.0: "
                f"max|B1|={max_b1_seam:.2f} nT (limit 3.0), "
                f"max|divBc|={max_divbc_seam:.2f} (limit 2.0)"
            )

        day = (r >= 0.48) & (r <= 0.70) & (x > 0)
        if not np.any(day):
            return False, f"{cut}: no dayside body-adjacent points"
        max_ex_day = float(np.max(np.abs(frame["EX"][day])))
        if not (max_ex_day < 3000.0):
            return False, (
                f"{cut}: dayside body-adjacent max|Ex|={max_ex_day:.1f} uV/m "
                f"(limit 3000.0)"
            )

        ext_qc = float(np.max(np.abs(qc[ext])))
        if not (ext_qc < 8.0e4):
            return False, f"{cut}: excessive exterior |QC|={ext_qc:.2e}"

        if cut == "z=0":
            up_ez = (x >= 1.15) & (x <= 1.75) & (np.abs(y) <= 0.50)
            if not np.any(up_ez):
                return False, "z=0: no upstream convection band"
            mean_ez = float(np.mean(frame["EZ"][up_ez]))
            if not (350.0 <= mean_ez <= 550.0):
                return False, (
                    f"z=0: upstream convection EZ={mean_ez:.1f} uV/m outside [350, 550]"
                )

        summaries.append(
            f"{cut}: divB={max_divb_norm:.1e}, wake_min_ne={min_ne_wake:.4f}, "
            f"seam_B1={max_b1_seam:.2f}, seam_divBc={max_divbc_seam:.2f}, "
            f"day_Ex={max_ex_day:.0f}uV/m"
        )

    return True, "Implicit1 wake-interface verified (" + "; ".join(summaries) + ")"


def _validate_plot_hybrid_presplit(plots_dir):
    """Verify uniform pre-split density (no z-stripes, z=0 bias, or over-split)."""
    y_files = sorted(glob.glob(os.path.join(plots_dir, "y=0*.out")))
    z_files = sorted(glob.glob(os.path.join(plots_dir, "z=0*.out")))
    if not y_files or not z_files:
        return False, f"Missing y=0/z=0 .out files in {plots_dir}"
    fy = _load_frame(y_files[-1])
    fz = _load_frame(z_files[-1])
    if fy is None or fz is None:
        return False, "Failed to parse y=0 or z=0 hybrid_presplit plot frame"

    for col in ("X", "Z", "RHOS0", "PPCS0"):
        if col not in fy:
            return False, f"y=0 missing required column {col}"
    for col in ("X", "Y", "RHOS0", "PPCS0"):
        if col not in fz:
            return False, f"z=0 missing required column {col}"
    if not np.all(np.isfinite(fy["RHOS0"])):
        return False, "y=0: non-finite values in RHOS0"
    if not np.all(np.isfinite(fz["RHOS0"])) or not np.all(np.isfinite(fz["PPCS0"])):
        return False, "z=0: non-finite values in RHOS0 or PPCS0"

    # 1. y=0 L1 coarse-face (z mod 0.50 = 0) vs midpoint (z mod 0.50 = 0.25)
    #    density contrast in x in [1.0, 2.0] (1-gyroperiod refocusing zone).
    xy, zy, ny_arr = fy["X"], fy["Z"], fy["RHOS0"]
    my = (xy >= 1.0) & (xy <= 2.0) & (np.abs(zy) <= 0.75)
    if not np.any(my):
        return False, "y=0: no points in L1 refocusing band [1.0, 2.0]"
    zmod = np.abs(zy[my] / 0.50 - np.round(zy[my] / 0.50))
    m_face = zmod < 0.05
    m_mid = np.abs(zmod - 0.5) < 0.05
    if not np.any(m_face) or not np.any(m_mid):
        return False, "y=0: missing coarse-face or midpoint points in L1 band"
    face_mean = float(np.mean(ny_arr[my][m_face]))
    mid_mean = float(np.mean(ny_arr[my][m_mid]))
    face_diff = face_mean - mid_mean
    if not math.isfinite(face_diff) or abs(face_diff) >= 0.45:
        return False, (
            f"y=0 L1 coarse-face stripe artifact: face={face_mean:.3f}, "
            f"mid={mid_mean:.3f}, diff={face_diff:+.3f} (limit |diff| < 0.45)"
        )

    # 2. z=0 L1 equatorial face bias check in x in [1.0, 2.0].
    xz, yz, nz_arr = fz["X"], fz["Y"], fz["RHOS0"]
    mz = (xz >= 1.0) & (xz <= 2.0) & (np.abs(yz) <= 0.75)
    if not np.any(mz):
        return False, "z=0: no points in L1 refocusing band [1.0, 2.0]"
    z0_mean = float(np.mean(nz_arr[mz]))
    if not math.isfinite(z0_mean) or not (3.70 <= z0_mean <= 4.30):
        return False, (
            f"z=0 L1 equatorial density bias: mean={z0_mean:.3f} "
            f"(expected [3.70, 4.30])"
        )

    # 3. L0 outer collar [3.5, 4.0) restart particle coarse-face pile-up check.
    l0_data, err = _read_level_particles(
        RUN_DIR, 0, level=0, return_weights=True
    )
    if err is not None:
        return False, err
    x0, y0, z0, q0 = l0_data
    mc = (x0 >= 3.5) & (x0 < 4.0) & (np.abs(y0) < 1.0) & (np.abs(z0) < 1.0)
    if not np.any(mc):
        return False, "No L0 particles in outer collar [3.5, 4.0)"
    fy_pile = _face_pileup_frac(y0[mc], 0.50, tol_frac=0.01)
    fz_pile = _face_pileup_frac(z0[mc], 0.50, tol_frac=0.01)
    if fy_pile >= 0.06 or fz_pile >= 0.06:
        return False, (
            f"L0 outer collar face pile-up: fy={fy_pile:.4f}, fz={fz_pile:.4f} "
            f"(limit < 0.06, uniform ~0.02)"
        )

    # 4. Direct collar over-splitting checks (z=0 collar PPC and L0 inner collar).
    m_col = (np.abs(xz - 3.5) < 1e-3) & (np.abs(yz) <= 0.75)
    if not np.any(m_col):
        return False, "z=0: no points at L0 collar x=3.5"
    collar_ppc = float(np.mean(fz["PPCS0"][m_col]))
    if not math.isfinite(collar_ppc) or not (190.0 <= collar_ppc <= 240.0):
        return False, (
            f"z=0 L0 collar PPC={collar_ppc:.1f} outside [190.0, 240.0] "
            f"(target 216; over-splitting if > 240)"
        )

    m_up = x0 > 4.2
    if not np.any(m_up):
        return False, "No upstream L0 particles (x > 4.2) for q_target reference"
    q_target = float(np.median(np.abs(q0[m_up]))) / 8.0

    mi = (x0 >= 3.0) & (x0 < 3.5) & (np.abs(y0) < 1.0) & (np.abs(z0) < 1.0)
    if not np.any(mi):
        return False, "No L0 particles in inner collar [3.0, 3.5)"
    inner_ppc = float(np.sum(mi)) / 16.0
    frac_half = float(np.mean(np.abs(q0[mi]) < 0.65 * q_target))
    if (
        not math.isfinite(inner_ppc)
        or not math.isfinite(frac_half)
        or not (190.0 <= inner_ppc <= 245.0)
        or frac_half >= 0.25
    ):
        return False, (
            f"L0 inner collar [3.0, 3.5) over-splitting: ppc={inner_ppc:.1f} "
            f"(limit [190.0, 245.0]), frac_0.5x={frac_half:.3f} (limit < 0.25)"
        )

    return True, (
        f"Verified: y=0 face-mid={face_diff:+.3f}, z=0 mean={z0_mean:.3f}, "
        f"L0 collar ppc={collar_ppc:.1f} pile-up=(y:{fy_pile:.4f},z:{fz_pile:.4f}), "
        f"L0 inner [3.0,3.5) ppc={inner_ppc:.1f} frac_0.5x={frac_half:.3f}"
    )


def validate_plot(test_name=None):
    """Verify upstream L0 collar PPC, boundary density, and L0/L1 smoothness."""
    plots_dir = os.path.join(RUN_DIR, "PC", "plots")
    if _is_comoving_b0_implicit1(test_name):
        return _validate_plot_comoving_b0_implicit1(plots_dir)
    if _is_hybrid_presplit(test_name):
        return _validate_plot_hybrid_presplit(plots_dir)

    out_files = sorted(glob.glob(os.path.join(plots_dir, "z=0*.out")))
    if not out_files:
        return False, f"No z=0*.out plot files found in {plots_dir}"

    frame = _load_frame(out_files[-1])
    if frame is None:
        return False, f"Failed to parse plot frame {out_files[-1]}"

    if _is_comoving_b0(test_name):
        return _validate_plot_comoving_b0(frame)

    required = ("X", "Y", "RHOS0", "RHOS1", "QC", "PPCS0", "PPCS1")
    missing = [k for k in required if k not in frame]
    if missing:
        return False, f"Missing required plot columns: {', '.join(missing)}"

    x = frame["X"]
    y = frame["Y"]
    ne = frame["RHOS0"] / ME
    ni = frame["RHOS1"] / MI
    ppc0 = frame["PPCS0"]
    ppc1 = frame["PPCS1"]

    strip = np.abs(y) < 0.75
    coarse_mask = strip & (x > 1.0)
    fine_mask = strip & (np.abs(x) < 1.0)
    if not np.any(coarse_mask) or not np.any(fine_mask):
        return False, "Missing expected coarse (x > 1.0) or fine (|x| < 1.0) points"

    max_qc_fine = float(np.max(np.abs(frame["QC"][fine_mask])))
    logger.debug("  Interior L1 strip max|QC| = %.1f", max_qc_fine)
    if max_qc_fine >= 2.0e4:
        return False, f"Interior L1 max|QC|={max_qc_fine:.1f} exceeds 2.0e4"

    collar = strip & (x > 1.0) & (x <= 1.5)
    if not np.any(collar):
        return False, "No points in upstream L0 collar (1.0, 1.5]"

    mean_ppc0 = float(np.mean(ppc0[collar]))
    mean_ppc1 = float(np.mean(ppc1[collar]))
    logger.debug(
        "  Upstream collar mean PPC: ppcS0=%.1f, ppcS1=%.1f", mean_ppc0, mean_ppc1
    )
    if mean_ppc0 < 45.0 or mean_ppc1 < 45.0 or mean_ppc0 > 74.0 or mean_ppc1 > 74.0:
        return False, (
            f"Upstream collar pre-split PPC out of range [45, 74]: "
            f"mean(ppcS0)={mean_ppc0:.1f}, mean(ppcS1)={mean_ppc1:.1f}"
        )

    _, ne_c, ni_c = _per_x_means(x, ne, ni, collar)
    dn_c = float(np.max(np.abs(ni_c - ne_c)))
    if (
        np.min(ne_c) < 0.75
        or np.max(ne_c) > 1.25
        or np.min(ni_c) < 0.75
        or np.max(ni_c) > 1.25
        or dn_c > 0.20
    ):
        return False, (
            f"Upstream collar density/charge artifact: "
            f"ne=[{np.min(ne_c):.3f}, {np.max(ne_c):.3f}], "
            f"ni=[{np.min(ni_c):.3f}, {np.max(ni_c):.3f}], max|ni-ne|={dn_c:.3f}"
        )

    trans = (np.abs(y) < 0.95) & (x >= 0.5) & (x <= 1.25)
    if not np.any(trans):
        return False, "No points in L0/L1 transition [0.5, 1.25]"

    _, ne_t, ni_t = _per_x_means(x, ne, ni, trans)
    dn_t = float(np.max(np.abs(ni_t - ne_t)))
    logger.debug(
        "  L0/L1 transition [0.5, 1.25] x-means: ne=[%.3f, %.3f], ni=[%.3f, %.3f], max|ni-ne|=%.3f",
        np.min(ne_t), np.max(ne_t), np.min(ni_t), np.max(ni_t), dn_t,
    )
    if (
        np.min(ne_t) < 0.80
        or np.max(ne_t) > 1.20
        or np.min(ni_t) < 0.80
        or np.max(ni_t) > 1.20
        or dn_t > 0.25
    ):
        return False, (
            f"L0/L1 transition density/charge artifact: "
            f"ne=[{np.min(ne_t):.3f}, {np.max(ne_t):.3f}], "
            f"ni=[{np.min(ni_t):.3f}, {np.max(ni_t):.3f}], max|ni-ne|={dn_t:.3f}"
        )

    # Separate nodal z=0 uniformity check (ppcS0/ppcS1 in .out are
    # trilinearly interpolated nodal counts, not raw cell occupancy).
    fine_inflow = (np.abs(y) < 0.85) & (x >= 0.25) & (x < 1.0)
    if not np.any(fine_inflow):
        return False, "No points in L1 fine_inflow region [0.25, 1.0)"
    min_ppc0 = float(np.min(ppc0[fine_inflow]))
    min_ppc1 = float(np.min(ppc1[fine_inflow]))
    mean_ne = float(np.mean(ne[fine_inflow]))
    mean_ni = float(np.mean(ni[fine_inflow]))
    std_ne = float(np.std(ne[fine_inflow]))
    std_ni = float(np.std(ni[fine_inflow]))
    logger.debug(
        "  L1 nodal fine_inflow [0.25, 1.0): mean=(%.3f, %.3f), min_ppc=(%.2f, %.2f), std(ne, ni)=(%.3f, %.3f)",
        mean_ne, mean_ni, min_ppc0, min_ppc1, std_ne, std_ni,
    )
    if not (0.88 <= mean_ne <= 1.12 and 0.88 <= mean_ni <= 1.12):
        return False, (
            f"L1 z=0 fine_inflow mean density bias: "
            f"mean_ne={mean_ne:.3f}, mean_ni={mean_ni:.3f} (expected [0.88, 1.12])"
        )
    if min_ppc0 < 2.0 or min_ppc1 < 2.0:
        return False, (
            f"L1 nodal fine_inflow PPC starvation: "
            f"min(ppcS0)={min_ppc0:.2f}, min(ppcS1)={min_ppc1:.2f} (min 2.0)"
        )
    if std_ne >= 0.45 or std_ni >= 0.45:
        return False, (
            f"L1 nodal fine_inflow density clumping: "
            f"std(ne)={std_ne:.3f}, std(ni)={std_ni:.3f} (limit 0.45)"
        )

    # True 3D L1 cell-occupancy & coarse-face pile-up check binned directly
    # from final restart files.
    occ_msgs = []
    for sp in (0, 1):
        counts, coords, err = _read_l1_cell_counts(
            RUN_DIR, sp, return_coords=True
        )
        if err is not None:
            return False, err
        _, py, pz = coords
        fy_pile = _face_pileup_frac(py, 0.25, tol_frac=0.01)
        fz_pile = _face_pileup_frac(pz, 0.25, tol_frac=0.01)
        if fy_pile >= 0.06 or fz_pile >= 0.06:
            return False, (
                f"L1 coarse-face pile-up S{sp}: fy={fy_pile:.4f}, fz={fz_pile:.4f} "
                f"(limit < 0.06, uniform ~0.02)"
            )
        flat = counts.ravel()
        n_empty = int(np.sum(flat == 0))
        empty_frac = n_empty / float(flat.size)
        min_occ = int(np.min(flat))
        mean_occ = float(np.mean(flat))
        cv_occ = float(np.std(flat)) / mean_occ if mean_occ > 0.0 else float("inf")
        logger.debug(
            "  L1 cell occupancy S%d (%d cells): min=%d, empty=%d (%.2f%%), mean=%.2f, cv=%.3f, pile=(%.4f,%.4f)",
            sp, flat.size, min_occ, n_empty, empty_frac * 100.0, mean_occ, cv_occ, fy_pile, fz_pile,
        )
        if mean_occ < 6.0 or mean_occ > 13.0:
            return False, (
                f"L1 cell occupancy S{sp} mean={mean_occ:.2f} outside [6.0, 13.0]"
            )
        if min_occ < 2 or empty_frac > 0.02:
            return False, (
                f"L1 cell occupancy S{sp} starvation: min={min_occ} (min 2), "
                f"empty={n_empty}/{flat.size} ({empty_frac * 100.0:.2f}%, limit 2.0%)"
            )
        if not math.isfinite(cv_occ) or cv_occ >= 0.55:
            return False, (
                f"L1 cell occupancy S{sp} clumping: cv={cv_occ:.3f} (limit 0.55)"
            )
        occ_msgs.append(f"S{sp}(min={min_occ},mean={mean_occ:.1f},cv={cv_occ:.2f})")

    return True, (
        f"Verified: collar PPC=({mean_ppc0:.1f}, {mean_ppc1:.1f}), "
        f"L1 cell_occ=[{', '.join(occ_msgs)}], "
        f"nodal std=({std_ne:.3f}, {std_ni:.3f}), "
        f"max|ni-ne| collar={dn_c:.3f} transition={dn_t:.3f}, fine max|QC|={max_qc_fine:.1f}"
    )
