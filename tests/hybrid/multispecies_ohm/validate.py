#!/usr/bin/env python3
"""Validation for tests/hybrid/multispecies_ohm.

Verifies that the hybrid PIC generalized Ohm's law separates charge-weighted
moments (rho_q = sum q_s n_s, J_i = sum q_s n_s u_s) from mass density
(rho_m = sum m_s n_s):

  * convection -- equal-density H+ (u_x = 200 km/s) + O+ (u_x = 0) in uniform
                  Bz; verifies E_y matches U_q * B_z = 1.0 (code units)
                  within 5% (mass-averaged U_m * B_z would be 0.118).
  * ambipolar  -- pure O+ (m=16) isothermal ion-acoustic wave (B=0); verifies
                  initial |E_x| matches Te * pert * k_x within 10% (rho_m bug
                  is 16x smaller) and frequency matches k_x * sqrt(Te / m_i)
                  within 10% (rho_m bug is 4x slower).
  * whistler   -- pure O+ (m=16) parallel right-hand whistler with Hall=T and
                  isAutoSubcycle=T; verifies extracted frequency matches exact
                  heavy-ion Hall dispersion within 10% (rho_m bug is ~3.7x
                  slower).
"""
import cmath
import glob
import logging
import math
import os

logger = logging.getLogger(__name__)

RUN_DIR = "run_test"

MP = 1.67262192e-27
QE = 1.60217663e-19
FOUR_PI = 4.0 * math.pi


def set_run_dir(run_dir):
    """Point validator helpers at the active run directory."""
    global RUN_DIR
    RUN_DIR = run_dir


def _load_out_columns(out_file, wanted):
    """Load time (header line 1) and requested columns from a .out file."""
    with open(out_file, "r", encoding="latin-1") as fh:
        lines = fh.readlines()
    if len(lines) < 6:
        return None, None
    hdr = lines[1].split()
    t = float(hdr[1]) if len(hdr) >= 2 else 0.0
    names = [s.upper() for s in lines[4].split()]
    idx = {}
    for w in wanted:
        key = w.upper()
        if key not in names:
            return None, None
        idx[w] = names.index(key)
    data = {w: [] for w in wanted}
    min_cols = max(idx.values()) + 1
    for line in lines[5:]:
        cols = line.split()
        if len(cols) < min_cols:
            continue
        try:
            vals = [float(cols[idx[w]]) for w in wanted]
        except ValueError:
            continue
        for w, v in zip(wanted, vals):
            data[w].append(v)
    if not data[wanted[0]]:
        return None, None
    return t, data


def _find_plots():
    plots_dir = os.path.join(RUN_DIR, "PC", "plots")
    files = sorted(glob.glob(os.path.join(plots_dir, "plot*pic*.out")))
    if not files:
        files = sorted(glob.glob(os.path.join(plots_dir, "*.out")))
    return files


def _estimate_freq_from_real_series(times, values):
    """Estimate dominant positive angular frequency omega via phase-scan fit."""
    if len(times) < 6:
        return 0.0
    mean_v = sum(values) / len(values)
    ys = [v - mean_v for v in values]
    dt_avg = (times[-1] - times[0]) / max(len(times) - 1, 1)
    if dt_avg <= 0.0:
        return 0.0
    w_max = math.pi / dt_avg
    n_scan = 2000
    best_w = 0.0
    best_pow = -1.0
    for j in range(1, n_scan + 1):
        w = w_max * j / n_scan
        re = sum(y * math.cos(w * t) for y, t in zip(ys, times))
        im = sum(y * math.sin(w * t) for y, t in zip(ys, times))
        p = re * re + im * im
        if p > best_pow:
            best_pow = p
            best_w = w
    return best_w


def _validate_convection():
    files = _find_plots()
    if not files:
        return False, "No .out plot files found; cannot run analytic convection check"
    t_last, data = _load_out_columns(files[-1], ["Ey", "Bz"])
    if data is None:
        return False, "Could not parse Ey/Bz from convection .out plot"
    ey_mean = sum(data["Ey"]) / len(data["Ey"])
    bz_mean = sum(data["Bz"]) / len(data["Bz"])
    # H+ (n=2, ux=200 km/s -> u=2.0) + O+ (n=2, ux=0) => U_q = 1.0, E_y = U_q*B_z.
    expected = 1.0 * bz_mean
    rel_err = abs(ey_mean - expected) / max(abs(expected), 1e-12)
    logger.debug(
        "  [convection] t=%.3f Ey=%.5f Bz=%.5f expected=%.5f rel_err=%.4f",
        t_last, ey_mean, bz_mean, expected, rel_err,
    )
    if not math.isfinite(ey_mean) or rel_err > 0.05:
        return False, (
            f"Convection Ey={ey_mean:.5f} != expected U_q*Bz={expected:.5f} "
            f"(rel_err={rel_err:.3%}, limit 5%)"
        )
    return True, f"Passed (Ey={ey_mean:.5f}, expected={expected:.5f}, err={rel_err:.2%})"


def _validate_ambipolar():
    files = _find_plots()
    if not files:
        return False, "No .out plot files found; cannot run analytic ambipolar check"
    lx = 4.0
    kx = 2.0 * math.pi / lx
    pert = 0.02
    te_ev = 417.59
    u_norm = 1.0e5
    te_code = (te_ev * QE) / (MP * u_norm * u_norm)
    mi = 16.0
    expected_ex_amp = te_code * pert * kx
    expected_omega = kx * math.sqrt(te_code / mi)

    times = []
    mode_rho = []
    ex_amp_first = None
    for f in files:
        t, data = _load_out_columns(f, ["X", "rhoS0", "Ex"])
        if data is None:
            continue
        xs = data["X"]
        rhos = data["rhoS0"]
        exs = data["Ex"]
        if ex_amp_first is None and t > 0.0:
            c = sum(e * math.cos(kx * x) for e, x in zip(exs, xs))
            s = sum(e * math.sin(kx * x) for e, x in zip(exs, xs))
            ex_amp_first = 2.0 * math.hypot(c, s) / len(xs)
        c_r = sum(r * math.cos(kx * x) for r, x in zip(rhos, xs))
        s_r = sum(r * math.sin(kx * x) for r, x in zip(rhos, xs))
        times.append(t)
        mode_rho.append(2.0 * s_r / len(xs))

    if ex_amp_first is None or len(times) < 6:
        return False, "Insufficient frames parsed for ambipolar IAW check"

    omega_meas = _estimate_freq_from_real_series(times, mode_rho)
    err_ex = abs(ex_amp_first - expected_ex_amp) / expected_ex_amp
    err_w = abs(omega_meas - expected_omega) / expected_omega
    logger.debug(
        "  [ambipolar] |Ex|=%.5f (exp %.5f, err %.2f%%) "
        "omega=%.5f (exp %.5f, err %.2f%%)",
        ex_amp_first, expected_ex_amp, 100.0 * err_ex,
        omega_meas, expected_omega, 100.0 * err_w,
    )
    reasons = []
    if not math.isfinite(ex_amp_first) or err_ex > 0.10:
        reasons.append(
            f"|Ex|={ex_amp_first:.5f} != expected {expected_ex_amp:.5f} "
            f"(err={err_ex:.2%}, limit 10%)"
        )
    if not math.isfinite(omega_meas) or err_w > 0.10:
        reasons.append(
            f"omega={omega_meas:.5f} != expected {expected_omega:.5f} "
            f"(err={err_w:.2%}, limit 10%)"
        )
    if reasons:
        return False, "; ".join(reasons)
    return True, (
        f"Passed (|Ex|={ex_amp_first:.5f} vs {expected_ex_amp:.5f}, "
        f"omega={omega_meas:.5f} vs {expected_omega:.5f})"
    )


def _validate_whistler():
    files = _find_plots()
    if not files:
        return False, "No .out plot files found; cannot run analytic whistler check"
    lx = 6.4
    kx = 2.0 * math.pi / lx
    l_norm = 1.0e5
    u_norm = 1.0e5
    m_norm = 1.0e7 * l_norm * (MP / QE) ** 2
    si2no_rho = l_norm ** 3 / m_norm
    b_norm = math.sqrt(m_norm / (1000.0 * l_norm ** 3)) * (100.0 * u_norm)
    si2no_b = 1.0e4 / b_norm
    rho_q = 5.0 * 1.0e6 * MP * si2no_rho
    rho_m = 16.0 * rho_q
    b0 = 1.0439e-8 * si2no_b
    w_hall = kx * kx * b0 / (FOUR_PI * rho_q)
    va2_k2 = kx * kx * b0 * b0 / (FOUR_PI * rho_m)
    expected_omega = 0.5 * (w_hall + math.sqrt(w_hall * w_hall + 4.0 * va2_k2))

    times = []
    amps = []
    for f in files:
        t, data = _load_out_columns(f, ["X", "By", "Bz"])
        if data is None:
            continue
        xs = data["X"]
        bys = data["By"]
        bzs = data["Bz"]
        # Spatial Fourier coefficient of mode n=1: B(x,t) = Re[A(t) exp(i k x)]
        # using complex transverse field By + i Bz (helicity-separated).
        c = sum(
            (by + 1j * bz) * cmath.exp(-1j * kx * x)
            for x, by, bz in zip(xs, bys, bzs)
        ) / len(xs)
        times.append(t)
        amps.append(c)

    if len(times) < 6:
        return False, "Insufficient frames parsed for heavy-ion whistler check"

    # Fit dominant signed angular frequency of the complex mode amplitude.
    w_pos = []
    dt_avg = (times[-1] - times[0]) / max(len(times) - 1, 1)
    w_max = math.pi / dt_avg
    best_w = 0.0
    best_pow = -1.0
    for j in range(1, 2001):
        w = w_max * j / 2000
        # For right-hand wave with hand=-1, B_y + i B_z ~ exp(+i w t) or exp(-i w t).
        sp_p = abs(sum(a * cmath.exp(-1j * w * t) for a, t in zip(amps, times)))
        sp_m = abs(sum(a * cmath.exp(+1j * w * t) for a, t in zip(amps, times)))
        p = max(sp_p, sp_m)
        if p > best_pow:
            best_pow = p
            best_w = w
            w_pos = (sp_p, sp_m)

    err_w = abs(best_w - expected_omega) / expected_omega
    logger.debug(
        "  [whistler] omega=%.5f (exp %.5f, err %.2f%%, |A+|=%g |A-|=%g)",
        best_w, expected_omega, 100.0 * err_w, w_pos[0], w_pos[1],
    )
    if not math.isfinite(best_w) or err_w > 0.10:
        return False, (
            f"O+ whistler omega={best_w:.5f} != expected {expected_omega:.5f} "
            f"(err={err_w:.2%}, limit 10%)"
        )
    return True, f"Passed (omega={best_w:.5f} vs expected {expected_omega:.5f}, err={err_w:.2%})"


def validate_log(pic_diags=None, test_name=None):
    """Validate energy finiteness and the variant-specific Ohm's-law check."""
    if pic_diags and len(pic_diags) >= 1:
        last = pic_diags[-1]
        for key in ("Eb", "Epart"):
            val = last.get(key, 0.0)
            if not math.isfinite(val):
                return False, f"{key} is not finite ({val})"
    name = (test_name or "").lower()
    if "convection" in name:
        return _validate_convection()
    if "ambipolar" in name:
        return _validate_ambipolar()
    if "whistler" in name:
        return _validate_whistler()
    return False, f"Unknown multispecies_ohm variant: {test_name}"
