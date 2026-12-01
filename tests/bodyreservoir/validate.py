#!/usr/bin/env python3
"""Validator for the inner-boundary plasma reservoir test (tests/bodyreservoir).

Variants:
  * bodyreservoir (PARAM.in): fills [1.5, 2.1] from near-vacuum to nFloor = 2 /cc
    under #RESAMPLING and #BODYBOUNDARY ambipolar linetied, checks equilibrium
    self-regulation (injection tapers off), exact species charge balance,
    empty interior r < R_body, and bounded macroparticle counts.
  * bodyreservoir_dipole (PARAM.in.dipole): line2d dipole full-PIC run under
    adaptive CFL (cfl = 0.3), verifying equatorial inner arches stay populated
    (no shadow cavity depletion) and electron thermal/RMS speeds remain well
    below c.
"""

import logging
import math

from tests._shared import run_dir as _run_dir

logger = logging.getLogger(__name__)

set_run_dir = _run_dir.set_run_dir

E_SI = 1.602176634e-19
MP_SI = 1.67262192369e-27
L_NORM = 1.0e5
M1 = E_SI**2 / (1.0e7 * L_NORM * MP_SI)
MASS_ION = 1.0
MASS_ELE = 0.04


def _rho_floor_code(n_floor_cc=2.0):
    # 1 amu/cc in code mass density units for lNorm = 1e5 m, m_p reference:
    # M1 = e^2 / (1e7 * L_NORM * m_p) -> 1 proton/cc = (1e6 * L_NORM^3) protons in box -> n_code = 1e6 * m_p * Si2NoRho.
    # Equivalently, from Maxwell/CGS normalization in FLEKS:
    # rho_code_per_amu_cc = 1e6 * L_NORM^2 * ... wait: let us relate directly to #PLASMA M1:
    # total_moments multiplies sum(qp) by mass; 1 cm^-3 in volume 1 lNorm^3 has 1e6 * L_NORM^3 ions,
    # each particle carries M1 code mass per ion -> code mass per code volume = (1e6 * L_NORM^3) * M1!
    return n_floor_cc * 1.0e6 * (L_NORM**3) * M1


def _non_finite(diags):
    keys = sorted({
        k for e in (diags or []) for k, v in e.items()
        if isinstance(v, float) and not math.isfinite(v)
    })
    return f"non-finite log values in {', '.join(keys[:6])}" if keys else None


def validate_log(pic_diags=None, test_name=None):
    bad = _non_finite(pic_diags)
    if bad:
        return False, bad

    d = pic_diags
    if not d or len(d) < 5 or "mBodyInject" not in d[0]:
        return False, "missing log or mBodyInject column"

    reasons = []

    def check(cond, msg):
        logger.debug("    %s: %s", "OK  " if cond else "FAIL", msg)
        if not cond:
            reasons.append(msg)

    if test_name == "bodyreservoir_dipole":
        check(d[-1]["nBodyInject"] > 0, f"expected positive nBodyInject, got {d[-1]['nBodyInject']}")
        n0 = d[0]["nParticles"]
        nMax = max(e["nParticles"] for e in d)
        check(nMax < 2.0 * n0, f"nParticles grew {n0} -> max {nMax} (>= 2x limit)")
        ee0 = max(d[0]["Ee"], 1e-12)
        ee_end = d[-1]["Ee"]
        check(ee_end < 10.0 * max(e["Ee"] for e in d[:3]) + 0.1,
              f"electric energy Ee grew excessively: start={ee0:.4g}, end={ee_end:.4g}")
    else:
        # Base variant starts from near-vacuum and fills [1.5, 2.1].
        check(d[-1]["nBodyInject"] > 0, f"expected positive nBodyInject, got {d[-1]['nBodyInject']}")
        # Self-regulation: early refill injection rate exceeds late-stage rate.
        n_early = d[min(3, len(d) - 1)]["mBodyInject"] - d[0]["mBodyInject"]
        n_late = d[-1]["mBodyInject"] - d[max(0, len(d) - 4)]["mBodyInject"]
        check(n_late < 0.5 * max(n_early, 1e-300),
              f"reservoir did not self-regulate: early dm={n_early:.3e}, late dm={n_late:.3e}")

        # Exact charge balance between injected/present protons and electrons (mi/me = 25).
        q_ion = d[-1]["Mpart0"] / MASS_ION
        q_ele = d[-1]["Mpart1"] / MASS_ELE
        rel_q = abs(q_ion - q_ele) / max(q_ion, 1e-300)
        check(rel_q < 1e-2, f"global ion/electron number mismatch {rel_q:.3e} (>= 1e-2)")

        # Resampling stability after buffer fills.
        n_mid = d[max(1, len(d) // 2)]["nParticles"]
        n_end = d[-1]["nParticles"]
        check(n_end < 1.5 * max(n_mid, 1.0),
              f"nParticles kept growing after fill: mid={n_mid}, end={n_end}")

    if reasons:
        return False, "; ".join(reasons)
    return True, "Passed"


def validate_plot(test_name=None):
    vidx, rows = _run_dir.load_last_out(pattern="z=0*.out")
    if vidx is None or not rows:
        return False, "no z=0*.out plot found"

    x = _run_dir.col(vidx, rows, "X")
    y = _run_dir.col(vidx, rows, "Y")
    rho0 = _run_dir.col(vidx, rows, "RHOS0")
    rho1 = _run_dir.col(vidx, rows, "RHOS1")
    if None in (x, y, rho0, rho1):
        return False, "missing required columns (X, Y, RHOS0, RHOS1)"

    reasons = []

    def check(cond, msg):
        logger.debug("    %s: %s", "OK  " if cond else "FAIL", msg)
        if not cond:
            reasons.append(msg)

    if test_name == "bodyreservoir_dipole":
        n_target = _rho_floor_code(2.0)
        ux1 = _run_dir.col(vidx, rows, "UXS1")
        uy1 = _run_dir.col(vidx, rows, "UYS1")
        uz1 = _run_dir.col(vidx, rows, "UZS1")
        ps1 = _run_dir.col(vidx, rows, "PS1")
        if None in (ux1, uy1, uz1, ps1):
            return False, "missing electron velocity/pressure columns"

        eq_ne = []
        body_rho = []
        max_vthe = 0.0
        max_rmse = 0.0
        for k in range(len(x)):
            r = math.hypot(x[k], y[k])
            if r < 2.35:
                body_rho.append(max(rho0[k], rho1[k]))
            if 2.60 <= r <= 3.05 and abs(y[k]) < 0.30:
                eq_ne.append(rho1[k] / MASS_ELE)
            if rho1[k] > 0.0:
                vth2 = max(ps1[k], 0.0) / rho1[k]
                u2 = ux1[k]**2 + uy1[k]**2 + uz1[k]**2
                max_vthe = max(max_vthe, math.sqrt(vth2))
                max_rmse = max(max_rmse, math.sqrt(vth2 + u2 / 3.0))

        check(max(body_rho or [0.0]) == 0.0,
              f"non-zero plasma inside body r<2.35: max={max(body_rho or [0.0]):.3e}")
        min_eq = min(eq_ne) if eq_ne else 0.0
        check(bool(eq_ne) and min_eq >= 0.45 * n_target,
              f"equatorial dipole buffer depleted: min ne={min_eq:.3e} vs 0.45*floor={0.45*n_target:.3e}")
        check(max_vthe < 0.5, f"max electron thermal speed {max_vthe:.3f}c >= 0.5c")
        check(max_rmse < 0.8, f"max electron RMS speed {max_rmse:.3f}c >= 0.8c")
        if reasons:
            return False, "; ".join(reasons)
        return True, f"Passed (min eq ne/floor={min_eq/n_target:.2f}, max vth_e={max_vthe:.3f}c, max rms_e={max_rmse:.3f}c)"

    # Base variant: check empty body interior and filled buffer shell [1.5, 2.1]
    n_target = _rho_floor_code(2.0)
    body_vals = []
    buf_ni = []
    buf_ne = []
    for k in range(len(x)):
        r = math.hypot(x[k], y[k])
        if r < 1.35:
            body_vals.append(max(rho0[k], rho1[k]))
        elif 1.65 <= r <= 1.95:
            buf_ni.append(rho0[k] / MASS_ION)
            buf_ne.append(rho1[k] / MASS_ELE)

    check(max(body_vals or [0.0]) == 0.0,
          f"non-zero plasma inside body r<1.35: max={max(body_vals or [0.0]):.3e}")
    mean_ni = sum(buf_ni) / len(buf_ni) if buf_ni else 0.0
    mean_ne = sum(buf_ne) / len(buf_ne) if buf_ne else 0.0
    check(0.5 * n_target <= mean_ni <= 1.3 * n_target,
          f"mean buffer ni={mean_ni:.3e} outside [0.5, 1.3]*nFloor ({n_target:.3e})")
    check(0.5 * n_target <= mean_ne <= 1.3 * n_target,
          f"mean buffer ne={mean_ne:.3e} outside [0.5, 1.3]*nFloor ({n_target:.3e})")

    if reasons:
        return False, "; ".join(reasons)
    return True, f"Passed (buffer ni/nFloor={mean_ni/n_target:.2f}, ne/nFloor={mean_ne/n_target:.2f})"
