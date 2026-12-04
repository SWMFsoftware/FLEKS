#!/usr/bin/env python3
"""Validator for the physics-based adaptive timestep test (tests/adaptive_dt).

Variants:
  * adaptive_dt (PARAM.in): standalone semi-implicit full PIC with default
    dtMode = auto (resolves to physics). A tenuous hot-electron cavity has
    v_th,e ~ 3.35 c', which must NOT throttle dt below dx / c'.
  * adaptive_dt_legacy (PARAM.in.legacy): explicit dtMode = legacy, confirming
    that legacy thermal-speed control throttles c'*dt/dx well below 0.5.
"""

import logging
import math

logger = logging.getLogger(__name__)

# In this deck: lNormSI = 1e5 m, uNormSI = 2e6 m/s, dx_min = 1.0 -> dx/c' = 0.05 s.
DT_LIGHT_SI = 1.0e5 / 2.0e6
TIME_MAX_SI = 0.8


def validate_log(pic_diags=None, test_name=None):
    if not pic_diags or len(pic_diags) < 2:
        return False, "insufficient PIC log entries"

    for entry in pic_diags:
        cyc = entry.get("nStep", entry.get("cycle", -1))
        for key in ("Etot", "Ee", "Eb", "Epart"):
            val = entry.get(key, 0.0)
            if not math.isfinite(val):
                return False, f"non-finite {key} at cycle {cyc}"

    t_end = pic_diags[-1]["time"]
    n_steps = int(pic_diags[-1].get("nStep", pic_diags[-1].get("cycle", 0)))
    if t_end < 0.99 * TIME_MAX_SI:
        return False, f"did not reach TimeMax={TIME_MAX_SI}: t_end={t_end}"
    if n_steps <= 0:
        return False, f"invalid nStep={n_steps}"

    e0 = pic_diags[0]["Etot"]
    max_drift = max(abs(r["Etot"] - e0) / max(abs(e0), 1e-30) for r in pic_diags)
    if max_drift > 0.02:
        return False, f"excessive total energy drift {max_drift:.4e} (> 2%)"

    mean_dt_si = t_end / n_steps
    mean_c_cfl = mean_dt_si / DT_LIGHT_SI

    logger.debug(
        "    [%s] nStep=%d, t_end=%.4f s, mean dt=%.4e s, mean c'*dt/dx=%.3f, max |dE|/E0=%.4e",
        test_name, n_steps, t_end, mean_dt_si, mean_c_cfl, max_drift,
    )

    if test_name == "adaptive_dt_legacy":
        if mean_c_cfl >= 0.35:
            return False, (
                f"expected legacy mode to be throttled by v_th,e > c' "
                f"(mean c'*dt/dx={mean_c_cfl:.3f} >= 0.35)"
            )
    else:
        if mean_c_cfl < 0.8:
            return False, (
                f"expected physics mode to bypass v_th,e > c' throttling "
                f"(mean c'*dt/dx={mean_c_cfl:.3f} < 0.8)"
            )

    return True, "Passed"
