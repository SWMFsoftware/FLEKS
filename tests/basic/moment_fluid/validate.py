#!/usr/bin/env python3
"""Validator for the moment fluids (#MOMENTFLUID, tests/basic/moment_fluid)."""

import math

# Limits of the relative change of the total energy. The solver tolerance is
# 1e-8 (1e-6 for the current sheet).
ENERGY_TOL = {
    "full": 1e-11,
    "wave5": 1e-10,
    "wave6": 1e-10,
    "wave10": 1e-10,
    "alfven6": 1e-10,
    "sheet6": 1e-7,
    "sheet10": 1e-7,
}


def _fit_frequency(times, values, guess):
    """Frequency near guess that explains most of the variance of values."""

    def residual(omega):
        # Least squares of a + b cos + c sin with 3x3 normal equations.
        rows = [(1.0, math.cos(omega * t), math.sin(omega * t)) for t in times]
        mat = [[sum(r[i] * r[j] for r in rows) for j in range(3)] for i in range(3)]
        vec = [sum(r[i] * v for r, v in zip(rows, values)) for i in range(3)]
        rhs = vec[:]
        for i in range(3):
            for j in range(i + 1, 3):
                f = mat[j][i] / mat[i][i]
                mat[j] = [x - f * y for x, y in zip(mat[j], mat[i])]
                rhs[j] -= f * rhs[i]
        sol = [0.0] * 3
        for i in reversed(range(3)):
            sol[i] = (rhs[i] - sum(mat[i][j] * sol[j] for j in range(i + 1, 3))) / mat[
                i
            ][i]
        return -sum(s * v for s, v in zip(sol, vec))

    trials = [guess * (0.8 + 0.002 * i) for i in range(201)]
    return min(trials, key=residual)


def _check_frequency(pic_diags, key, omega, text):
    """Compare half the frequency of the energy key with omega."""
    fit = 0.5 * _fit_frequency(
        [d["time"] for d in pic_diags], [d[key] for d in pic_diags], 2 * omega
    )
    error = fit / omega - 1.0
    text += f", frequency error {100 * error:+.1f}%"
    if not abs(error) < 0.02:
        return False, text
    return True, "Passed (" + text + ")"


def validate_log(pic_diags=None, test_name=None):
    """Conservation of energy and mass, and the frequency of the waves."""
    if not pic_diags or len(pic_diags) < 3:
        return False, "No PIC log"
    case = (test_name or "").lower().rsplit("_", 1)[-1]
    if case not in ENERGY_TOL:
        case = "full"
    first, last = pic_diags[0], pic_diags[-1]

    change = max(abs(d["Etot"] / first["Etot"] - 1.0) for d in pic_diags)
    if not change < ENERGY_TOL[case]:
        return False, f"Total energy changes by {change:.1e}"
    for key in ("Mpart0", "Mpart1"):
        if key in first and not abs(last[key] / first[key] - 1.0) < 1e-12:
            return False, f"{key} is not conserved"
    if last.get("nParticles", 0) != 0:
        return False, "Particles were created"
    text = f"energy change {change:.1e}"

    if case == "full":
        # No numerical heating of the electrons.
        heat = max(abs(d["Epart0"] / first["Epart0"] - 1.0) for d in pic_diags)
        if not heat < 1e-9:
            return False, f"Electron energy changes by {heat:.1e}"
    elif case.startswith("wave"):
        # The energy of the ambipolar field varies with twice the frequency.
        g = 5.0 / 3.0 if case == "wave5" else 3.0
        temperature, k = 5e-4, 2.0 * math.pi / 16.0
        omega = k * math.sqrt(g * 2.0 * temperature / 1.04)
        return _check_frequency(pic_diags, "Ee", omega, text)
    elif case == "alfven6":
        # The field starts as the sum of the left- and right-hand waves. Its
        # energy varies with the sum of their frequencies.
        speed, d_i, k = 0.05, 0.1, 2.0 * math.pi / 16.0
        stiffening = 0.232
        omega = k * speed * math.sqrt(1.0 + stiffening + (k * d_i / 2.0) ** 2)
        return _check_frequency(pic_diags, "Eb", omega, text)
    elif case.startswith("sheet"):
        # The tearing sheets turn magnetic into plasma energy.
        ratio = last["Eb"] / first["Eb"]
        text += f", magnetic energy ratio {ratio:.3f}"
        if not 0.8 < ratio < 1.0:
            return False, text
    return True, "Passed (" + text + ")"
