"""Field-solve cost of outer midpoint passes in a 1D toy problem (Section 3.5).

Run with python3 check_pass_cost.py (NumPy only, under a minute).

Counts unpreconditioned GMRES matrix-vector products for the centered midpoint
scheme with averaged B. The baseline is one solve at relative tolerance 1e-6
starting from E^n. The problem is linear and periodic with 96 cells, a 50%
density variation and oblique drift. The varying density supplies nonconstant
coefficients only; this is not an equilibrium and not a stability test. Costs
of rebuilding the fluid matrix, transport and communication are excluded.
h = dx = 1 and 4*pi is absorbed into the fields and charge.
"""

import numpy as np

N = 96
SIZE = 14 * N
FIELD_E = np.arange(8 * N, 11 * N)
REST = np.setdiff1d(np.arange(SIZE), FIELD_E)


def cross(v):
    x, y, z = v
    return np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])


def operators(wp, light, sound=0.1, mass_ratio=100.0):
    """Return the implicit part and the part lagged by the outer iteration."""
    eye = np.eye(N)
    right = np.roll(eye, 1, 1)
    avg, diff = (eye + right) / 2, right - eye  # node to cell
    centered = (right - right.T) / 2
    density = 1 + 0.5 * np.cos(2 * np.pi * np.arange(N) / N)
    drift = np.array([0.2, 0.2, 0.0])
    b0 = 0.2 * np.array([1.0, 0.0, 1.0]) / np.sqrt(2)
    curl = cross([1, 0, 0])
    implicit, lagged = np.zeros((SIZE, SIZE)), np.zeros((SIZE, SIZE))

    def at(i):
        return slice(i * N, (i + 1) * N)

    for j, sign, mass in [(0, -1.0, 1.0), (4, 1.0, mass_ratio)]:
        q = sign * wp
        lagged[at(j), at(j)] -= drift[0] * centered
        lagged[at(j), at(j + 1)] -= centered * density
        lagged[at(j + 1), at(j)] -= sound**2 / mass * centered / density
        rotation = -q / mass * cross(b0)
        magnetic = q / mass * cross(drift)
        for p in range(3):
            v = at(j + 1 + p)
            lagged[v, v] -= drift[0] * centered
            implicit[v, at(8 + p)] += q / mass * avg
            implicit[at(8 + p), v] -= q * avg.T * density
            implicit[at(8 + p), at(j)] -= q * drift[p] * avg.T
            for r in range(3):
                implicit[v, at(j + 1 + r)] += rotation[p, r] * eye
                lagged[v, at(11 + r)] += magnetic[p, r] * avg @ avg.T
    for p in range(3):
        for r in range(3):
            implicit[at(8 + p), at(11 + r)] -= light**2 * curl[p, r] * diff.T
            implicit[at(11 + p), at(8 + r)] -= curl[p, r] * diff
    return implicit, lagged


def gmres(a, b, x0, tol, limit=400):
    """Unrestarted GMRES to absolute tolerance; returns x and matvec count."""
    r = b - a @ x0
    beta = np.linalg.norm(r)
    if beta <= tol:
        return x0, 1
    basis, hess = [r / beta], np.zeros((limit + 1, limit))
    for j in range(limit):
        v = a @ basis[j]
        for _ in range(2):
            for i, u in enumerate(basis):
                h = u @ v
                hess[i, j] += h
                v = v - h * u
        hess[j + 1, j] = np.linalg.norm(v)
        rhs = np.zeros(j + 2)
        rhs[0] = beta
        small = hess[: j + 2, : j + 1]
        y = np.linalg.lstsq(small, rhs, rcond=None)[0]
        if np.linalg.norm(small @ y - rhs) <= tol:
            return x0 + np.array(basis).T @ y, j + 2
        basis.append(v / hess[j + 1, j])
    raise RuntimeError("GMRES did not converge")


def main():
    print("omega_pe*h c*h/dx   tol  start passes matvecs     r    error")
    for wp, light in [(1.0, 10.0), (10.0, 10.0), (10.0, 3.0), (30.0, 10.0)]:
        implicit, lagged = operators(wp, light)
        eye = np.eye(SIZE)
        left = eye - implicit / 2
        inner = np.linalg.inv(left[np.ix_(REST, REST)])
        to_e, from_e = left[np.ix_(FIELD_E, REST)], left[np.ix_(REST, FIELD_E)]
        schur = left[np.ix_(FIELD_E, FIELD_E)] - to_e @ inner @ from_e
        solve = np.linalg.inv(eye - (implicit + lagged) / 2)
        # Forty exact steps from velocity noise give a developed state.
        state = np.zeros(SIZE)
        rng = np.random.default_rng(0)
        state[N : 4 * N] = 1e-3 * rng.standard_normal(3 * N)
        for _ in range(40):
            state = 2 * solve @ state - state
        exact = solve @ state

        def field_solve(mid, guess, tol):
            f = state + lagged @ mid / 2
            rhs = f[FIELD_E] - to_e @ (inner @ f[REST])
            e, count = gmres(schur, rhs, guess, tol * np.linalg.norm(rhs))
            new = np.empty(SIZE)
            new[FIELD_E], new[REST] = e, inner @ (f[REST] - from_e @ e)
            return new, count

        baseline = field_solve(state, state[FIELD_E], 1e-6)[1]
        for tol in [1e-6, 1e-10]:
            for warm in [False, True]:
                mid, total = state, 0
                for passes in range(1, 60):
                    guess = mid if warm else state
                    new, count = field_solve(mid, guess[FIELD_E], tol)
                    total += count
                    change = np.linalg.norm(new - mid) / np.linalg.norm(new)
                    mid = new
                    if change < tol:
                        break
                error = np.linalg.norm(mid - exact) / np.linalg.norm(exact)
                assert error < 100 * tol
                print(
                    f"{wp:10g} {light:6g} {tol:.0e} {'warm' if warm else 'cold':>5}"
                    f" {passes:6d} {total:7d} {total / baseline:5.1f} {error:8.0e}"
                )


if __name__ == "__main__":
    main()
