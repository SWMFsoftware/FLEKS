"""Linear 3D drift tests for the FLEKS PIC-fluid plan (Sections 2.1, 2.6, 3.6).

Run with python3 check_magnetized_drift.py (NumPy only, under a minute).

Units: h = dx = 1 and 4*pi is absorbed into the fields and charge. Uniform
electron-ion plasma with common drift U, background B0 and E0 = -U x B0. The
perturbations are isentropic Fourier modes. State per species: fractional
density n and velocity u. Fields: E at nodes, B at cells. There is no Gauss
correction, limiter, entropy mode, particle noise or interface.
"""

import numpy as np

SOUND, LIGHT, MASS_RATIO, SPEED = 0.1, 10.0, 100.0, 0.3
SPECIES = [(0, -1.0, 1.0), (4, 1.0, MASS_RATIO)]
DENSITY = [0, 4]
OTHER = [i for i in range(14) if i not in DENSITY]


def cross(v):
    """Matrix of v x (.)."""
    x, y, z = v
    return np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])


def symbols(k):
    """Node-to-cell average w and node-to-cell gradient i*d."""
    c, s = np.cos(k / 2), np.sin(k / 2)
    grad = 2 * s * np.array([c[1] * c[2], c[0] * c[2], c[0] * c[1]])
    return c.prod(), grad


def operator(k, drift, b0, wp, average_flux=True, average_b=True):
    """Semidiscrete operator A in dX/dt = A X, with |Omega_e| = 0.2 omega_pe."""
    w, grad = symbols(k)
    # Averaging the face fluxes transversely turns sin(k) into w * grad.
    flux = w * grad if average_flux else np.sin(k)
    b_weight = w * w if average_b else 1.0
    b0 = 0.2 * b0 / np.linalg.norm(b0)
    a = np.zeros((14, 14), complex)
    for j, sign, mass in SPECIES:
        q = sign * wp
        u = slice(j + 1, j + 4)
        advect = -1j * flux @ drift
        a[j, j] = advect
        a[j, u] = -1j * flux
        a[u, j] = -1j * flux * SOUND**2 / mass
        a[u, u] = advect * np.eye(3) - q / mass * cross(b0)
        a[u, 8:11] = q / mass * w * np.eye(3)
        a[u, 11:14] = q / mass * b_weight * cross(drift)
        a[8:11, u] = -q * w * np.eye(3)
        a[8:11, j] = -q * w * drift
    a[8:11, 11:14] = 1j * LIGHT**2 * cross(grad)
    a[11:14, 8:11] = -1j * cross(grad)
    return a


def continuum(wave, drift, b0, wp, light, coupling):
    """Continuum operator at wavevector `wave`, current scaled by coupling."""
    b0 = 0.2 * b0 / np.linalg.norm(b0)
    a = np.zeros((14, 14), complex)
    for j, sign, mass in SPECIES:
        q = sign * wp
        u = slice(j + 1, j + 4)
        a[j, j] = -1j * wave @ drift
        a[j, u] = -1j * wave
        a[u, j] = -1j * wave * SOUND**2 / mass
        a[u, u] = -1j * wave @ drift * np.eye(3) - q / mass * cross(b0)
        a[u, 8:11] = q / mass * np.eye(3)
        a[u, 11:14] = q / mass * cross(drift)
        a[8:11, u] = -q * coupling * np.eye(3)
        a[8:11, j] = -q * coupling * drift
    a[8:11, 11:14] = 1j * light**2 * cross(wave)
    a[11:14, 8:11] = -1j * cross(wave)
    return a


def midpoint(a):
    eye = np.eye(len(a))
    return np.linalg.solve(eye - a / 2, eye + a / 2)


def staggered(a, centered_charge):
    """One step with n at half levels and u, E, B at integer levels.

    State: (u, E, B)^n, n^{n+1/2}, n^{n-1/2}. The drift part of the current
    uses n^{n+1/2}, or (n^{n-1/2} + 2 n^{n+1/2} + n^{n+3/2})/4 if
    centered_charge. Advection and field coupling are implicit midpoint.
    """
    nw, nt = len(OTHER), len(DENSITY)
    a_ww, a_wt = a[np.ix_(OTHER, OTHER)], a[np.ix_(OTHER, DENSITY)]
    a_tw, a_tt = a[np.ix_(DENSITY, OTHER)], a[np.ix_(DENSITY, DENSITY)]
    current = np.zeros_like(a_wt)
    current[6:9] = a_wt[6:9]
    pressure = a_wt - current
    now, side = (0.5, 0.25) if centered_charge else (1.0, 0.0)
    left = np.block(
        [
            [np.eye(nw) - a_ww / 2, -side * current],
            [-a_tw, np.eye(nt) - a_tt / 2],
        ]
    )
    right = np.block(
        [
            [np.eye(nw) + a_ww / 2, pressure + now * current, side * current],
            [np.zeros((nt, nw)), np.eye(nt) + a_tt / 2, np.zeros((nt, nt))],
        ]
    )
    shift = np.hstack([np.zeros((nt, nw)), np.eye(nt), np.zeros((nt, nt))])
    return np.vstack([np.linalg.solve(left, right), shift])


def staggered_gauss(k, wp):
    """Gauss residual with integer-level charge (n^{n-1/2} + n^{n+1/2})/2.

    It is conserved only if the two stored densities already satisfy the
    discrete continuity equation with u^n. Every state produced by a step does;
    an arbitrary initial state does not.
    """
    row = np.zeros(16, complex)
    row[6:9] = 1j * symbols(k)[1]
    row[12:14] = row[14:16] = [wp / 2, -wp / 2]
    return row


def radius(g):
    return np.max(np.abs(np.linalg.eigvals(g)))


def samples(dim, count, kmax=3.1):
    """Random wavevectors and random drift and magnetic-field directions."""
    rng = np.random.default_rng(5)
    for _ in range(count):
        k = np.zeros(3)
        k[:dim] = rng.uniform(-kmax, kmax, dim)
        v = rng.standard_normal(3)
        yield k, SPEED * v / np.linalg.norm(v), rng.standard_normal(3)


def check_equivalence():
    worst = 0.0
    for k, drift, b0 in samples(3, 500):
        w, grad = symbols(k)
        scale = np.r_[np.ones(8), np.full(3, w), np.full(3, w * w)]
        mapped = scale[:, None] * operator(k, drift, b0, 10.0) / scale
        target = continuum(w * grad, drift, b0, 10.0, LIGHT / w, w * w)
        worst = max(worst, np.max(abs(mapped - target)) / np.max(abs(target)))
    print(f"Averaged scheme vs rescaled continuum: mismatch {worst:.1e}\n")
    assert worst < 1e-13


def check_midpoint():
    cases = {
        "raw B, averaged flux": dict(average_b=False),
        "averaged B, plain flux": dict(average_flux=False),
        "averaged B, averaged flux": {},
    }
    print("Converged midpoint, max spectral radius - 1")
    for dim, kmax in [(1, 3.1), (2, 3.1), (3, 3.1), (2, np.pi / 4)]:
        for wp in [1.0, 10.0, 100.0]:
            row = {
                name: max(
                    radius(midpoint(operator(k, u, b, wp, **kw)))
                    for k, u, b in samples(dim, 1000, kmax)
                )
                - 1
                for name, kw in cases.items()
            }
            text = ", ".join(f"{name} {g:.1e}" for name, g in row.items())
            print(f"  {dim}D |k_d|<{kmax:.2f} omega_pe*h={wp:g}: {text}")
            assert row["averaged B, averaged flux"] < 1e-10
            assert row["raw B, averaged flux"] > 1e-6
            assert dim == 1 or row["averaged B, plain flux"] > 1e-3


def check_staggered():
    print("\nStaggered density, max spectral radius - 1 and Gauss defect")
    for dim in [1, 2, 3]:
        for wp in [1.0, 10.0, 100.0]:
            text = []
            for centered in [False, True]:
                growth = defect = 0.0
                for k, u, b in samples(dim, 1000):
                    g = staggered(operator(k, u, b, wp), centered)
                    ell = staggered_gauss(k, wp)
                    # Apply the one-step change to a state made by a step.
                    residual = np.linalg.norm((ell @ g - ell) @ g)
                    growth = max(growth, radius(g) - 1)
                    scale = np.linalg.norm(ell) * np.linalg.norm(g)
                    defect = max(defect, residual / scale)
                if centered:
                    assert growth < 1e-10 and defect < 1e-10
                else:
                    assert growth > 1e-5 and defect > 1e-5
                name = "centered" if centered else "half-step"
                text.append(f"{name} {growth:.1e} (Gauss {defect:.1e})")
            print(f"  {dim}D omega_pe*h={wp:g}: {', '.join(text)}")

    print("\nk||x, U||y, B0||z: growth rate as the time step is halved")
    drift, b0 = np.array([0, SPEED, 0]), np.array([0, 0, 1.0])
    for wp in [1.0, 10.0]:
        for centered in [False, True]:
            rates = []
            for n in [1, 2, 4, 8, 16]:
                peak = max(
                    radius(
                        staggered(
                            operator(np.array([k, 0, 0]), drift, b0, wp) / n,
                            centered,
                        )
                    )
                    for k in np.linspace(0.05, 3.1, 60)
                )
                rates.append(n * np.log(peak))
            name = "centered " if centered else "half-step"
            print(f"  omega_pe={wp:g} {name}", " ".join(f"{r:.1e}" for r in rates))
            assert centered or rates[-1] < rates[0] / 4


if __name__ == "__main__":
    check_equivalence()
    check_midpoint()
    check_staggered()
