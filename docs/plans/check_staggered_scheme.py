"""Nonlinear 1D3V prototype of the staggered two-fluid scheme (Section 2.6).

Run with python3 check_staggered_scheme.py (NumPy only, about a minute).

Units: dx = 1 and 4*pi is absorbed into the fields and charge, so that
dE/dt = c^2 curl B - J and dB/dt = -curl E. Cells hold rho, m, total energy and
B; nodes hold E, with node i on the left face of cell i. The grid is periodic
in x. Only pressure is lagged; each step solves one linear system for E.
Transport inside that system is iterated to roundoff.
"""

import numpy as np

GAMMA = 5 / 3


def grad(f):
    """Centered cell gradient G (axis 1 is x)."""
    return (np.roll(f, -1, 1) - np.roll(f, 1, 1)) / 2


def to_cell(e):
    return (e + np.roll(e, -1, 1)) / 2


def to_node(f):
    return (f + np.roll(f, 1, 1)) / 2


def curl(d):
    """x-directed curl of a vector whose x derivative is d."""
    return np.stack([0 * d[0], -d[2], d[1]])


def curl_e(e):
    return curl(np.roll(e, -1, 1) - e)


def curl_b(b):
    return curl(b - np.roll(b, 1, 1))


def cross(a, b):
    return np.stack(
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    )


def dot(a, b):
    return np.sum(a * b, 0, keepdims=True)


def rotate(z, b):
    """Solve y = z + y x b."""
    return (z + cross(z, b) + dot(z, b) * b) / (1 + dot(b, b))


def advect(mx, u):
    """rho u.grad(u) in the skew form that matches momentum_flux."""
    return (grad(mx * u) + mx * grad(u) - u * grad(mx)) / 2


def pair_divergence(f, g):
    """Divergence of the shared face flux (f_i + f_j)(g_i + g_j)/4."""
    return (grad(f * g) + f * grad(g) + g * grad(f)) / 2


class PositivityError(RuntimeError):
    """Nonpositive density or pressure; the scheme has no limiter."""


def fixed_point(update, x, tol=1e-13, limit=200):
    for _ in range(limit):
        new = update(x)
        if np.max(abs(new - x)) <= tol * max(np.max(abs(new)), 1e-300):
            return new
        x = new
    raise RuntimeError("transport iteration did not converge")


class Species:
    def __init__(self, qom, rho, u, p):
        self.qom, self.rho, self.m = qom, rho, rho * u
        self.energy = p / (GAMMA - 1) + dot(self.m, u) / 2

    def copy(self):
        new = object.__new__(Species)
        new.__dict__ = dict(self.__dict__)
        return new

    @property
    def u(self):
        return self.m / self.rho

    @property
    def p(self):
        return (GAMMA - 1) * (self.energy - dot(self.m, self.u) / 2)

    def predict(self, b_cell, h):
        """Known half-step quantities, all from the integer-level state."""
        self.h, self.u0 = h, self.u
        ux = self.u0[:1]
        p = self.p
        self.p_half = p - h / 2 * (ux * grad(p) + GAMMA * p * grad(ux))
        self.rho_e = self.rho - h / 2 * grad(self.m[:1])
        self.b_cell = b_cell
        if min(np.min(self.p_half), np.min(self.rho_e)) <= 0:
            raise PositivityError

    def response(self, e_cell, db_cell, affine):
        """Velocity, density and mass flux at the midpoint.

        affine = 1 gives the full response. affine = 0 keeps only the part
        linear in E, which is the fluid term in the matrix-vector product.
        """
        h, a, re = self.h, self.qom, self.rho_e[..., None]
        ue, bc = self.u0[..., None], self.b_cell[..., None]
        push = np.zeros_like(ue)
        push[:1] = grad(self.p_half)[..., None]
        rhs = h / 2 * a * (e_cell + cross(ue, db_cell))
        rhs = rhs + affine * (ue - h / 2 * push / re)
        old = affine * advect(re * ue[:1], ue)

        def convection(u):
            # Newton linearization of rho u.grad(u) about u^n.
            return advect(re * ue[:1], u) + advect(re * u[:1], ue) - old

        ub = fixed_point(
            lambda u: rotate(rhs - h / 2 * convection(u) / re, h / 2 * a * bc),
            rotate(rhs, h / 2 * a * bc),
        )

        def flux(rb):
            return re * ub + ue * (rb - affine * re)

        rho0 = affine * self.rho[..., None]
        rb = fixed_point(lambda r: rho0 - h / 2 * grad(flux(r)[:1]), affine * re)
        return ub, rb, flux(rb), convection(ub) + affine * push

    def accept(self, e_cell, db_cell):
        """Conservative update from the solved midpoint E."""
        h = self.h
        sol = self.response(e_cell[..., None], db_cell[..., None], 1.0)
        ub, rb, mb, slow = (x[..., 0] for x in sol)
        lorentz = 2 * (ub - self.u0) + h * slow / self.rho_e
        rho1 = self.rho - h * grad(mb[:1])
        m1 = self.m + rb * lorentz - h * pair_divergence(mb[:1], ub)
        m1[:1] -= h * grad(self.p_half)
        u0, u1 = self.u0, m1 / rho1
        # Kinetic energy flux from both end states, then pressure work.
        kinetic = 0.0
        for v in (u0, u1):
            kinetic = kinetic + pair_kinetic(mb[:1], v) / 2
        work = ub[:1] * grad(self.p_half) + self.p_half * grad(ub[:1])
        gain = self.qom * dot(mb, e_cell)
        thermal = self.p / (GAMMA - 1)
        known = self.energy + h * (gain - kinetic - work) - dot(m1, u1) / 2
        known = known - h / 2 * grad(thermal * ub[:1])
        thermal = fixed_point(
            lambda x: known - h / 2 * grad(x * ub[:1]), thermal
        )
        self.rho, self.m = rho1, m1
        self.energy = thermal + dot(m1, u1) / 2
        if min(np.min(rho1), np.min(thermal)) <= 0:
            raise PositivityError


def pair_kinetic(mx, v):
    """Divergence of the face flux (m_i + m_j)/2 * v_i.v_j/2."""

    def right(f):
        return np.roll(f, -1, 1)

    face = (mx + right(mx)) / 2 * dot(v, right(v)) / 2
    return face - np.roll(face, 1, 1)


class Plasma:
    def __init__(self, species, e, b, light):
        self.species, self.e, self.b, self.light = species, e, b, light

    def copy(self):
        return Plasma([s.copy() for s in self.species], self.e, self.b, self.light)

    def current(self, e, db, affine):
        """Midpoint nodal current for a batch of E (last axis)."""
        e_cell, db_cell = to_cell(e), to_cell(to_node(db))
        return sum(
            s.qom * to_node(s.response(e_cell, db_cell, affine)[2])
            for s in self.species
        )

    def matvec(self, e, h):
        """Left-hand side of the E equation applied to a batch of E."""
        db = -h / 2 * curl_e(e)
        field = e - h / 2 * self.light**2 * curl_b(db)
        return field + h / 2 * self.current(e, db, 0.0)

    def setup(self, h):
        b_cell = to_cell(to_node(self.b))
        for s in self.species:
            s.predict(b_cell, h)
        zero = np.zeros(self.e.shape + (1,))
        source = self.current(zero, zero, 1.0)[..., 0]
        return self.e + h / 2 * (self.light**2 * curl_b(self.b) - source)

    def step(self, h):
        rhs = self.setup(h)
        size = rhs.size
        basis = np.eye(size).reshape(rhs.shape + (size,))
        matrix = self.matvec(basis, h).reshape(size, size)
        mid = np.linalg.solve(matrix, rhs.ravel()).reshape(rhs.shape)
        db = -h / 2 * curl_e(mid)
        for s in self.species:
            s.accept(to_cell(mid), to_cell(to_node(db)))
        self.e, self.b = 2 * mid - self.e, self.b + 2 * db

    def gauss(self):
        charge = sum(s.qom * s.rho for s in self.species)[0]
        return np.roll(self.e[0], -1) - self.e[0] - charge

    def total_energy(self):
        field = np.sum(self.e**2) + self.light**2 * np.sum(self.b**2)
        return field / 2 + sum(np.sum(s.energy) for s in self.species)

    def momentum(self):
        field = cross(to_cell(self.e), self.b)
        return sum(np.sum(s.m, 1) for s in self.species) + np.sum(field, 1)

    def vector(self):
        parts = [self.e.ravel(), self.light * self.b.ravel()]
        for s in self.species:
            root = np.sqrt(np.mean(s.rho))
            parts += [(s.rho / root).ravel(), (s.m / root).ravel(), s.p.ravel()]
        return np.concatenate(parts)


def make(n, wp, wc, light, drift, b_dir, density, bump=0.0, noise=0.0, sound=0.1):
    """Neutral electron-ion plasma, mass ratio 100, E = -U x B."""
    rng = np.random.default_rng(1)
    x = 2 * np.pi * np.arange(n) / n
    b0 = wc / wp * np.array(b_dir, float) / np.linalg.norm(b_dir)
    drift = np.array(drift, float)
    b = np.repeat(b0[:, None], n, 1)
    e = np.repeat(-np.cross(drift, b0)[:, None], n, 1)
    species = []
    for sign, mass in [(-1, 1.0), (1, 100.0)]:
        u = np.repeat(drift[:, None], n, 1)
        u = u + bump * np.stack([np.sin(x), np.cos(x), np.sin(x + 1)])
        u = u + noise * rng.standard_normal((3, n))
        rho = mass * (1 + density * np.cos(x))[None]
        p = np.full((1, n), sound**2 / GAMMA)
        species.append(Species(sign * wp / mass, rho, u, p))
    return Plasma(species, e, b, light)


def check_conservation():
    print("Nonlinear waves and drift, 200 steps, omega_pe*h = 3, c*h/dx = 5")
    s = make(32, 3.0, 0.6, 5.0, (0.1, 0.1, 0), (1, 0, 1), 0.2, bump=0.005)
    start = s.copy()
    gauss0, energy0 = s.gauss(), s.total_energy()
    for _ in range(200):
        s.step(1.0)
    mass = max(
        abs(np.sum(a.rho - b.rho)) / np.sum(b.rho)
        for a, b in zip(s.species, start.species)
    )
    gauss = np.max(abs(s.gauss() - gauss0)) / 3.0
    energy = abs(s.total_energy() / energy0 - 1)
    change = np.max(abs(s.momentum() - start.momentum()))
    scale = sum(np.sum(np.linalg.norm(a.m, axis=0)) for a in start.species)
    print(f"  relative change: mass {mass:.1e}, Gauss {gauss:.1e},")
    print(f"  total energy {energy:.1e}, total momentum {change / scale:.1e}\n")
    assert mass < 1e-12 and gauss < 1e-11 and energy < 1e-11


def check_steepening():
    """Ion velocity amplitude at twice the ion sound speed: expected failure."""
    times = []
    for h in (1.0, 0.5):
        s = make(32, 3.0, 0.6, 5.0, (0.1, 0.1, 0), (1, 0, 1), 0.2, bump=0.02)
        steps = 0
        try:
            while steps * h < 400:
                s.step(h)
                steps += 1
        except PositivityError:
            pass
        times.append(steps * h)
        assert steps * h < 400
    print("Supersonic ion compression loses positivity at time", *times, "for h = 1, 0.5\n")


def check_translation():
    s = make(32, 3.0, 1e-9, 5.0, (0.3, 0.1, 0), (1, 0, 0), 0.5)
    u0, p0 = s.species[0].u, s.species[0].p
    for _ in range(100):
        s.step(1.0)
    err_u = max(np.max(abs(a.u - u0)) for a in s.species)
    err_p = max(np.max(abs(a.p / p0 - 1)) for a in s.species)
    print(f"Density translation, 100 steps: u error {err_u:.1e}, p error {err_p:.1e}\n")
    assert err_u < 1e-11 and err_p < 1e-9


def check_order():
    base = make(32, 0.5, 0.25, 2.0, (0.1, 0.1, 0), (1, 0, 1), 0.2, bump=0.03)

    def run(steps, time=16.0):
        s = base.copy()
        for _ in range(steps):
            s.step(time / steps)
        return s.vector()

    ref = run(1024)
    errors = [np.linalg.norm(run(n) - ref) for n in (16, 32, 64, 128)]
    orders = np.log2(np.array(errors[:-1]) / errors[1:])
    print("Time refinement at fixed grid: errors", " ".join(f"{x:.2e}" for x in errors))
    print("  observed orders", " ".join(f"{x:.2f}" for x in orders), "\n")
    assert np.all(orders[1:] > 1.8)


def check_noise():
    print("Cross-field drift with 1e-6 velocity noise, U||y, B||z, 2000 steps")
    for wp, density in [(1.0, 0.0), (10.0, 0.0), (10.0, 0.5)]:
        s = make(
            32, wp, 0.2 * wp, 10.0, (0, 0.3, 0), (0, 0, 1), density, noise=1e-6
        )
        peaks = []
        for i in range(1, 2001):
            s.step(1.0)
            level = np.max(abs(s.e - np.mean(s.e, 1, keepdims=True)))
            if i <= 200 or i > 1800:
                peaks.append(level)
        early, late = max(peaks[:200]), max(peaks[200:])
        print(
            f"  omega_pe*h={wp:g}, density variation {density:g}:"
            f" peak dE first 200 {early:.1e}, last 200 {late:.1e}"
        )
        assert late < 5 * early


def check_gyration():
    """Transverse flow varying along B with Omega_e*h = 20 (b = 10)."""
    s = make(32, 0.01, 20.0, 1.0, (0, 0, 0), (1, 0, 0), 0.0)
    e = s.species[0]
    x = 2 * np.pi * np.arange(32) / 32
    e.m = e.rho * np.stack([0 * x, 0.3 * np.cos(x), 0 * x])
    e.energy = e.energy + dot(e.m, e.u) / 2
    p0 = e.p
    bias = (GAMMA - 1) * np.max(dot(e.m, e.u)) / 2 * 100 / 101
    s.step(1.0)
    change = np.max(abs(e.p - p0))
    print("\nUnresolved gyration, one step: max pressure change / p0")
    print(f"  this scheme {change / p0[0, 0]:.1e}, midpoint formula {bias / p0[0, 0]:.1e}")
    assert change < 0.05 * bias


def gmres_count(apply, rhs, x0, tol):
    r = rhs - apply(x0)
    beta, goal = np.linalg.norm(r), tol * np.linalg.norm(rhs)
    basis, hess = [r / beta], np.zeros((rhs.size + 1, rhs.size))
    for j in range(rhs.size):
        v = apply(basis[j])
        for _ in range(2):
            for i, q in enumerate(basis):
                c = q @ v
                hess[i, j] += c
                v = v - c * q
        hess[j + 1, j] = np.linalg.norm(v)
        target = np.zeros(j + 2)
        target[0] = beta
        small = hess[: j + 2, : j + 1]
        y = np.linalg.lstsq(small, target, rcond=None)[0]
        if np.linalg.norm(small @ y - target) <= goal:
            return j + 2
        basis.append(v / hess[j + 1, j])
    return rhs.size


def check_cost():
    print("\nGMRES products per step at 1e-6: full matrix vs local mass matrix")
    for wp, light in [(1.0, 10.0), (10.0, 10.0), (10.0, 3.0), (30.0, 10.0)]:
        s = make(96, wp, 0.2 * wp, light, (0.2, 0.2, 0), (1, 0, 1), 0.3, noise=1e-3)
        for _ in range(3):
            s.step(1.0)
        rhs, shape = s.setup(1.0), s.e.shape

        def apply(v):
            return s.matvec(v.reshape(shape + (1,)), 1.0).ravel()

        full = gmres_count(apply, rhs.ravel(), s.e.ravel(), 1e-6)
        # Dropping the drift from the matrix leaves the existing local stencil.
        for a in s.species:
            a.u0 = 0 * a.u0
        local = gmres_count(apply, rhs.ravel(), s.e.ravel(), 1e-6)
        print(
            f"  omega_pe*h={wp:g}, c*h/dx={light:g}: {full} vs {local},"
            f" ratio {full / local:.2f}"
        )


if __name__ == "__main__":
    check_conservation()
    check_steepening()
    check_translation()
    check_order()
    check_noise()
    check_gyration()
    check_cost()
