"""1D3V prototype of five-moment, ten-moment and PIC species in one E solve.

Run with python3 check_moment_solvers.py [test ...] (NumPy only). Without
arguments the tests run in parallel processes and take about a minute.
See Sections 2.6-2.8 of the PIC-fluid plan.

Units: dx = 1 and 4*pi is absorbed into the fields and charge, so that
dE/dt = c^2 curl B - J and dB/dt = -curl E. Cells hold fluid moments and B;
nodes hold E, with node i on the left face of cell i. Periodic in x. Each step
solves one linear system for E at level n + theta. Fluid transport inside that
system is iterated to roundoff. Arrays are (component..., x, batch).
"""

import subprocess
import sys

import numpy as np

GAMMA = 5 / 3
EYE = np.eye(3)
PAIRS = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]


class PositivityError(RuntimeError):
    """Nonpositive density or pressure; the scheme has no limiter."""


def right(f):
    return np.roll(f, -1, -2)


def left(f):
    return np.roll(f, 1, -2)


def grad(f):
    return (right(f) - left(f)) / 2


def to_cell(e):
    return (e + right(e)) / 2


def to_node(f):
    return (f + left(f)) / 2


def curl(d):
    """x-directed curl of a vector whose x derivative is d."""
    return np.stack([0 * d[0], -d[2], d[1]])


def curl_e(e):
    return curl(right(e) - e)


def curl_b(b):
    return curl(b - left(b))


def cross(a, b):
    return np.stack(
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    )


def dot(a, b):
    return np.sum(a * b, 0)


def trace(p):
    return p[0, 0] + p[1, 1] + p[2, 2]


def isotropic(p):
    return EYE[:, :, None, None] * p


def advect(mx, u):
    """rho u.grad(u) in the skew form that matches pair_divergence."""
    return (grad(mx * u) + mx * grad(u) - u * grad(mx)) / 2


def pair_divergence(f, g):
    """Divergence of the shared face flux (f_i + f_j)(g_i + g_j)/4."""
    return (grad(f * g) + f * grad(g) + g * grad(f)) / 2


def pair_kinetic(mx, v):
    """Divergence of the face flux (m_i + m_j)/2 * v_i.v_j/2."""
    face = (mx + right(mx)) / 2 * dot(v, right(v)) / 2
    return face - left(face)


def symmetrize(a):
    return a + np.swapaxes(a, 0, 1)


def turn(p, b):
    """Rate of change of <c c> from dc/dt = c x b."""
    return symmetrize(np.stack([cross(p[:, j], b) for j in range(3)], 1))


def rotation_inverse(b, nu):
    """Per-cell inverse of 1 - turn(., b) + nu * deviator on six components."""
    n = b.shape[1]
    mat = np.zeros((n, 6, 6))
    for col, (i, j) in enumerate(PAIRS):
        p = np.zeros((3, 3, n, 1))
        p[i, j] = p[j, i] = 1
        out = p - turn(p, b[..., None]) + nu * (p - isotropic(trace(p) / 3))
        mat[:, :, col] = np.stack([out[r, s, :, 0] for r, s in PAIRS], 1)
    return np.linalg.inv(mat)


class Fluid:
    """Five- or ten-moment species. The pressure is stored as a 3x3 tensor."""

    def __init__(self, qom, rho, u, p, moments=5, nu=0.0):
        self.qom, self.moments, self.nu, self.sweeps = qom, moments, nu, 0
        self.rho, self.u = rho[:, None], u[..., None]
        self.p = isotropic(p[:, None])

    @property
    def energy(self):
        return (trace(self.p) + self.rho * dot(self.u, self.u)) / 2

    def compress(self, u, p):
        """u.grad(P) + pressure strain terms, bilinear in u and P."""
        if self.moments == 5:
            q = p[0, 0]
            return isotropic(u[0] * grad(q) + GAMMA * q * grad(u[0]))
        strain = p[0][:, None] * grad(u)[None]
        return u[0] * grad(p) + p * grad(u[0]) + symmetrize(strain)

    def prepare(self, b_node, h):
        """Step 1: explicit density estimate and local rotation matrices."""
        self.h, self.b = h, to_cell(b_node)
        self.guess = self.rho - h / 2 * grad(self.rho * self.u[0])
        if np.min(self.guess) <= 0:
            raise PositivityError
        half = h / 2 * self.qom * self.b[..., 0]
        self.inverse = rotation_inverse(half, h / 2 * self.nu)

    def response(self, e, db, affine):
        """Step 2: midpoint u, rho, P, mass flux and slow force for given E.

        affine = 1 includes the known state; affine = 0 is the linear part.
        self.sweeps is the fixed sweep count; 0 iterates to roundoff.
        """
        h, a, re, u0, p0 = self.h, self.qom, self.guess, self.u, self.p
        sweeps = self.sweeps
        spin = h / 2 * a * self.b
        lorentz = h / 2 * a * (to_cell(e) + cross(u0, to_cell(db)))
        old_adv = affine * advect(re * u0[0], u0)
        old_cmp = affine * self.compress(u0, p0)
        extra = 0.0
        if self.moments == 10:
            extra = h / 2 * a * turn(p0 + 0 * db[0], to_cell(db))

        def slow(u, p):
            convect = advect(re * u0[0], u) + advect(re * u[0], u0) - old_adv
            return convect + grad(p[0])

        def flux(u, r):
            return re * u + u0 * (r - affine * re)

        def sweep(u, r, p):
            z = affine * u0 + lorentz - h / 2 * slow(u, p) / re
            un = z + cross(z, spin) + dot(z, spin) * spin
            un = un / (1 + dot(spin, spin))
            rn = affine * self.rho - h / 2 * grad(flux(u, r)[0])
            work = self.compress(u0, p) + self.compress(u, p0) - old_cmp
            pn = affine * p0 + extra - h / 2 * work
            if self.moments == 10:
                v = np.stack([pn[i, j] for i, j in PAIRS], 1)
                v = np.einsum("nij,njk->ink", self.inverse, v)
                order = [0, 3, 4, 3, 1, 5, 4, 5, 2]
                pn = v[order].reshape(pn.shape)
            return un, rn, pn

        shape = np.broadcast_shapes(u0.shape, e.shape)
        state = (
            affine * u0 + np.zeros(shape),
            affine * self.rho + np.zeros(shape[1:]),
            affine * p0 + np.zeros((3,) + shape),
        )
        for count in range(sweeps or 400):
            new = sweep(*state)
            change = max(
                np.max(abs(x - y)) / max(np.max(abs(x)), 1e-300)
                for x, y in zip(new, state)
            )
            state = new
            if not sweeps and change < 1e-13:
                break
        else:
            if not sweeps:
                raise RuntimeError("transport sweeps did not converge")
        u, r, p = state
        self.count = count + 1
        return u, r, p, flux(u, r), slow(u, p)

    def current(self, e, db, affine):
        """Nodal current and cell charge at the midpoint."""
        _, r, _, m, _ = self.response(e, db, affine)
        return self.qom * to_node(m), self.qom * r

    def accept(self, e, db):
        """Step 3: conservative update from the solved midpoint E."""
        h = self.h
        u, r, p, m, slow = self.response(e, db, 1.0)
        impulse = 2 * (u - self.u) + h * slow / self.guess
        rho1 = self.rho - h * grad(m[0])
        push = pair_divergence(m[0], u) + grad(p[0])
        u1 = (self.rho * self.u + r * impulse - h * push) / rho1
        heat = grad(trace(p) / 2 * u[0])
        heat = heat + dot(u, grad(p[0])) + dot(p[0], grad(u))
        heat = heat + (pair_kinetic(m[0], self.u) + pair_kinetic(m[0], u1)) / 2
        energy = self.energy + h * (self.qom * dot(m, to_cell(e)) - heat)
        thermal = energy - rho1 * dot(u1, u1) / 2
        p1 = 2 * p - self.p
        p1 = p1 * thermal / (trace(p1) / 2)
        if min(np.min(rho1), np.min(thermal)) <= 0:
            raise PositivityError
        if np.min(np.linalg.eigvalsh(np.moveaxis(p1[..., 0], 2, 0))) <= 0:
            raise PositivityError
        self.rho, self.u, self.p = rho1, u1, p1


class Particles:
    """CIC macroparticles with FLEKS time levels: x^{n+1/2} and v^n."""

    def __init__(self, qom, x, v, mass, cells):
        self.qom, self.x, self.v, self.mass, self.n = qom, x, v, mass, cells

    @property
    def energy(self):
        return self.mass * dot(self.v, self.v) / 2

    def gather(self, f):
        return f[:, self.i] * self.w0 + f[:, self.j] * self.w1

    def deposit(self, values):
        lo = np.bincount(self.i, values * self.w0, self.n)
        return lo + np.bincount(self.j, values * self.w1, self.n)

    def prepare(self, b_node, h):
        self.h = h
        self.i = np.floor(self.x).astype(int) % self.n
        self.j = (self.i + 1) % self.n
        self.w1 = self.x - np.floor(self.x)
        self.w0 = 1 - self.w1
        b = h / 2 * self.qom * self.gather(b_node[..., 0])
        spin = np.stack([cross(EYE[:, [k]] + 0 * b, b) for k in range(3)], 1)
        alpha = EYE[:, :, None] + spin + b[:, None] * b[None]
        self.alpha = alpha / (1 + dot(b, b))
        self.hat = np.einsum("ijp,jp->ip", self.alpha, self.v)
        q = self.qom * self.mass
        self.source = np.stack([self.deposit(q * c) for c in self.hat])
        self.charge = self.deposit(q + 0 * self.x)
        n = self.n
        self.matrix = np.zeros((3, n, 3, n))
        nodes = ((self.i, self.w0), (self.j, self.w1))
        for r in range(3):
            for s in range(3):
                value = q * h / 2 * self.qom * self.alpha[r, s]
                for g, wg in nodes:
                    for k, wk in nodes:
                        self.matrix[r, :, s, :] += np.bincount(
                            g * n + k, value * wg * wk, n * n
                        ).reshape(n, n)

    def current(self, e, db, affine):
        j = np.einsum("rgsk,skb->rgb", self.matrix, e)
        return j + affine * self.source[..., None], None

    def drift_current(self, velocity):
        """Explicit current of the charge moving with the nodal velocity."""
        u = self.gather(velocity)
        return np.stack([self.deposit(self.qom * self.mass * c) for c in u])

    def accept(self, e, db):
        kick = np.einsum("ijp,jp->ip", self.alpha, self.gather(e[..., 0]))
        self.v = 2 * (self.hat + self.h / 2 * self.qom * kick) - self.v
        self.x = (self.x + self.h * self.v[0]) % self.n

    def mass_velocity(self):
        rho = self.deposit(self.mass + 0 * self.x)
        return rho, np.stack([self.deposit(self.mass * c) for c in self.v])


class Plasma:
    def __init__(self, species, e, b, light, theta=0.5, drift_fix=True):
        self.species, self.light, self.theta = species, light, theta
        self.e, self.b, self.drift_fix = e[..., None], b[..., None], drift_fix

    def current(self, e, db, affine):
        """Total midpoint current, linear in E apart from the affine part."""
        total, fluid_charge = 0.0, 0.0
        for s in self.species:
            j, charge = s.current(e, db, affine)
            total = total + j
            if charge is not None:
                fluid_charge = fluid_charge + charge
        if self.velocity is not None:
            # PIC charge from Gauss's law, moving with the PIC bulk velocity.
            charge = to_node(right(e[0]) - e[0] - fluid_charge)
            total = total + self.velocity[..., None] * charge
            total = total - affine * self.explicit[..., None]
        return total

    def matvec(self, e, h):
        t = self.theta
        db = to_node(-h / 2 * curl_e(e))
        field = e + (t * h * self.light) ** 2 * curl_b(curl_e(e))
        return field + t * h * self.current(e, db, 0.0)

    def setup(self, h):
        for s in self.species:
            s.prepare(to_node(self.b), h)
        moving = [s for s in self.species if isinstance(s, Particles)]
        self.velocity = None
        if moving and self.drift_fix:
            rho, m = (sum(x) for x in zip(*(s.mass_velocity() for s in moving)))
            self.velocity = m / rho
            self.explicit = sum(s.drift_current(self.velocity) for s in moving)
        zero = np.zeros_like(self.e)
        source = self.light**2 * curl_b(self.b) - self.current(zero, zero, 1.0)
        return self.e + self.theta * h * source

    def step(self, h=1.0):
        rhs = self.setup(h)
        size = rhs.size
        basis = np.eye(size).reshape(rhs.shape[:2] + (size,))
        matrix = self.matvec(basis, h).reshape(size, size)
        e = np.linalg.solve(matrix, rhs.ravel()).reshape(rhs.shape)
        db = to_node(-h / 2 * curl_e(e))
        for s in self.species:
            s.accept(e, db)
        self.e = (e - (1 - self.theta) * self.e) / self.theta
        self.b = self.b - h * curl_e(e)

    def total_energy(self):
        field = np.sum(self.e**2) + self.light**2 * np.sum(self.b**2)
        return field / 2 + sum(np.sum(s.energy) for s in self.species)

    def gauss(self):
        charge = sum(s.qom * s.rho for s in self.species)
        return right(self.e[0]) - self.e[0] - charge


def make(
    kinds,
    n=32,
    wp=3.0,
    wc=0.6,
    light=5.0,
    drift=(0.1, 0.1, 0),
    b_dir=(1, 0, 1),
    density=0.0,
    bump=0.0,
    noise=0.0,
    sound=0.1,
    ppc=64,
    **kw,
):
    """Electron-ion plasma, mass ratio 100, with E = -U x B.

    kinds maps "five", "ten" or "pic" to its share of each species.
    """
    rng = np.random.default_rng(1)
    x = 2 * np.pi * (np.arange(n) + 0.5) / n
    b0 = wc / wp * np.array(b_dir, float) / np.linalg.norm(b_dir)
    drift = np.array(drift, float)
    species = []
    for sign, mass in [(-1, 1.0), (1, 100.0)]:
        for kind, share in kinds.items():
            p = share * sound**2 / GAMMA
            if kind == "pic":
                xp = (np.arange(n * ppc) + 0.5) / ppc
                th = np.sqrt(sound**2 / GAMMA / mass)
                v = th * rng.standard_normal((3, n * ppc))
                v += (drift - v.mean(1))[:, None]
                v[0] += bump * np.sin(2 * np.pi * xp / n)
                w = share * mass / ppc
                species.append(Particles(sign * wp / mass, xp, v, w, n))
                continue
            u = np.repeat(drift[:, None], n, 1)
            u = u + noise * rng.standard_normal((3, n))
            u[0] += bump * np.sin(x)
            u[1:] += 0.5 * bump * np.stack([np.cos(x), np.sin(x + 1)])
            rho = share * mass * (1 + density * np.cos(x))
            count = 5 if kind == "five" else 10
            species.append(Fluid(sign * wp / mass, rho, u, p + 0 * x, count))
    e = np.repeat(-np.cross(drift, b0)[:, None], n, 1)
    return Plasma(species, e, np.repeat(b0[:, None], n, 1), light, **kw)


def check_conservation():
    print("Conservation, nonlinear waves with oblique drift, 200 steps")
    for kinds, sweeps in [({"five": 1}, 0), ({"ten": 1}, 0), ({"ten": 1}, 4)]:
        s = make(kinds, density=0.2, bump=0.005)
        for a in s.species:
            a.sweeps = sweeps
        mass0 = np.array([np.sum(a.rho) for a in s.species])
        gauss0, energy0 = s.gauss(), s.total_energy()
        for _ in range(200):
            s.step()
        mass = max(abs(np.array([np.sum(a.rho) for a in s.species]) / mass0 - 1))
        gauss = np.max(abs(s.gauss() - gauss0)) / 3
        energy = abs(s.total_energy() / energy0 - 1)
        name = f"{kinds}, {sweeps or 'converged'} sweeps"
        print(f"  {name}: mass {mass:.0e}, Gauss {gauss:.0e}, energy {energy:.0e}")
        assert max(mass, gauss, energy) < 1e-11
    for fix in (False, True):
        s = make({"ten": 0.5, "pic": 0.5}, bump=0.005, drift_fix=fix)
        thermal = 1.5 * 2 * 32 * 0.1**2 / GAMMA
        energy0 = s.total_energy()
        # The explicit form becomes unstable, so it is measured for 50 steps.
        for _ in range(200 if fix else 50):
            s.step()
        change = abs(s.total_energy() - energy0) / thermal
        name = "implicit" if fix else "explicit"
        print(f"  ten + PIC, {name} PIC drift current: energy/thermal {change:.0e}")
        assert change < (0.05 if fix else 1e-9)


def check_translation():
    print("Translation of a 50% density variation, 100 steps")
    for kinds in ({"five": 1}, {"ten": 1}):
        s = make(kinds, wc=1e-9, drift=(0.3, 0.1, 0), b_dir=(1, 0, 0), density=0.5)
        u0, p0 = s.species[0].u, s.species[0].p
        for _ in range(100):
            s.step()
        err_u = max(np.max(abs(a.u - u0)) for a in s.species)
        err_p = max(np.max(abs(a.p - p0)) for a in s.species) / p0[0, 0, 0, 0]
        print(f"  {kinds}: velocity error {err_u:.0e}, pressure error {err_p:.0e}")
        assert err_u < 1e-10 and err_p < 1e-7


def check_order():
    print("Time refinement at fixed grid")
    for kinds in ({"five": 1}, {"ten": 1}):
        results = []
        for steps in (16, 32, 64, 512):
            s = make(kinds, wp=0.5, wc=0.25, light=2.0, density=0.2, bump=0.03)
            for _ in range(steps):
                s.step(16 / steps)
            parts = [s.e, 2 * s.b]
            for a in s.species:
                scale = np.sqrt(np.mean(a.rho))
                parts += [a.rho / scale, scale * a.u, a.p]
            results.append(np.concatenate([x.ravel() for x in parts]))
        err = [np.linalg.norm(x - results[-1]) for x in results[:-1]]
        orders = np.log2(np.array(err[:-1]) / err[1:])
        print(f"  {kinds}: orders", " ".join(f"{x:.2f}" for x in orders))
        assert np.all(orders > 1.8)


def drift_noise(all_kinds):
    print("Cross-field drift U||y, B||z, omega_pe*h = 10, c*h/dx = 10")
    common = dict(wp=10.0, wc=2.0, light=10.0, drift=(0, 0.3, 0), b_dir=(0, 0, 1))
    for kinds in all_kinds:
        for density, sweeps in [(0.0, 0), (0.5, 0), (0.5, 10)]:
            s = make(kinds, density=density, noise=1e-6, **common)
            for a in s.species:
                a.sweeps = sweeps
            level = []
            for _ in range(1000):
                s.step()
                level.append(np.max(abs(s.e - np.mean(s.e, 1, keepdims=True))))
            ratio = max(level[-200:]) / max(level[:200])
            name = f"{kinds}, density variation {density}"
            print(f"  {name}, {sweeps or 'converged'} sweeps: dE ratio {ratio:.2f}")
            assert ratio < 3


def check_drift_five():
    drift_noise([{"five": 1}])


def check_drift_ten():
    drift_noise([{"ten": 1}])


def heating(kinds, steps=600, **kw):
    s = make(kinds, wp=10.0, wc=2.0, light=10.0, b_dir=(0, 0, 1), **kw)

    def thermal():
        total = 0.0
        for a in s.species:
            if isinstance(a, Particles):
                c = a.v - a.v.mean(1, keepdims=True)
                total += a.mass * np.sum(c * c) / 2
            else:
                total += np.sum(trace(a.p)) / 2
        return total

    start = thermal()
    for count in range(steps):
        try:
            s.step()
        except PositivityError:
            return np.inf, count
    return thermal() / start, steps


def check_pic_drift():
    print("Thermal energy ratio after 600 steps of cross-field drift")
    moving = (0, 0.3, 0)
    cases = [
        ("PIC at rest, explicit", {"pic": 1}, (0, 0, 0), False),
        ("PIC, explicit drift current", {"pic": 1}, moving, False),
        ("PIC, implicit drift current", {"pic": 1}, moving, True),
        ("five + PIC, implicit", {"five": 0.5, "pic": 0.5}, moving, True),
        ("ten + PIC, implicit", {"ten": 0.5, "pic": 0.5}, moving, True),
        ("ten + PIC, explicit", {"ten": 0.5, "pic": 0.5}, moving, False),
    ]
    for name, kinds, drift, fix in cases:
        ratio, count = heating(kinds, drift=drift, drift_fix=fix)
        text = f"{ratio:.3f}" if count == 600 else f"fluid P < 0 at step {count}"
        print(f"  {name:30} {text}")
        assert (ratio > 2) == (drift == moving and not fix)


def check_gyration():
    print("Unresolved gyration, Omega_e*h = 20: pressure change after one step")
    for kinds in ({"five": 1}, {"ten": 1}):
        s = make(kinds, wp=0.01, wc=20.0, light=1.0, drift=(0, 0, 0), b_dir=(1, 0, 0))
        e = s.species[0]
        x = 2 * np.pi * np.arange(32) / 32
        e.u = np.stack([0 * x, 0.3 * np.cos(x), 0 * x])[..., None]
        p0 = trace(e.p)
        s.step()
        change = np.max(abs(trace(e.p) - p0)) / p0[0, 0]
        print(f"  {kinds}: relative trace change {change:.0e}")
        assert change < 0.1


def check_compression():
    """Electron pressure response to compression across a strong field."""
    print("d ln P / d ln n of electrons in a fast wave, t = 25")
    print("  double-adiabatic limit: perpendicular 2, parallel 1; five-moment 5/3")
    results = {}
    for name in ("five", "ten", "pic"):
        s = make(
            {name: 1},
            wp=1.0,
            wc=1.0,
            light=3.0,
            drift=(0, 0, 0),
            b_dir=(0, 0, 1),
            bump=0.02,
            ppc=1024,
        )
        before = electron_modes(s)
        for _ in range(25):
            s.step()
        n, perp, par = electron_modes(s) - before
        results[name] = perp / n, par / n
        print(f"  {name:5} perpendicular {perp / n:.2f}, parallel {par / n:.2f}")
    assert np.allclose(results["ten"], (2, 1), atol=0.1)
    assert np.allclose(results["ten"], results["pic"], atol=0.25)


def electron_modes(s):
    """Amplitude of cos(kx) in ln n, ln P_perp and ln P_par."""
    a, n = s.species[0], s.e.shape[1]
    if isinstance(a, Fluid):
        rho, p = a.rho[:, 0], a.p[..., 0]
    else:
        # Undo half a drift so that positions and velocities are both at n.
        cell = np.floor((a.x - a.v[0] / 2) % n).astype(int) % n
        rho = np.bincount(cell, minlength=n) * a.mass
        u = np.stack([np.bincount(cell, c, n) for c in a.v]) * a.mass / rho
        c = a.v - u[:, cell]
        p = np.zeros((3, 3, n))
        for i in range(3):
            p[i, i] = np.bincount(cell, c[i] ** 2, n) * a.mass
    wave = 2 * np.cos(2 * np.pi * (np.arange(n) + 0.5) / n) / n
    perp = (p[0, 0] + p[1, 1]) / 2
    return np.array([wave @ np.log(f) for f in (rho, perp, p[2, 2])])


def check_steepening():
    print("Ion compression at twice the sound speed (expected loss of positivity)")
    for kinds in ({"five": 1}, {"ten": 1}):
        times = []
        for h in (1.0, 0.5):
            s, steps = make(kinds, density=0.2, bump=0.02), 0
            try:
                while steps * h < 400:
                    s.step(h)
                    steps += 1
            except PositivityError:
                pass
            times.append(steps * h)
        print(f"  {kinds}: time {times[0]:g} with h = 1, {times[1]:g} with h = 0.5")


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
    print("GMRES products per step at 1e-6: full matrix, local mass matrix only")
    for wp, light in [(1.0, 10.0), (10.0, 10.0), (10.0, 3.0), (30.0, 10.0)]:
        text = []
        for kind in ("five", "ten"):
            s = make(
                {kind: 1},
                n=64,
                wp=wp,
                wc=0.2 * wp,
                light=light,
                drift=(0.2, 0.2, 0),
                density=0.3,
                noise=1e-3,
            )
            for _ in range(3):
                s.step()
            rhs, shape = s.setup(1.0), s.e.shape

            def apply(v):
                return s.matvec(v.reshape(shape), 1.0).ravel()

            full = gmres_count(apply, rhs.ravel(), s.e.ravel(), 1e-6)
            for a in s.species:
                a.u, a.p = 0 * a.u, 0 * a.p
            local = gmres_count(apply, rhs.ravel(), s.e.ravel(), 1e-6)
            text.append(f"{kind} {full} vs {local}")
        print(f"  omega_pe*h={wp:g}, c*h/dx={light:g}: {', '.join(text)}")


TESTS = {k[6:]: v for k, v in list(globals().items()) if k.startswith("check_")}

if __name__ == "__main__":
    if len(sys.argv) > 1:
        for test in sys.argv[1:]:
            TESTS[test]()
    else:
        jobs = [
            subprocess.Popen(
                [sys.executable, __file__, name], stdout=-1, stderr=-2, text=True
            )
            for name in TESTS
        ]
        failed = []
        for name, job in zip(TESTS, jobs):
            print(job.communicate()[0])
            if job.returncode:
                failed.append(name)
        sys.exit(f"failed: {failed}" if failed else 0)
