"""1D3V prototype of five-moment, ten-moment and PIC species in one E solve.

Run with python3 check_moment_solvers.py [test ...] (NumPy only). Without
arguments the tests run in parallel processes and take one to two minutes.
See Sections 2.6-2.10 of the PIC-fluid plan.

Units: dx = 1 and 4*pi is absorbed into the fields and charge, so that
dE/dt = c^2 curl B - J and dB/dt = -curl E. Cells hold fluid moments and B;
nodes hold E, with node i on the left face of cell i. Periodic in x. Each step
solves one linear system for E at level n + theta. Fluid transport inside that
system is iterated to roundoff. Arrays are (component..., x, batch).
"""

import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

GAMMA = 5 / 3
FLOOR = 1e-3  # smallest thermal energy or P eigenvalue, relative
EYE = np.eye(3)
PAIRS = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]


class SweepError(RuntimeError):
    """The transport sweeps diverge because the time step is too large."""


class PositivityError(RuntimeError):
    """Nonpositive density or energy that the retries could not remove."""


def right(f):
    return np.roll(f, -1, -2)


def left(f):
    return np.roll(f, 1, -2)


def grad(f):
    return (right(f) - left(f)) / 2


def face_grad(f):
    """Cell-to-node difference (a node is a face in 1D)."""
    return f - left(f)


def face_div(f):
    """Node-to-cell difference, minus the transpose of face_grad."""
    return right(f) - f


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


def node_advect(md, v):
    """md.grad(v) for a nodal mass flux, in the matching skew form."""
    flux = md * face_grad(v)
    return (right(flux) + flux) / 2


def node_kinetic(md, v):
    """Divergence of the nodal kinetic energy flux md * v_i.v_j/2."""
    return face_div(md * dot(v, left(v)) / 2)


def dilate(flag):
    return flag | right(flag) | left(flag)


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
        # Nodal diffusivities: one for the mass of all species, one of its own.
        self.mass_diff = self.own_diff = 0 * self.rho

    @property
    def energy(self):
        return (trace(self.p) + self.rho * dot(self.u, self.u)) / 2

    @property
    def sound(self):
        """Fastest thermal wave speed along x."""
        c2 = 3 * self.p[0, 0] if self.moments == 10 else GAMMA * self.p[0, 0]
        return np.sqrt(c2 / self.rho)

    def rate(self):
        """Largest transport rate, using extremes over neighboring cells."""

        def widest(f):
            return np.maximum(f, np.maximum(left(f), right(f)))

        factor = 3 if self.moments == 10 else GAMMA
        c2 = factor * widest(trace(self.p) / 3) * widest(1 / self.rho)
        # A dense neighbor carries its mass flux into a light cell.
        flow = widest(abs(self.rho * self.u[0])) / self.rho
        return np.max(flow + np.sqrt(c2))

    def sensor(self):
        """Nodal switch: 0 in smooth flow, 1 at steep or compressive jumps."""
        level = 0.0
        for f in (self.rho, trace(self.p)):
            bend = abs(right(f) - 2 * f + left(f)) / (right(f) + 2 * f + left(f))
            level = np.maximum(level, (bend - 0.02) / 0.08)
        squeeze = np.maximum(left(self.u[0]) - self.u[0], 0)
        speed = np.minimum(self.sound, left(self.sound))
        level = np.maximum(level, left(level))
        return np.clip(np.maximum(level, squeeze / speed - 1), 0, 1)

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
        spread = face_div(self.mass_diff * face_grad(self.rho))
        guess = self.rho - h / 2 * (grad(self.rho * self.u[0]) - spread)
        # Only a linearization weight, so the bound does not affect conservation.
        self.guess = np.maximum(guess, self.rho / 2)
        self.slip = -self.mass_diff * face_grad(self.guess)
        self.viscosity = self.own_diff * to_node(self.guess)
        jump = face_grad(self.u)
        shear = to_cell(self.viscosity * jump[:, None] * jump[None])
        self.friction = 2 * shear if self.moments == 10 else 0
        if self.moments == 5:
            self.friction = isotropic(2 / 3 * trace(shear))
        half = h / 2 * self.qom * self.b[..., 0]
        # tanh makes the endpoint relax by exp(-nu h) for any nu h.
        self.inverse = rotation_inverse(half, np.tanh(h / 2 * self.nu))

    def response(self, e, db, affine, state=None):
        """Step 2: midpoint u, rho, P, mass fluxes and slow force for given E.

        affine = 1 includes the known state; affine = 0 is the linear part.
        self.sweeps is the fixed sweep count; 0 iterates to roundoff. If state
        is given, do a single sweep from it and return (new state, slow force).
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
            convect = convect + node_advect(self.slip, u)
            viscous = face_div(self.viscosity * face_grad(u))
            return convect + grad(p[0]) - viscous

        def flux(u, r):
            return re * u + u0 * (r - affine * re)

        def node_flux(r):
            return -self.mass_diff * face_grad(r)

        def sweep(u, r, p):
            z = affine * u0 + lorentz - h / 2 * slow(u, p) / re
            un = z + cross(z, spin) + dot(z, spin) * spin
            un = un / (1 + dot(spin, spin))
            drho = grad(flux(u, r)[0]) + face_div(node_flux(r))
            rn = affine * self.rho - h / 2 * drho
            work = self.compress(u0, p) + self.compress(u, p0) - old_cmp
            work = work - face_div(self.own_diff * face_grad(p))
            pn = affine * p0 + extra - h / 2 * (work - affine * self.friction)
            if self.moments == 10:
                v = np.stack([pn[i, j] for i, j in PAIRS], 1)
                v = np.einsum("nij,njk->ink", self.inverse, v)
                order = [0, 3, 4, 3, 1, 5, 4, 5, 2]
                pn = v[order].reshape(pn.shape)
            return un, rn, pn

        if state is not None:
            return sweep(*state), slow(state[0], state[2])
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
                raise SweepError
        u, r, p = state
        self.count = count + 1
        return u, r, p, flux(u, r), node_flux(r), slow(u, p)

    def lagged(self, db, state):
        """Pass solver: new state for E = 0 with transport from `state`."""
        self.mid, self.force = self.response(0 * db, db, 1.0, state)
        return self.flux_current(self.mid[0], self.mid[1])

    def flux_current(self, u, r):
        """Mass flux and nodal current of a midpoint velocity and density."""
        m = self.guess * u + self.u * (r - self.guess)
        md = -self.mass_diff * face_grad(r)
        out = self.qom * to_node(m)
        out[0] += self.qom * md
        self.flux = m, md
        return out

    def local(self, e):
        """Pass solver: change of the velocity caused by E in one cell."""
        z, spin = self.h / 2 * self.qom * to_cell(e), self.h / 2 * self.qom * self.b
        return (z + cross(z, spin) + dot(z, spin) * spin) / (1 + dot(spin, spin))

    def complete(self, e):
        """Pass solver: add the response to the solved E."""
        u, r, p = self.mid
        self.mid = u + self.local(e), r, p
        self.flux_current(*self.mid[:2])
        # Tuple used by candidate(); force is the one that produced u.
        return self.mid, (*self.mid, *self.flux, self.force)

    def current(self, e, db, affine):
        """Nodal current at the midpoint."""
        _, _, _, m, md, _ = self.response(e, db, affine)
        out = self.qom * to_node(m)
        out[0] += self.qom * md
        return out

    def solve(self, e, db):
        """Midpoint state for the solved E."""
        self.mid = self.response(e, db, 1.0)

    def candidate(self, e, work):
        """Step 3: conservative update. work is the heat from charge diffusion.

        Returns the cells with nonpositive density or internal energy.
        """
        h = self.h
        u, r, p, m, md, slow = self.mid
        impulse = 2 * (u - self.u) + h * slow / self.guess
        rho1 = self.rho - h * (grad(m[0]) + face_div(md))
        push = pair_divergence(m[0], u) + grad(p[0])
        push = push + node_advect(md, u) + u * face_div(md)
        push = push - face_div(self.viscosity * face_grad(u))
        self.new_rho = rho1
        if np.min(rho1) <= 0:
            return rho1[:, 0] <= 0
        u1 = (self.rho * self.u + r * impulse - h * push) / rho1
        heat = grad(trace(p) / 2 * u[0])
        heat = heat + dot(u, grad(p[0])) + dot(p[0], grad(u))
        heat = heat + (pair_kinetic(m[0], self.u) + pair_kinetic(m[0], u1)) / 2
        heat = heat + (node_kinetic(md, self.u) + node_kinetic(md, u1)) / 2
        spread = self.viscosity * face_grad(dot(u, u) / 2)
        spread = spread + self.own_diff * face_grad(trace(p) / 2)
        heat = heat - face_div(spread)
        energy = self.energy + h * (self.qom * dot(m, to_cell(e)) - heat + work)
        self.new_u, self.new_p = u1, 2 * p - self.p
        self.thermal = energy - rho1 * dot(u1, u1) / 2
        return self.thermal[:, 0] < FLOOR * trace(self.p)[:, 0] / 2

    def borrow(self):
        """Move internal energy into cells below the floor.

        Cells near a shortfall exchange energy with their neighbors. The region
        grows by one cell per iteration until no cell is short.
        """
        floor = FLOOR * trace(self.p) / 2
        if np.sum(self.thermal) <= np.sum(floor):
            raise PositivityError
        region = np.zeros(floor.shape, bool)
        for _ in range(400):
            excess = self.thermal - floor
            short = excess < -1e-9 * floor
            if not np.any(short):
                return
            region = region | short
            gain, grown = 0, region
            for shift in (right, left):
                near = shift(region)
                gain = gain + (region | near) * (shift(excess) - excess)
                grown = grown | near
            # At most half of the difference to the neighbors leaves a cell.
            self.thermal = self.thermal + gain / 4
            region = grown
        raise PositivityError

    def commit(self):
        """Restore the energy and keep the smallest pressure above a floor."""
        self.rho, self.u = self.new_rho, self.new_u
        mean = 2 * self.thermal / 3
        old = trace(self.new_p) / 3
        # A useless trace gives no shape information, so start isotropic.
        shape = np.where(old > 0, self.new_p / np.where(old > 0, old, 1), isotropic(1))
        low = np.linalg.eigvalsh(np.moveaxis(shape[..., 0], 2, 0))[:, :1]
        mix = np.where(low < FLOOR, (FLOOR - low) / (1 - np.minimum(low, 0.5)), 0)
        self.p = mean * ((1 - mix) * shape + mix * isotropic(1))
        return np.count_nonzero(mix)


class Particles:
    """CIC macroparticles with FLEKS time levels: x^{n+1/2} and v^n.

    This is the original ECSIM algorithm. Do not modify it (Section 2.8).
    """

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
        return j + affine * self.source[..., None]

    def accept(self, e, db):
        kick = np.einsum("ijp,jp->ip", self.alpha, self.gather(e[..., 0]))
        self.v = 2 * (self.hat + self.h / 2 * self.qom * kick) - self.v
        self.x = (self.x + self.h * self.v[0]) % self.n


def max_of(arrays):
    return np.maximum.reduce(list(arrays))


class Plasma:
    def __init__(self, species, e, b, light, theta=0.5, switch=None, passes=0):
        self.species, self.light, self.theta = species, light, theta
        self.e, self.b = e[..., None], b[..., None]
        # switch: None uses the sensor, a number fixes it (0 = no dissipation).
        self.switch = switch
        # passes: 0 solves all coupling at once, K uses K passes of Section 2.10.
        self.passes = passes
        self.retries = self.borrowed = self.mixed = 0

    def current(self, e, db, affine):
        """Total midpoint current, linear in E apart from the affine part."""
        return sum(s.current(e, db, affine) for s in self.species)

    def matvec(self, e, h):
        t = self.theta
        db = to_node(-h / 2 * curl_e(e))
        field = e + (t * h * self.light) ** 2 * curl_b(curl_e(e))
        return field + t * h * self.current(e, db, 0.0)

    def setup(self, h):
        for s in self.species:
            s.prepare(to_node(self.b), h)
        zero = np.zeros_like(self.e)
        source = self.light**2 * curl_b(self.b) - self.current(zero, zero, 1.0)
        return self.e + self.theta * h * source

    def diffusivity(self, forced):
        """Common switch, common mass diffusivity, one more per species."""
        if not self.fluids:
            return
        level = max_of(s.sensor() for s in self.fluids)
        if self.switch is not None:
            level = self.switch + 0 * level
        level = np.maximum(level, forced[:, None])
        flow = max_of(abs(s.u[0]) for s in self.fluids)
        stiff = sum(s.rho * s.sound**2 for s in self.fluids)
        common = flow + np.sqrt(stiff / sum(s.rho for s in self.fluids))
        for s in self.fluids:
            own = abs(s.u[0]) + s.sound
            s.mass_diff = level * np.maximum(common, left(common)) / 2
            s.own_diff = level * np.maximum(own, left(own)) / 2

    def step(self, h=1.0):
        self.fluids = [s for s in self.species if isinstance(s, Fluid)]
        forced = np.zeros(self.e.shape[1])
        for attempt in range(4):
            self.diffusivity(forced)
            if self.passes:
                e = self.solve_passes(h)
                bad = self.candidates(e)
            else:
                e = self.solve(self.setup(h), h)
                bad = self.try_fluids(e, to_node(-h / 2 * curl_e(e)))
            if not np.any(bad):
                break
            if self.switch is not None:
                raise PositivityError
            if attempt < 3:
                self.retries += 1
                for _ in range(2 + attempt):
                    bad = dilate(bad[:, None])[:, 0]
                forced = np.maximum(forced, bad)
        else:
            if any(np.min(s.new_rho) <= 0 for s in self.fluids):
                raise PositivityError
            for s in self.fluids:
                self.borrowed += np.any(s.thermal < FLOOR * trace(s.p) / 2)
                s.borrow()
        for s in self.fluids:
            self.mixed += s.commit()
        for s in self.species:
            if isinstance(s, Particles):
                s.accept(e, None)
        self.e = (e - (1 - self.theta) * self.e) / self.theta
        self.b = self.b - h * curl_e(e)

    def solve(self, rhs, h):
        if all(s.qom == 0 for s in self.species):
            return rhs
        size = rhs.size
        basis = np.eye(size).reshape(rhs.shape[:2] + (size,))
        matrix = self.matvec(basis, h).reshape(size, size)
        return np.linalg.solve(matrix, rhs.ravel()).reshape(rhs.shape)

    def solve_passes(self, h):
        """Transport from the last pass, E and the local response together."""
        for s in self.species:
            s.prepare(to_node(self.b), h)
        n = self.e.shape[1]
        size, e = 3 * n, self.e
        basis = np.eye(size).reshape(3, n, size)
        t = self.theta * h
        matrix = basis + (t * self.light) ** 2 * curl_b(curl_e(basis))
        kinetic = [s for s in self.species if isinstance(s, Particles)]
        for s in self.fluids:
            matrix = matrix + t * s.qom * to_node(s.guess[..., :1] * s.local(basis))
        for s in kinetic:
            matrix = matrix + t * s.current(basis, None, 0.0)
        inverse = np.linalg.inv(matrix.reshape(size, size))
        known = self.light**2 * curl_b(self.b)
        known = known - sum(s.current(0 * e, None, 1.0) for s in kinetic)
        states = [(s.u, s.rho, s.p) for s in self.fluids]
        for _ in range(self.passes):
            db = to_node(-h / 2 * curl_e(e))
            lagged = sum(s.lagged(db, y) for s, y in zip(self.fluids, states))
            e = inverse @ (self.e + t * (known - lagged)).ravel()
            e = e.reshape(self.e.shape)
            done = [s.complete(e) for s in self.fluids]
            states = [state for state, _ in done]
        for s, (_, result) in zip(self.fluids, done):
            s.mid = result
        return e

    def try_fluids(self, e, db):
        """Conservative candidates; returns the cells that need a retry."""
        if not self.fluids:
            return False
        for s in self.fluids:
            s.solve(e, db)
        return self.candidates(e)

    def candidates(self, e):
        if not self.fluids:
            return False
        current = sum(s.qom * s.mid[4] for s in self.fluids)
        work = to_cell(current * e[0])
        total = sum(trace(s.p) for s in self.fluids)
        bad = False
        for s in self.fluids:
            bad = bad | s.candidate(e, work * trace(s.p) / total)
        return bad

    def repairs(self):
        return f"retries {self.retries}, borrowed {self.borrowed}, mixed {self.mixed}"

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
    nu=0.0,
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
            species.append(Fluid(sign * wp / mass, rho, u, p + 0 * x, count, nu))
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
    print("Fluid and PIC sharing every cell at rest, 200 steps")
    for name in ("five", "ten"):
        s = make({name: 0.5, "pic": 0.5}, bump=0.005, drift=(0, 0, 0))
        thermal = 1.5 * 2 * 32 * 0.1**2 / GAMMA
        energy0 = s.total_energy()
        for _ in range(200):
            s.step()
        change = abs(s.total_energy() - energy0) / thermal
        print(f"  {name} + PIC: total energy change / thermal {change:.0e}")
        assert change < 1e-9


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


# Density variation, sweeps, dissipation switch (None = sensor).
DRIFT_RUNS = [(0.0, 0, None), (0.5, 0, None), (0.5, 10, None), (0.5, 10, 1.0)]


def drift_noise(all_kinds, runs):
    print("Cross-field drift U||y, B||z, omega_pe*h = 10, c*h/dx = 10")
    common = dict(wp=10.0, wc=2.0, light=10.0, drift=(0, 0.3, 0), b_dir=(0, 0, 1))
    for kinds in all_kinds:
        for density, sweeps, switch in runs:
            s = make(kinds, density=density, noise=1e-6, switch=switch, **common)
            for a in s.species:
                a.sweeps = sweeps
            level = []
            for _ in range(1000):
                s.step()
                level.append(np.max(abs(s.e - np.mean(s.e, 1, keepdims=True))))
            ratio = max(level[-200:]) / max(level[:200])
            name = f"{kinds}, density variation {density}"
            name += ", full dissipation" if switch else ""
            print(f"  {name}, {sweeps or 'converged'} sweeps: dE ratio {ratio:.2f}")
            assert ratio < 3


def check_drift_five():
    drift_noise([{"five": 1}], DRIFT_RUNS[:2])


def check_drift_five_fixed():
    drift_noise([{"five": 1}], DRIFT_RUNS[2:])


def check_drift_ten():
    drift_noise([{"ten": 1}], DRIFT_RUNS[:2])


def check_drift_ten_fixed():
    drift_noise([{"ten": 1}], DRIFT_RUNS[2:])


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
        except (PositivityError, SweepError):
            return np.inf, count
    return thermal() / start, steps


def pic_drift(drift):
    """Known limit of the original PIC algorithm, to be avoided, not fixed."""
    print("Thermal energy ratio after 600 steps, original PIC algorithm")
    for kinds in ({"pic": 1}, {"five": 0.5, "pic": 0.5}, {"ten": 0.5, "pic": 0.5}):
        ratio, count = heating(kinds, drift=drift)
        text = f"{ratio:.3f}" if count == 600 else f"fluid fails at step {count}"
        name = f"{' + '.join(kinds)}, {'drifting' if any(drift) else 'at rest'}"
        print(f"  {name:22} {text}")
        assert (ratio > 2) == any(drift)


def check_pic_rest():
    pic_drift((0, 0, 0))


def check_pic_drift():
    pic_drift((0, 0.3, 0))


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


def steepening(name):
    print("Ion compression at twice the sound speed, 400 time units")
    for switch, h in [(0, 1.0), (None, 1.0), (None, 0.5)]:
        s, steps = make({name: 1}, density=0.2, bump=0.02, switch=switch), 0
        energy = s.total_energy()
        try:
            while steps * h < 400:
                s.step(h)
                steps += 1
        except PositivityError:
            pass
        low = min(np.min(a.rho) / np.mean(a.rho) for a in s.species)
        change = abs(s.total_energy() / energy - 1)
        text = "off" if switch == 0 else "on"
        print(
            f"  {name:4} dissipation {text:3} h={h}: reached {steps * h:g}, "
            f"lowest density {low:.2f}, energy {change:.0e}, {s.repairs()}"
        )
        assert change < 1e-12 and (steps * h == 400) == (switch is None)


def check_steepening_five():
    steepening("five")


def check_steepening_ten():
    steepening("ten")


def riemann(left_state, right_state, xi):
    """Exact Euler solution (rho, u, p) at x/t = xi for GAMMA."""
    g = GAMMA
    (rl, ul, pl), (rr, ur, pr) = left_state, right_state
    cl, cr = np.sqrt(g * pl / rl), np.sqrt(g * pr / rr)

    def wave(p, rho, pk, c):
        if p > pk:
            return (p - pk) * np.sqrt(2 / rho / ((g + 1) * p + (g - 1) * pk))
        return 2 * c / (g - 1) * ((p / pk) ** ((g - 1) / 2 / g) - 1)

    lo, hi = 1e-12, 10 * max(pl, pr) + rl * (abs(ul) + abs(ur)) ** 2
    for _ in range(100):
        p = (lo + hi) / 2
        high = wave(p, rl, pl, cl) + wave(p, rr, pr, cr) + ur - ul > 0
        lo, hi = (lo, p) if high else (p, hi)
    u = (ul + ur + wave(p, rr, pr, cr) - wave(p, rl, pl, cl)) / 2
    out = np.zeros((3, xi.size))
    # Mirror the right side so that one branch covers both waves.
    sides = [(1, rl, ul, pl, cl), (-1, rr, -ur, pr, cr)]
    for sign, rho, v, pk, c in sides:
        s, star = sign * xi, sign * u
        mine = s < star
        if p > pk:
            q = (g - 1) / (g + 1)
            inner = rho * (p / pk + q) / (q * p / pk + 1)
            front = v - c * np.sqrt((g + 1) / 2 / g * p / pk + (g - 1) / 2 / g)
            head = tail = front
        else:
            inner = rho * (p / pk) ** (1 / g)
            head, tail = v - c, star - c * (p / pk) ** ((g - 1) / 2 / g)
        fan = 2 / (g + 1) * (c + (g - 1) / 2 * (v - s)) / c
        inside = (s >= head) & (s < tail)
        for m, value in [
            (mine & (s >= tail), (inner, star, p)),
            (mine & (s < head), (rho, v, pk)),
        ]:
            out[:, m] = np.array([value[0], sign * value[1], value[2]])[:, None]
        m = mine & inside
        fan = np.maximum(fan[m], 0)
        out[0, m] = rho * fan ** (2 / (g - 1))
        out[1, m] = sign * (s[m] + c * fan)
        out[2, m] = pk * fan ** (2 * g / (g - 1))
    return out


def tube(left_state, right_state, n, moments, nu, courant=0.3, boost=0.0):
    """Neutral periodic double tube; returns the state and an exact solution."""
    x = np.arange(n) + 0.5
    inner = (x > n / 4) & (x < 3 * n / 4)
    rho, u, p = np.where(inner, *np.array([right_state, left_state])[:, :, None])
    vel = np.stack([u + boost, 0 * u, 0 * u])
    gas = Fluid(0.0, rho, vel, p, moments, nu)
    s = Plasma([gas], np.zeros((3, n)), np.zeros((3, n)), 1.0)
    speed = max(abs(q[1]) + np.sqrt(3 * q[2] / q[0]) for q in (left_state, right_state))
    time = 0.12 * n / speed
    steps = int(np.ceil(time * (speed + abs(boost)) / courant))
    for _ in range(steps):
        s.step(time / steps)
    y = (x - boost * time) % n
    # The inner half holds right_state, so the two jumps have opposite sense.
    first = riemann(left_state, right_state, (y - n / 4) / time)
    second = riemann(right_state, left_state, (y - 3 * n / 4) / time)
    exact = np.where(y < n / 2, first, second)
    return s, exact


def check_shocks():
    print("Neutral shock tubes against the exact solution, gamma = 5/3")
    # Ten moments use a fast closure so that both models have the same limit.
    cases = {
        "Sod": ((1.0, 0.0, 1.0), (0.125, 0.0, 0.1)),
        "pressure ratio 1e4": ((1.0, 0.0, 100.0), (1.0, 0.0, 0.01)),
        "near vacuum": ((1.0, -2.0, 0.4), (1.0, 2.0, 0.4)),
        "cold streams, Mach 24": ((1.0, 1.0, 1e-3), (1.0, -1.0, 1e-3)),
    }
    for name, (a, b) in cases.items():
        for moments in (5, 10):
            error, note = [], ""
            for n in (128, 256, 512):
                s, exact = tube(a, b, n, moments, 100.0)
                gas = s.species[0]
                error.append(np.mean(abs(gas.rho[:, 0] - exact[0])))
                note = s.repairs()
                assert np.min(gas.rho) > 0
            order = np.log2(error[0] / error[-1]) / 2
            text = " ".join(f"{e:.4f}" for e in error)
            print(f"  {name:22} {moments:2} moments: {text}, order {order:.2f}, {note}")
            assert order > 0.4


def rough(name, sweeps, courant, seeds, passes=0):
    done, worst, notes = 0, 0.0, np.zeros(3, int)
    for seed in range(seeds):
        rng = np.random.default_rng(seed)
        s = make({name: 1}, sound=0.05, drift=(0.05, 0.1, 0), passes=passes)
        # Neutral density with jumps up to 100 and cold spots.
        n = s.e.shape[1]
        shape = 10 ** rng.uniform(-1, 1, (n, 1))
        heat = 10 ** rng.uniform(-2, 0, (n, 1))
        kick = 0.05 * rng.standard_normal((3, n, 1))
        for a in s.species:
            a.rho, a.p, a.u = a.rho * shape, a.p * shape * heat, a.u + kick
            a.sweeps = sweeps
        energy, gauss = s.total_energy(), s.gauss()
        try:
            for _ in range(100):
                s.step(min(1, courant / max(a.rate() for a in s.species)))
            done += 1
        except (PositivityError, SweepError):
            continue
        change = np.max(abs(s.gauss() - gauss)) / 3
        worst = max(worst, abs(s.total_energy() / energy - 1), change)
        notes += [s.retries, s.borrowed, s.mixed]
    return done, worst, notes


def rough_runs(name, sweeps, courant):
    # Without the step limit (courant = inf) ten sweeps do not converge.
    print("Random rough electron-ion states, 100 steps each")
    done, worst, notes = rough(name, sweeps, courant, 8)
    print(
        f"  {name:4} {sweeps or 'converged'} sweeps, h*rate <= {courant:g}: "
        f"{done}/8 finished, energy and Gauss error {worst:.0e}, "
        f"retries {notes[0]}, borrowed {notes[1]}, mixed {notes[2]}"
    )
    assert done == 8 and worst < 1e-12


def check_rough_five():
    rough_runs("five", 0, 1.0)


def check_rough_five_fixed():
    rough_runs("five", 10, 1.0)
    rough_runs("five", 10, np.inf)


def check_rough_ten():
    rough_runs("ten", 0, 1.0)


def check_rough_ten_fixed():
    rough_runs("ten", 10, 1.0)
    rough_runs("ten", 10, np.inf)


def passes_waves(name):
    """Pass solver of Section 2.10: conservation, order, drift, accuracy."""
    print("Pass solver, oblique nonlinear waves, 200 steps")
    full = make({name: 1}, density=0.2, bump=0.005)
    for _ in range(20):
        full.step()
    for passes in (2, 4, 6):
        s = make({name: 1}, density=0.2, bump=0.005, passes=passes)
        gauss0, energy0 = s.gauss(), s.total_energy()
        for count in range(200):
            s.step()
            if count == 19:
                near = np.max(abs(s.e - full.e)) / np.max(abs(full.e))
        gauss = np.max(abs(s.gauss() - gauss0)) / 3
        energy = abs(s.total_energy() / energy0 - 1)
        print(
            f"  {name:4} {passes} passes: Gauss {gauss:.0e}, energy {energy:.0e}, "
            f"E against the full solve {near:.0e}"
        )
        assert max(gauss, energy) < 1e-11 and near < 1e-3
    results = []
    for steps in (16, 32, 64, 512):
        case = dict(wp=0.5, wc=0.25, light=2.0, density=0.2, bump=0.03)
        s = make({name: 1}, passes=4, **case)
        for _ in range(steps):
            s.step(16 / steps)
        results.append(np.concatenate([s.e, 2 * s.b, s.species[0].u]).ravel())
    err = np.array([np.linalg.norm(x - results[-1]) for x in results[:-1]])
    orders = np.log2(err[:-1] / err[1:])
    print(f"  {name:4} 4 passes, orders", " ".join(f"{x:.2f}" for x in orders))
    assert np.all(orders > 1.8)


def check_passes_waves_five():
    passes_waves("five")


def check_passes_waves_ten():
    passes_waves("ten")


def passes_drift(name):
    print("Pass solver, cross-field drift, omega_pe*h = 10, 1000 steps")
    case = dict(wp=10.0, wc=2.0, light=10.0, drift=(0, 0.3, 0), b_dir=(0, 0, 1))
    for passes in (4, 6):
        s = make({name: 1}, density=0.5, noise=1e-6, passes=passes, **case)
        level = []
        for _ in range(1000):
            s.step()
            level.append(np.max(abs(s.e - np.mean(s.e, 1, keepdims=True))))
        ratio = max(level[-200:]) / max(level[:200])
        print(f"  {name:4} {passes} passes: dE ratio {ratio:.2f}")
        assert ratio < 3


def check_passes_drift_five():
    passes_drift("five")


def check_passes_drift_ten():
    passes_drift("ten")


def passes_rough(name):
    print("Pass solver, random rough electron-ion states, 100 steps each")
    for passes in (4, 6):
        for courant in (0.5, 1.0):
            done, worst, notes = rough(name, 0, courant, 8, passes)
            print(
                f"  {name:4} {passes} passes, h*rate <= {courant:g}: {done}/8 "
                f"finished, energy and Gauss error {worst:.0e}, retries "
                f"{notes[0]}, borrowed {notes[1]}, mixed {notes[2]}"
            )
            assert (done == 8 or courant > 0.5) and worst < 1e-12


def check_passes_rough_five():
    passes_rough("five")


def check_passes_rough_ten():
    passes_rough("ten")


def check_harris():
    """Pressure balance of a current sheet, two sheets in a periodic box.

    The current is a sheared flow. Collisionless ten moments turn the shear
    into P_xz, so there this is an equilibrium only with fast isotropization.
    """
    print("Current sheet, ions and electrons carry the current, 400 steps")
    n, wide, light = 64, 5.0, 5.0
    x = np.arange(n) + 0.5
    # B_y = b0 * profile on cells; J_z from its discrete nodal curl.
    b0, wp, rho0 = 0.02, 1.0, 1.0
    shape = np.tanh((x - n / 4) / wide) - np.tanh((x - 3 * n / 4) / wide) - 1
    by = b0 * shape
    current = to_cell((light**2 * (by - np.roll(by, 1)))[:, None])[:, 0]
    pressure = light**2 * (b0**2 - by**2) / 2 + 0.2 * light**2 * b0**2
    for name in ("five", "ten"):
        species = []
        for sign, mass in [(-1, 1.0), (1, 100.0)]:
            u = np.zeros((3, n))
            u[2] = 0.5 * sign * current / (wp * rho0)
            rho = mass * rho0 + 0 * x
            count = 5 if name == "five" else 10
            gas = Fluid(sign * wp / mass, rho, u, pressure / 2, count, 100.0)
            species.append(gas)
        # Each species carries half the current and half the pressure, so the
        # Lorentz force balances each one without E.
        b = np.stack([0 * x, by, 0 * x])
        s = Plasma(species, np.zeros((3, n)), b, light, passes=6)
        flow, error = 0.0, 0.0
        for _ in range(400):
            s.step()
            flow = max(flow, max(np.max(abs(a.u[0])) for a in s.species))
            error = max(error, np.max(abs(s.b[1, :, 0] - by)) / b0)
        speed = light * b0 / np.sqrt(101.0)
        print(f"  {name:4} largest u_x / v_A {flow / speed:.3f}, dB / B0 {error:.3f}")
        assert flow < 0.1 * speed and error < 0.02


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
        run = [sys.executable, __file__]
        with ThreadPoolExecutor(os.cpu_count()) as pool:
            jobs = pool.map(
                lambda name: subprocess.run(
                    run + [name], stdout=-1, stderr=-2, text=True, check=False
                ),
                TESTS,
            )
            failed = []
            for name, job in zip(TESTS, jobs):
                print(job.stdout)
                if job.returncode:
                    failed.append(name)
        sys.exit(f"failed: {failed}" if failed else 0)
