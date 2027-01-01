"""1D3V prototype of a six-moment species (Section 2.11 of the PIC-fluid plan).

Run with python3 check_six_moments.py [test ...] (NumPy only, about a minute).
The pressure is P = p I + chi D (bb - I/3) with p the mean pressure,
D = p_par - p_perp and b the direction of the midpoint magnetic field. The
switch chi is 1 where the species is magnetized and 0 where it is not. The
pass solver, units and grid are those of check_moment_solvers.
"""

import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import check_magnetized_drift as lin
import check_moment_solvers as base
from check_moment_solvers import (
    FLOOR,
    advect,
    cross,
    dot,
    face_div,
    face_grad,
    grad,
    isotropic,
    node_advect,
    to_cell,
    trace,
)
from check_phase0 import grow, species_operator

TINY = 1e-300


class Six(base.Fluid):
    """Six moments. self.q = (p, D) is stored, self.p is the tensor."""

    def __init__(self, fluid, b, closure=0.0, fixed=None):
        self.__dict__.update(fluid.__dict__)
        self.moments, self.closure, self.fixed = 6, closure, fixed
        mean = trace(self.p) / 3
        self.q = np.stack([mean, 0 * mean])
        self.chi = 1.0 + 0 * mean
        self.set_field(b)

    def set_field(self, b):
        """Physical tensor at integer time, for output, sensor and energy."""
        self.p = self.tensor(self.q, b, 1.0)

    @staticmethod
    def shape(b):
        """bb - I/3, zero without a field."""
        size = dot(b, b)
        unit = b[:, None] * b[None] / np.maximum(size, TINY)
        return np.where(size > 0, unit - isotropic(1 / 3 + 0 * size), 0)

    def tensor(self, q, b, chi):
        return isotropic(q[0]) + chi * q[1] * self.shape(b)

    @property
    def sides(self):
        """Parallel and perpendicular pressure."""
        return self.q[0] + 2 / 3 * self.q[1], self.q[0] - self.q[1] / 3

    @property
    def sound(self):
        # The fastest wave has c^2 <= 3 max(p_par, p_perp)/rho.
        return np.sqrt(3 * np.maximum(*self.sides) / self.rho)

    def rate(self):
        def widest(f):
            return np.maximum(f, np.maximum(base.left(f), base.right(f)))

        c2 = 3 * widest(np.maximum(*self.sides)) * widest(1 / self.rho)
        flow = widest(abs(self.rho * self.u[0])) / self.rho
        return np.max(flow + np.sqrt(c2))

    def strain(self, u, shape):
        """(bb - I/3) : grad u for gradients along x."""
        return dot(shape[0], grad(u))

    def squeeze(self, u, q, shape):
        """Transport of (p, D), bilinear in u and q."""
        s, div = self.strain(u, shape), grad(u[0])
        mean = u[0] * grad(q[0]) + 5 / 3 * q[0] * div + 2 / 3 * self.chi * q[1] * s
        skew = u[0] * grad(q[1]) + 5 / 3 * q[1] * div
        return np.stack([mean, skew + self.chi * (3 * q[0] + q[1]) * s])

    def prepare(self, b_node, h):
        super().prepare(b_node, h)
        # Frequency of the particle motion where the field is too weak to bind
        # the particles, compared with the gyrofrequency.
        rough = np.sqrt(dot(grad(self.b), grad(self.b)))
        shear = np.sqrt(dot(grad(self.u), grad(self.u)))
        thermal = np.sqrt(self.q[0] / self.rho)
        weak = abs(self.qom) * thermal * rough + shear**2
        strong = self.qom**2 * dot(self.b, self.b)
        self.chi = strong**2 / np.maximum(strong**2 + weak**2, TINY)
        if self.fixed is not None:
            self.chi = self.fixed + 0 * self.chi
        nu = self.closure + (1 - self.chi) * np.sqrt(weak) * (self.fixed is None)
        self.damp = np.tanh(h / 2 * nu)
        # Viscous heat: friction = 2 * shear tensor, split along and across b.
        jump = face_grad(self.u)
        heat = 2 * to_cell(self.viscosity * jump[:, None] * jump[None])
        shape = self.shape(self.b)
        skew = 1.5 * np.sum(heat * shape, (0, 1))
        self.friction = np.stack([trace(heat) / 3, self.chi * skew])
        self.start = True

    def lagged(self, db, state):
        h, a, re, u0, q0 = self.h, self.qom, self.guess, self.u, self.q
        # The field at the midpoint sets the direction and the change of B.
        turn = to_cell(db)
        self.b_mid = self.b + turn
        shape = self.shape(self.b_mid)
        q = q0 if self.start else self.q_mid
        self.start = False
        u, r = state[0], state[1]
        p = self.tensor(q, self.b_mid, self.chi)
        convect = advect(re * u0[0], u) + advect(re * u[0], u0) - advect(re * u0[0], u0)
        convect = convect + node_advect(self.slip, u)
        self.force = convect + grad(p[0]) - face_div(self.viscosity * face_grad(u))
        spin = h / 2 * a * self.b
        z = u0 + h / 2 * a * cross(u0, turn) - h / 2 * self.force / re
        un = z + cross(z, spin) + dot(z, spin) * spin
        un = un / (1 + dot(spin, spin))
        m = re * u + u0 * (r - re)
        rn = self.rho - h / 2 * (grad(m[0]) - face_div(self.mass_diff * face_grad(r)))
        work = self.squeeze(u0, q, shape) + self.squeeze(u, q0, shape)
        work = work - self.squeeze(u0, q0, shape)
        work = work - face_div(self.own_diff * face_grad(q)) - self.friction
        qn = q0 - h / 2 * work
        # Only the anisotropy relaxes, so the energy is not affected.
        qn[1] = qn[1] / (1 + self.damp)
        self.q_mid = qn
        self.mid = un, rn, self.tensor(qn, self.b_mid, self.chi)
        return self.flux_current(un, rn)

    def commit(self):
        """Conservative mean pressure, same shape, both pressures positive."""
        self.rho, self.u = self.new_rho, self.new_u
        end = 2 * self.q_mid - self.q
        mean = 2 * self.thermal / 3
        ratio = np.where(end[0] > 0, end[1] / np.where(end[0] > 0, end[0], 1), 0)
        safe = np.clip(ratio, -1.5 * (1 - FLOOR), 3 * (1 - FLOOR))
        self.q = np.stack([mean, mean * safe])
        return np.count_nonzero(safe != ratio)


class SixPlasma(base.Plasma):
    """Plasma with six-moment species. limiter: rate of the instabilities."""

    limiter = 0.0

    def step(self, h=1.0):
        super().step(h)
        fluids = [s for s in self.species if isinstance(s, Six)]
        if self.limiter:
            limit_anisotropy(
                fluids, self.light**2 * dot(self.b, self.b), self.limiter * h
            )
        for s in fluids:
            s.set_field(self.b)


def limit_anisotropy(fluids, tension, growth):
    """Relax D of all species to the firehose and mirror thresholds.

    tension is B^2 (4 pi absorbed). One factor for all species keeps every
    trace. It is found by bisection because the mirror criterion is nonlinear.
    """

    def unstable(factor):
        fire = -tension
        mirror = -tension / 2
        for s in fluids:
            par = s.q[0] + 2 / 3 * factor * s.q[1]
            perp = s.q[0] - factor * s.q[1] / 3
            fire = fire + par - perp
            mirror = mirror + perp * (perp / par - 1)
        return (fire > 0) | (mirror > 0)

    low, high = 0 * tension, 1 + 0 * tension
    active = unstable(high)
    for _ in range(40):
        middle = (low + high) / 2
        bad = unstable(middle)
        low, high = np.where(bad, low, middle), np.where(bad, middle, high)
    factor = np.where(active, 1 - (1 - low) * (1 - np.exp(-growth)), 1.0)
    for s in fluids:
        s.q[1] = factor * s.q[1]


def make(closure=0.0, fixed=None, limiter=0.0, passes=6, **kw):
    """base.make with six-moment fluids. fixed: value of chi, or None."""
    s = base.make({"five": 1}, passes=passes, **kw)
    s.species = [Six(a, s.b, closure, fixed) for a in s.species]
    s.__class__, s.limiter = SixPlasma, limiter
    return s


def set_anisotropy(s, ratio, which=(0, 1)):
    """Give the species p_par/p_perp = ratio at fixed mean pressure."""
    for j in which:
        a = s.species[j]
        skew = 3 * (ratio - 1) / (ratio + 2)
        if isinstance(a, Six):
            a.q[1] = skew * a.q[0]
            a.set_field(s.b)
        else:
            mean = trace(a.p) / 3
            a.p = isotropic(mean) + skew * mean * Six.shape(s.b)


def check_conservation():
    print("Oblique nonlinear waves, 200 steps, initial p_par/p_perp = 1.3")
    for passes in (4, 6):
        s = make(density=0.2, bump=0.005, passes=passes)
        set_anisotropy(s, 1.3)
        gauss0, energy0 = s.gauss(), s.total_energy()
        mass0 = np.array([np.sum(a.rho) for a in s.species])
        for _ in range(200):
            s.step()
        mass = max(abs(np.array([np.sum(a.rho) for a in s.species]) / mass0 - 1))
        gauss = np.max(abs(s.gauss() - gauss0)) / 3
        energy = abs(s.total_energy() / energy0 - 1)
        print(
            f"  {passes} passes: mass {mass:.0e}, Gauss {gauss:.0e}, energy {energy:.0e}"
        )
        assert max(mass, gauss, energy) < 1e-11


def check_order():
    print("Time refinement at fixed grid, strong field and mostly unmagnetized")
    for wc in (0.25, 0.01):
        time_order(wc)


def time_order(wc):
    results = []
    for steps in (16, 32, 64, 512):
        s = make(wp=0.5, wc=wc, light=2.0, density=0.2, bump=0.03)
        set_anisotropy(s, 1.3)
        for _ in range(steps):
            s.step(16 / steps)
        parts = [s.e, 2 * s.b]
        for a in s.species:
            scale = np.sqrt(np.mean(a.rho))
            parts += [a.rho / scale, scale * a.u, a.q]
        results.append(np.concatenate([x.ravel() for x in parts]))
    err = np.array([np.linalg.norm(x - results[-1]) for x in results[:-1]])
    orders = np.log2(err[:-1] / err[1:])
    chi = [np.min(a.chi) for a in s.species]
    print(
        f"  Omega_e = {wc}: orders {orders[0]:.2f} {orders[1]:.2f}, smallest chi "
        f"{chi[0]:.2f} (electrons), {chi[1]:.2f} (ions)"
    )
    assert np.all(orders > (1.8 if wc > 0.1 else 0.9))


def check_limits():
    print("Difference from the five- and ten-moment models, 100 steps")
    case = dict(density=0.2, bump=0.005)
    five, six = base.make({"five": 1}, passes=6, **case), make(fixed=0.0, **case)
    for _ in range(100):
        five.step(), six.step()
    near = np.max(abs(five.e - six.e)) / np.max(abs(five.e))
    print(f"  chi = 0 against five moments: E {near:.0e}")
    assert near < 1e-12
    # The gyrotropic model is the strong-field limit of ten moments.
    for wc in (0.3, 1.0, 3.0):
        case = dict(
            wp=1.0, wc=wc, light=3.0, drift=(0, 0, 0), bump=0.01, b_dir=(1, 0, 1)
        )
        ten, six = base.make({"ten": 1}, passes=6, **case), make(**case)
        for _ in range(100):
            ten.step(), six.step()
        a, c = ten.species[0], six.species[0]
        near = np.max(abs(a.p - c.p)) / np.max(
            abs(a.p - isotropic(np.mean(trace(a.p)) / 3))
        )
        print(f"  Omega_e = {wc:g}: electron pressure against ten moments {near:.3f}")
        assert near < 0.05


def check_compression():
    print("d ln P / d ln n of electrons compressed across B, t = 25")
    for fixed in (1.0, None):
        s = make(
            wp=1.0,
            wc=1.0,
            light=3.0,
            drift=(0, 0, 0),
            b_dir=(0, 0, 1),
            bump=0.02,
            fixed=fixed,
        )
        before = base.electron_modes(s)
        for _ in range(25):
            s.step()
        n, perp, par = base.electron_modes(s) - before
        print(
            f"  chi {'= 1    ' if fixed else 'computed'}: perpendicular "
            f"{perp / n:.2f}, parallel {par / n:.2f} (theory 2 and 1)"
        )
        assert np.allclose((perp / n, par / n), (2, 1), atol=0.05)


def alfven(kind, beta, steps=1200, limiter=0.0):
    """Alfven wave along x. beta = (p_par - p_perp)/B^2 summed over species."""
    n, light, wp, wc = 32, 5.0, 10.0, 2.0
    case = dict(n=n, wp=wp, wc=wc, light=light, drift=(0, 0, 0), b_dir=(1, 0, 0))
    b0 = wc / wp
    if kind == "six":
        s = make(sound=0.1, limiter=limiter, **case)
    else:
        s = base.make({kind: 1}, sound=0.1, passes=6, **case)
    x = 2 * np.pi * np.arange(n) / n
    # Ion anisotropy that gives the wanted tension.
    skew = beta * light**2 * b0**2
    mean = max(1.2 * abs(skew), 0.02)
    for j, a in enumerate(s.species):
        shift = skew if j else 0.0
        if kind == "six":
            a.q = np.stack([mean + 0 * a.rho, shift + 0 * a.rho])
        else:
            a.p = isotropic(mean + 0 * a.rho) + shift * Six.shape(s.b)
    s.b[1, :, 0] = 1e-4 * b0 * np.sin(x)
    for a in s.species:
        if kind == "six":
            a.set_field(s.b)
        else:
            a.p = isotropic(mean + 0 * a.rho) + (a is s.species[1]) * skew * Six.shape(
                s.b
            )
    wave, energy = [], s.total_energy()
    for _ in range(steps):
        s.step()
        wave.append(2 * np.mean((s.b[1, :, 0] + 1j * s.b[2, :, 0]) * np.exp(-1j * x)))
    return np.array(wave) / (1e-4 * b0), abs(s.total_energy() / energy - 1), s


def alfven_roots(beta, light=5.0, wp=10.0, wc=2.0, n=32):
    """Frequencies of the gyrotropic two-fluid model on the grid, k along B.

    The transfers between cells and nodes average with w = cos(k/2).
    """
    k, b0 = 2 * np.pi / n, wc / wp
    w, curl, slope = np.cos(k / 2), 2 * np.sin(k / 2), np.sin(k)
    # Variables a_y + i a_z of the electron and ion velocity, E and B.
    m = np.zeros((4, 4), complex)
    for j, (sign, mass) in enumerate([(-1, 1.0), (1, 100.0)]):
        a, skew = sign * wp / mass, j * beta * light**2 * b0**2
        m[j, j], m[j, 2], m[2, j] = -1j * a * b0, a * w, -a * mass * w
        m[j, 3] = -1j * slope * skew / (mass * b0) * w**2
    m[2, 3], m[3, 2] = -(light**2) * curl, curl
    step = np.linalg.solve(np.eye(4) - m / 2, np.eye(4) + m / 2)
    return 1j * np.log(np.linalg.eigvals(step))


def check_alfven():
    print("Alfven waves along B with ion anisotropy, slowest frequencies")
    print(
        "  (p_par-p_perp)/B^2: six-moment prototype, against two-fluid theory on the grid"
    )
    for beta in (-0.5, 0.0, 0.5, 0.9):
        wave, energy, _ = alfven("six", beta)
        slow = sorted(np.real(alfven_roots(beta)), key=abs)[:2]
        # Fit the two slow modes to the signal.
        t = np.arange(1, len(wave) + 1)

        def misfit(w, wave=wave, t=t):
            a = np.exp(-1j * np.outer(t, w))
            c = np.linalg.lstsq(a, wave, rcond=None)[0]
            return np.linalg.norm(a @ c - wave)

        best = min(
            (
                [f * slow[0], g * slow[1]]
                for f in np.linspace(0.9, 1.1, 41)
                for g in np.linspace(0.9, 1.1, 41)
            ),
            key=misfit,
        )
        rest = misfit(best) / np.linalg.norm(wave)
        text = ", ".join(f"{a:+.5f} ({a / b - 1:+.1%})" for a, b in zip(best, slow))
        print(f"  {beta:+.1f}: {text}, unexplained {rest:.1%}, energy {energy:.0e}")
        assert max(abs(np.array(best) / slow - 1)) < 0.01


def check_firehose():
    print("Firehose, (p_par - p_perp)/B^2 = 1.5, growth per step")
    theory = np.max(np.imag(alfven_roots(1.5)))
    for kind in ("six", "ten"):
        wave, _, _ = alfven(kind, 1.5, 601)
        size = np.log(abs(wave))
        rate = (size[600] - size[400]) / 200
        print(f"  {kind}: {rate:.5f}, gyrotropic two-fluid theory {theory:.5f}")
        if kind == "six":
            assert abs(rate / theory - 1) < 0.05
    wave, energy, s = alfven("six", 1.5, 1200, limiter=0.02)
    end = np.mean(s.species[1].q[1]) / (25 * 0.04)
    print(
        f"  six with limiter: largest wave {np.max(abs(wave)):.1f} times the "
        f"start, final anisotropy {end:.3f}, energy {energy:.0e}"
    )
    assert abs(end - 1) < 0.02 and energy < 1e-11


def check_model_growth():
    """Growth of drifting anisotropic plasma belongs to the gyrotropic model.

    The pressure follows b at once, also in waves faster than the gyration.
    """
    print("Uniform drift 0.3 with p_par = 3 p_perp, omega_pe*h = 10, largest growth")
    waves, average = list(lin.samples(3, 400)), lin.symbols
    for light in (10.0, 20.0):
        rates = np.zeros((2, 3))
        for k, flow, b in waves:
            along = b / np.linalg.norm(b)
            press = np.eye(3) + 1.2 * (np.outer(along, along) - np.eye(3) / 3)
            for i, u in enumerate((0 * flow, flow)):
                args = (u, b, 10.0, 6)
                lin.LIGHT, lin.symbols = light, average
                w, slope = average(k)
                ops = [lin.moment_operator(k, *args, skew=1.2)]
                # The models at the wavevector that the grid represents.
                lin.symbols = lambda q: (1.0, q)
                ops.append(lin.moment_operator(w * slope, *args, skew=1.2))
                ops.append(
                    species_operator(
                        w * slope, 1.0, [u, u], 0.2 * along, 10.0, 10, 0.1, light, press
                    )
                )
                rates[i] = np.maximum(rates[i], [grow(a) for a in ops])
        lin.LIGHT, lin.symbols = 10.0, average
        for name, row in zip(("at rest ", "drifting"), rates):
            print(
                f"  c = {light:g}, {name}: scheme {row[0]:.1e}, six-moment model "
                f"{row[1]:.1e}, ten-moment model {row[2]:.1e}"
            )
        assert rates[0, 0] < 1e-12 and rates[1, 0] < 1.2 * rates[1, 1]


def check_limiter():
    print("Limiter on uniform anisotropic states, B^2 = 1, instant relaxation")
    for name, skew in (("firehose", 2.0), ("mirror", -1.2), ("stable", 0.3)):
        s = make(wp=1.0, wc=0.2, light=5.0, drift=(0, 0, 0))
        for a in s.species:
            a.q = np.stack([1 + 0 * a.rho, skew + 0 * a.rho])
        tension = s.light**2 * dot(s.b, s.b)
        limit_anisotropy(s.species, tension, np.inf)
        sides = [np.array(a.sides)[:, 0, 0] for a in s.species]
        fire = sum(par - perp for par, perp in sides) / tension[0, 0]
        mirror = sum(perp * (perp / par - 1) for par, perp in sides)
        mirror = mirror / (tension[0, 0] / 2)
        print(f"  {name:8}: firehose {fire:.3f}, mirror {mirror:.3f}, threshold 1")
        assert max(fire, mirror) < 1 + 1e-9
        assert abs(s.species[0].q[0, 0, 0] - 1) < 1e-15


def check_drift():
    print("Cross-field drift, omega_pe*h = 10, 50% density variation, 1000 steps")
    case = dict(wp=10.0, wc=2.0, light=10.0, drift=(0, 0.3, 0), b_dir=(0, 0, 1))
    for ratio in (1.0, 1.5):
        s, level = make(density=0.5, noise=1e-6, **case), []
        set_anisotropy(s, ratio)
        for _ in range(1000):
            s.step()
            level.append(np.max(abs(s.e - np.mean(s.e, 1, keepdims=True))))
        change = max(level[-200:]) / max(level[:200])
        print(f"  p_par/p_perp = {ratio}: dE ratio {change:.2f}")
        assert change < 3


def rough(kind, limiter):
    done, worst, notes = 0, 0.0, np.zeros(3, int)
    for seed in range(8):
        rng = np.random.default_rng(seed)
        case = dict(sound=0.05, drift=(0.05, 0.1, 0), passes=6)
        six = kind == "six"
        s = make(limiter=limiter, **case) if six else base.make({kind: 1}, **case)
        n = s.e.shape[1]
        shape = 10 ** rng.uniform(-1, 1, (n, 1))
        heat = 10 ** rng.uniform(-2, 0, (n, 1))
        kick = 0.05 * rng.standard_normal((3, n, 1))
        # The transverse field changes sign, so b turns by large angles.
        s.b[1:] += 0.2 * rng.standard_normal((2, n, 1))
        for a in s.species:
            a.rho, a.u = a.rho * shape, a.u + kick
            mean = trace(a.p) / 3 * shape * heat
            skew = mean * rng.uniform(-1.2, 2.4, (n, 1))
            a.p = isotropic(mean) + skew * Six.shape(s.b) * (kind != "five")
            if six:
                a.q = np.stack([mean, skew])
        energy, gauss = s.total_energy(), s.gauss()
        try:
            for _ in range(100):
                s.step(min(1, 1 / max(a.rate() for a in s.species)))
            done += 1
        except base.PositivityError:
            continue
        change = np.max(abs(s.gauss() - gauss)) / 3
        worst = max(worst, abs(s.total_energy() / energy - 1), change)
        notes += [s.retries, s.borrowed, s.mixed]
    return done, worst, notes


def check_rough():
    print("Random rough states with anisotropy and field reversals, 100 steps")
    for kind, limiter in (("five", 0), ("ten", 0), ("six", 0), ("six", 0.1)):
        done, worst, notes = rough(kind, limiter)
        print(
            f"  {kind:4}, limiter {limiter}: {done}/8 finished, energy and Gauss error "
            f"{worst:.0e}, retries {notes[0]}, borrowed {notes[1]}, clipped {notes[2]}"
        )
        assert worst < 1e-12 and (done == 8 or kind != "six")


def check_sheet():
    print("Current sheet with field reversal through zero, 400 steps, no closure")
    n, wide, light, b0 = 64, 5.0, 5.0, 0.02
    x = np.arange(n) + 0.5
    by = b0 * (np.tanh((x - n / 4) / wide) - np.tanh((x - 3 * n / 4) / wide) - 1)
    current = to_cell((light**2 * (by - np.roll(by, 1)))[:, None])[:, 0]
    pressure = light**2 * (b0**2 - by**2) / 2 + 0.2 * light**2 * b0**2
    b = np.stack([0 * x, by, 0 * x])
    species = []
    for sign, mass in [(-1, 1.0), (1, 100.0)]:
        u = np.zeros((3, n))
        u[2] = 0.5 * sign * current
        gas = base.Fluid(sign / mass, mass + 0 * x, u, pressure / 2)
        species.append(Six(gas, b[..., None]))
    s = SixPlasma(species, np.zeros((3, n)), b, light, passes=6)
    flow = skew = 0.0
    for _ in range(400):
        s.step()
        flow = max(flow, max(np.max(abs(a.u[0])) for a in s.species))
        skew = max(skew, max(np.max(abs(a.q[1] / a.q[0])) for a in s.species))
    error = np.max(abs(s.b[1, :, 0] - by)) / b0
    print(
        f"  largest u_x / v_A {flow / (light * b0 / np.sqrt(101)):.3f}, "
        f"dB / B0 {error:.3f}, largest anisotropy {skew:.3f}"
    )
    assert error < 0.02


TESTS = {k[6:]: v for k, v in list(globals().items()) if k.startswith("check_")}

if __name__ == "__main__":
    if len(sys.argv) > 1:
        for test in sys.argv[1:]:
            TESTS[test]()
        sys.exit()
    run = [sys.executable, __file__]
    with ThreadPoolExecutor(os.cpu_count()) as pool:
        jobs = list(
            pool.map(
                lambda name: subprocess.run(
                    run + [name], stdout=-1, stderr=-2, text=True, check=False
                ),
                TESTS,
            )
        )
    for job in jobs:
        print(job.stdout, end="")
    failed = [name for name, job in zip(TESTS, jobs) if job.returncode]
    sys.exit(f"failed: {failed}" if failed else 0)
