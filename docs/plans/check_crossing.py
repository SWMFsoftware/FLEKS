"""Particle exchange across fixed PIC-fluid interfaces in 1D3V (Phase 3).

Run with python3 check_crossing.py [test ...]. Needs NumPy only.

Cells a <= i < b are PIC, the others hold five- or ten-moment fluids. Units,
grid and field solve are those of check_moment_solvers.py. One step:

1.  The PIC cells give their moments to the fluid arrays, so that the fluid
    fluxes next to the interface have neighbors. These cells carry no current.
2.  One field solve for the particles and the fluid cells.
3.  The original mover pushes the particles. Those that leave PIC are absorbed
    by the fluid cell at the interface.
4.  Mass flux of a species through the interface: the nodal current of this
    species in Ampere's law. So the charge of the fluid itself is exact. The
    mass of the particles that enter PIC follows from it, and their velocities
    are drawn from the half-space flux of the fluid. They are whole particles.
    The weights of the particles next to the interface hold the remainder until
    it is paid.
5.  The fluid gains and loses exactly the momentum and energy of the particles
    that cross, in place of its own flux.
6.  The existing correction of Gauss's law shifts the particles.
"""

import math
import os
import sys
from multiprocessing import Pool

for name in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(name, "1")  # the cases run in parallel

import numpy as np

import check_moment_solvers as base
from check_interface import Charge, solve, weights
from check_moment_solvers import Fluid, Particles, dot, left, right, to_node, trace

RHO_THETA = 0.51  # time weight of the charge, as in FLEKS
CLAMP = 0.1  # largest shift of a particle in cells, as in FLEKS


def halton(index, bases=(2, 3, 5, 7)):
    """Evenly spread points in the unit cube, one column per index."""
    out = np.zeros((len(bases), index.size))
    for row, b in enumerate(bases):
        k, f = index.copy(), 1.0
        while np.any(k):
            f /= b
            out[row] += f * (k % b)
            k //= b
    return out


def inverse_normal(q):
    grid = np.linspace(-6, 6, 4001)
    table = np.array([0.5 * math.erfc(-g / 2**0.5) for g in grid])
    return np.interp(q, table, grid)


class Side:
    """One interface. sign = +1 if PIC is on the right of the node."""

    def __init__(self, node, cell, inner, sign):
        self.node, self.cell, self.inner, self.sign = node, cell, inner, sign


class Mixed(base.Plasma):
    def __init__(self, pairs, e, b, light, region, ppc, passes=6, seed=1, upwind=0.3):
        super().__init__([], e, b, light, passes=passes)
        self.pairs = pairs  # (Fluid, Particles) of each species
        self.a, self.end = region
        self.n = self.e.shape[1]
        self.mask = np.zeros((self.n, 1), bool)
        self.mask[self.a : self.end] = True
        self.sides = []
        if 0 < self.end - self.a < self.n:
            self.sides = [
                Side(self.a, self.a - 1, self.a, 1),
                Side(self.end % self.n, self.end % self.n, self.end - 1, -1),
            ]
        self.weight = [np.sum(p.mass) / max(p.x.size, 1) for _, p in pairs]
        self.index = np.full((len(pairs), 2), seed * 1000)
        self.limit = 3.0  # largest inflow against a fast flow, over the supply
        self.left_over = self.shift = self.clamped = 0.0
        self.fluid_error = 0.0  # change of div(E) - fluid charge in a step
        self.upwind = upwind  # 0 centered, 1 upwind
        self.owed = np.zeros((len(pairs), 2))  # mass that the weights hold
        self.old = self.pic_charge()

    # ------------------------------------------------------------- diagnostics
    def totals(self):
        """Mass of each species, momentum of matter, energy of all."""
        keep = ~self.mask
        mass, mom, energy = [], 0.0, 0.0
        for f, p in self.pairs:
            mass.append(np.sum(f.rho * keep) + np.sum(p.mass))
            mom = mom + np.sum(f.rho * f.u * keep, axis=(1, 2)) + p.v @ p.mass
            energy += np.sum(f.energy * keep) + np.sum(p.energy)
        field = np.sum(self.e**2) + self.light**2 * np.sum(self.b**2)
        return np.array(mass), mom, energy + field / 2

    def pic_charge(self):
        out = np.zeros(self.n)
        for _, p in self.pairs:
            i, j, w = self.centers(p.x)
            q = p.qom * p.mass
            out += np.bincount(i, q * (1 - w), self.n) + np.bincount(j, q * w, self.n)
        return out

    def centers(self, x):
        lo = np.floor(x - 0.5)
        i = lo.astype(int) % self.n
        return i, (i + 1) % self.n, x - 0.5 - lo

    def gauss_error(self, new=None):
        """div(E) - charge at the time of E. The last cells are the fluid's."""
        new = self.pic_charge() if new is None else new
        charge = RHO_THETA * new + (1 - RHO_THETA) * self.old
        for f, _ in self.pairs:
            charge = charge + (f.qom * f.rho * ~self.mask)[:, 0]
        return (right(self.e[0]) - self.e[0])[:, 0] - charge

    def fluid_gauss(self):
        """div(E) - charge of the fluid, in the fluid cells."""
        charge = sum(f.qom * f.rho for f, _ in self.pairs)
        return (right(self.e[0]) - self.e[0] - charge)[~self.mask]

    # -------------------------------------------------------------------- step
    def fill_moments(self):
        """Moments of the particles of each PIC cell, for the fluid stencils."""
        for f, p in self.pairs:
            i = np.floor(p.x).astype(int) % self.n
            rho = np.bincount(i, p.mass, self.n)
            safe = np.where(rho > 0, rho, 1)
            u = np.stack([np.bincount(i, p.mass * c, self.n) for c in p.v]) / safe
            c = p.v - u[:, i]
            m = self.mask
            f.rho = np.where(m, rho[:, None], f.rho)
            f.u = np.where(m, u[..., None], f.u)
            t = np.zeros((3, 3, self.n, 1))
            for r in range(3):
                for s in range(3):
                    t[r, s, :, 0] = np.bincount(i, p.mass * c[r] * c[s], self.n)
            if f.moments == 5:
                t = base.isotropic(trace(t) / 3)
            f.p = np.where(m, t, f.p)

    def smooth(self, fluids):
        """Dissipation in the first fluid cells next to PIC.

        Centered differences do not see a zigzag from cell to cell, which the
        flow through the interface feeds. Its strength follows the mean flow in
        these cells, so there is none at rest, where it would only turn the
        noise of the particles into heat.
        """
        diff = np.zeros((self.n, 1))
        for side in self.sides:
            cells = [(side.cell - side.sign * i) % self.n for i in range(5)]
            nodes = [(side.node - side.sign * i) % self.n for i in range(1, 5)]
            flow = max(
                abs(np.sum(f.rho[cells] * f.u[0][cells]) / np.sum(f.rho[cells]))
                for f in fluids
            )
            diff[nodes] = self.upwind * flow / 2
        for f in fluids:
            f.mass_diff = f.own_diff = diff

    def step(self, h=1.0):
        keep = ~self.mask
        if self.sides:
            self.fill_moments()
        fluids = [f for f, _ in self.pairs]
        kinetic = [p for _, p in self.pairs]
        self.fluids = fluids
        before = self.fluid_gauss()
        self.smooth(fluids)
        for s in fluids + kinetic:
            s.prepare(to_node(self.b), h)
        n, size = self.n, 3 * self.n
        basis = np.eye(size).reshape(3, n, size)
        t = h / 2
        matrix = basis + (t * self.light) ** 2 * base.curl_b(base.curl_e(basis))
        for s in fluids:
            matrix = matrix + t * s.qom * to_node(
                keep * s.guess[..., :1] * s.local(basis)
            )
        for s in kinetic:
            matrix = matrix + t * s.matrix.reshape(3, n, size)
        inverse = np.linalg.inv(matrix.reshape(size, size))
        known = self.light**2 * base.curl_b(self.b)
        known = known - sum(s.current(0 * self.e, None, 1.0) for s in kinetic)
        states = [(s.u, s.rho, s.p) for s in fluids]
        e = self.e
        for _ in range(self.passes):
            db = to_node(-h / 2 * base.curl_e(e))
            lagged = 0.0
            for s, y in zip(fluids, states):
                s.lagged(db, y)
                part = s.qom * to_node(keep * s.flux[0])
                part[0] += s.qom * s.flux[1]
                lagged = lagged + part
            e = inverse @ (self.e + t * (known - lagged)).ravel()
            e = e.reshape(self.e.shape)
            done = [s.complete(e) for s in fluids]
            states = [state for state, _ in done]
        for k, (f, p) in enumerate(self.pairs):
            f.mid = done[k][1]
        # Heat from the charge that diffuses along E, shared as the pressure.
        work = base.to_cell(sum(f.qom * f.mid[4] for f in fluids) * e[0])
        total = sum(trace(f.p) for f in fluids)
        for k, (f, p) in enumerate(self.pairs):
            self.advance(k, f, p, e, h, work * trace(f.p) / total)
        self.e = 2 * e - self.e
        self.b = self.b - h * base.curl_e(e)
        change = np.abs(self.fluid_gauss() - before)
        self.fluid_error = max(self.fluid_error, change.max(initial=0))
        self.correct()

    def advance(self, k, f, p, e, h, work):
        keep = ~self.mask
        u, r, q, m, md, slow = f.mid
        # Fluxes of the fluid through node i, between the cells i - 1 and i.
        flow = to_node(m[0]) + md
        mass = flow
        mean = to_node(u)
        push = mass * mean + to_node(q[0]) - f.viscosity * base.face_grad(u)
        end = 2 * u - f.u
        lo, hi, w0, w1 = p.i, p.j, p.w0, p.w1
        old_v = p.v
        p.accept(e, None)
        if self.sides:
            # Mass flux in Ampere's law: the fluid cells and the particles.
            along = p.mass * (old_v[0] + p.v[0]) / 2
            nodal = np.bincount(lo, along * w0, self.n)
            nodal = nodal + np.bincount(hi, along * w1, self.n)
            mass = to_node(keep * m[0]) + md + nodal[:, None]
        rho1 = f.rho - h * (right(mass) - mass)
        gain = [np.zeros((self.n, 1)), np.zeros((3, self.n, 1)), np.zeros((self.n, 1))]
        for number, side in enumerate(self.sides):
            impulse, heat = self.exchange(
                k, number, side, f, p, mass[side.node, 0], end, 2 * q - f.p, h
            )
            push[:, side.node] = 0
            gain[1][:, side.cell, 0] += impulse
            gain[2][side.cell, 0] += heat
        # Momentum: the electromagnetic impulse and the fluxes.
        kick = 2 * (u - f.u) + h * slow / f.guess
        mom1 = f.rho * f.u + r * kick - h * (right(push) - push) + gain[1]
        safe = np.where(keep & (rho1 > 0), rho1, 1)
        if np.min(np.where(keep, rho1, 1)) <= 0:
            raise base.PositivityError
        u1 = mom1 / safe
        # Energy flux. The kinetic part needs the new velocity, except at the
        # interface, where the particles give the flux.
        flux = to_node(trace(q) / 2 * u[0])
        flux = flux + (dot(left(u), q[0]) + dot(left(q[0]), u)) / 2
        flux = flux + flow * (dot(f.u, left(f.u)) + dot(u1, left(u1))) / 4
        flux = flux - f.viscosity * base.face_grad(dot(u, u) / 2)
        flux = flux - f.own_diff * base.face_grad(trace(q) / 2)
        for side in self.sides:
            flux[side.node] = 0
        energy = f.energy + h * (f.qom * dot(m, base.to_cell(e)) + work)
        energy = energy - h * (right(flux) - flux) + gain[2]
        thermal = energy - rho1 * dot(u1, u1) / 2
        if np.min(np.where(keep, thermal, 1)) <= 0:
            raise base.PositivityError
        f.new_rho = np.where(keep, rho1, f.rho)
        f.new_u = np.where(keep, u1, f.u)
        f.new_p = np.where(keep, 2 * q - f.p, f.p)
        f.thermal = np.where(keep, thermal, trace(f.p) / 2)
        f.commit()

    def exchange(self, k, number, side, f, p, rate, end, tensor, h):
        """Absorb and inject particles at one interface.

        rate: mass flux in +x through the node. Returns the momentum and energy
        that the fluid cell gains.
        """
        mid = (self.a + self.end) / 2
        d = (p.x - mid + self.n / 2) % self.n - self.n / 2
        half = (self.end - self.a) / 2
        out = d < -half if side.sign > 0 else d >= half
        impulse = p.v[:, out] @ p.mass[out]
        heat = np.sum(p.energy[out])
        # The correction averages the charge of the particles over two half
        # steps. Charge that crosses has to count fully, as it does in the fluid.
        self.old[side.inner] += p.qom * side.sign * rate * h
        inflow = side.sign * rate * h + np.sum(p.mass[out])
        p.x, p.v, p.mass = p.x[~out], p.v[:, ~out], p.mass[~out]

        u = end[:, side.cell, 0]
        t = tensor[..., side.cell, 0] / f.rho[side.cell, 0]
        th = np.sqrt(max(t[0, 0], 1e-12 * trace(tensor)[side.cell, 0]))
        s = side.sign * u[0] / th
        # Flux of a drifting normal distribution through the node.
        full = np.exp(-s * s / 2) / math.sqrt(2 * math.pi)
        full += s * 0.5 * math.erfc(-s / 2**0.5)

        w = self.weight[k]
        supply = f.rho[side.cell, 0] * th * full * h
        # In a flow out of PIC far above the thermal speed nearly nothing comes
        # back, and the noise of the particles that leave must not return as a
        # hot tail. Then the weights take it for good.
        most = min(inflow, self.limit * supply) if s < -3 else inflow
        # Whole particles only. What is missing goes to the weights and is taken
        # back later, so that on average all mass crosses with its own energy.
        self.owed[k, number] += most
        count = max(int(round(self.owed[k, number] / w)), 0)
        self.owed[k, number] -= count * w
        rest = inflow - count * w
        if rest != 0:
            # Change the weights in the cell at the interface.
            near = np.floor(p.x).astype(int) % self.n == side.inner
            change = rest / np.sum(p.mass[near])
            impulse = impulse - change * (p.v[:, near] @ p.mass[near])
            heat -= change * np.sum(p.energy[near])
            p.mass = np.where(near, (1 + change) * p.mass, p.mass)
        if count < 1:
            return impulse, heat
        index = self.index[k, number] + np.arange(count)
        self.index[k, number] += count
        z = halton(index)
        grid = np.linspace(max(0, s - 6), max(s, 0) + 6, 2001)
        density = grid * np.exp(-((grid - s) ** 2) / 2)
        table = np.concatenate([[0], np.cumsum(density[1:] + density[:-1])])
        vn = side.sign * th * np.interp(z[0], table / table[-1], grid)
        # The tangential velocities depend on the normal one through P_nt.
        slope = t[0, 1:] / th**2
        tang = t[1:, 1:] - th**2 * np.outer(slope, slope)
        val, vec = np.linalg.eigh(tang)
        root = vec * np.sqrt(np.maximum(val, 0))
        vt = u[1:, None] + slope[:, None] * (vn - u[0])
        vt = vt + root @ inverse_normal(z[2:])
        v = np.concatenate([vn[None], vt])
        x = (side.node + h * vn * z[1]) % self.n
        m = np.full(count, w)
        p.x = np.concatenate([p.x, x])
        p.v = np.concatenate([p.v, v], 1)
        p.mass = np.concatenate([p.mass, m])
        return impulse - v @ m, heat - np.sum(m * dot(v, v)) / 2

    def correct(self):
        """The existing correction of FLEKS: shift particles by -/+ grad(phi)."""
        if not sum(p.x.size for _, p in self.pairs):
            return
        error = self.gauss_error()
        lo = np.arange(self.n)
        hi = (lo + 1) % self.n
        for _ in range(3):
            a = np.zeros((self.n, self.n))
            for _, p in self.pairs:
                i, _, _ = self.centers(p.x)
                s = np.bincount(i, abs(p.qom) * p.mass, self.n)
                a[lo, lo] += s
                a[hi, hi] += s
                a[lo, hi] -= s
                a[hi, lo] -= s
            # The potential is only defined where particles reach.
            good = np.diag(a) > 0
            part = a[np.ix_(good, good)]
            part += np.max(part) / good.sum()  # fixes the free constant
            phi = np.zeros(self.n)
            phi[good] = np.linalg.solve(part, error[good]) / RHO_THETA
            for _, p in self.pairs:
                i, j, _ = self.centers(p.x)
                step = np.sign(p.qom) * (phi[j] - phi[i])
                top = np.abs(step).max(initial=0)
                self.shift = max(self.shift, top)
                self.clamped += np.mean(np.abs(step) > CLAMP)
                x = p.x + np.clip(step, -CLAMP, CLAMP)
                if self.sides:
                    x = np.clip(x, self.a + 1e-9, self.end - 1e-9)
                p.x = x % self.n
            new = self.pic_charge()
            error = self.gauss_error(new)
        self.left_over = max(self.left_over, np.sqrt(np.mean(error**2)))
        self.old = new


def make(
    region,
    n=32,
    moments=5,
    wp=3.0,
    wc=0.6,
    light=5.0,
    drift=(0, 0, 0),
    b_dir=(1, 0, 1),
    ratio=25.0,
    temperature=0.1,
    ppc=100,
    seed=1,
    **kw,
):
    """Neutral plasma. temperature: thermal speed of the electrons, dx = h = 1."""
    rng = np.random.default_rng(seed)
    b0 = wc / wp * np.array(b_dir, float) / np.linalg.norm(b_dir)
    drift = np.array(drift, float)
    a, end = region
    pairs = []
    one = np.ones(n)
    cells = np.arange(a, end)
    x = np.repeat(cells, ppc) + np.tile((np.arange(ppc) + 0.5) / ppc, cells.size)
    for sign, mass in [(-1, 1.0), (1, ratio)]:
        th = temperature / np.sqrt(mass)
        u = np.repeat(drift[:, None], n, 1)
        rho = mass * one
        v = th * rng.standard_normal((3, x.size)) + drift[:, None]
        w = np.full(x.size, mass / ppc)
        qom = sign * wp / mass
        pairs.append(
            (
                Fluid(qom, rho, u, temperature**2 * one, moments),
                Particles(qom, x.copy(), v, w, n),
            )
        )
    e = np.repeat(-np.cross(drift, b0)[:, None], n, 1)
    return Mixed(pairs, e, np.repeat(b0[:, None], n, 1), light, region, ppc, **kw)


# ------------------------------------------------------- corners and patches
def check_geometry():
    """One exchange in 2D: an L-shaped patch and a small one, random flows.

    The mass flux through a face is the mean of the nodal currents at its ends.
    Then the charge of every fluid cell follows div(E) exactly, also at corners,
    and the net error of each patch is zero, so that shifting its particles can
    remove the rest.
    """
    print("Exchange around corners in 2D, two patches, random velocities")
    print("  largest step   fluid cells   net of a patch   PIC before    after")
    shape, ppc, h = (18, 14), 64, 1.0
    mask = np.zeros(shape, bool)
    mask[3:12, 3:6] = mask[3:6, 3:11] = mask[13:16, 9:12] = True
    label = np.where(mask, 1, 0)
    label[13:16, 9:12] = 2
    keep = ~mask
    for size in (0.1, 0.3, 0.5):
        rng = np.random.default_rng(5)
        c = Charge(mask, ppc, rng, "pic")
        old = c.net()
        leak = c.net() - (c.rho[1] - c.rho[0]).ravel()
        div = np.zeros(shape)
        for s, sign in enumerate((-1, 1)):
            x, q = c.x[s], np.broadcast_to(c.q[s], c.x[s].shape[1:]).copy()
            v = size * rng.uniform(-1, 1, x.shape)
            # Nodal current: the mean of the fluid cells and the particles.
            flow = size * rng.uniform(-0.3, 0.3, (2,) + shape) * keep
            node = sum(np.roll(flow, (a, b), (1, 2)) for a in (0, 1) for b in (0, 1))
            node = node / 4
            index, w, _, _ = weights(x, shape)
            for d in (0, 1):
                for r in range(4):
                    node[d] += np.bincount(
                        index[r], q * v[d] * w[r], mask.size
                    ).reshape(shape)
            # Face i of a cell is its lower one. It joins two nodes.
            face = [(node[d] + np.roll(node[d], -1, 1 - d)) / 2 for d in (0, 1)]
            loss = sum(np.roll(face[d], -1, d) - face[d] for d in (0, 1))
            div -= sign * h * loss
            c.rho[s] = c.rho[s] - h * loss * keep
            x = x + h * v
            cell = [np.floor(x[d]).astype(int) % shape[d] for d in (0, 1)]
            before = np.floor(c.x[s]).astype(int)
            home = label[before[0], before[1]]
            out = keep[cell[0], cell[1]]
            new_x, new_q = [x[:, ~out]], [q[~out]]
            for patch in (1, 2):
                # Mass that enters each face, including diagonal steps, which
                # count for the face that is closest.
                gone = np.sum(q[out & (home == patch)])
                faces = []
                for d in (0, 1):
                    for up in (0, 1):
                        inner = np.argwhere(
                            (label == patch) & np.roll(keep, 1 - 2 * up, d)
                        )
                        for i in inner:
                            j = i.copy()
                            j[d] = (j[d] + up) % shape[d]
                            faces.append((d, up, i, (1 - 2 * up) * face[d][tuple(j)]))
                share = gone / len(faces)
                for d, up, i, rate in faces:
                    mass = h * rate + share
                    m = 8
                    pos = i[:, None] + rng.random((2, m))
                    depth = 0.5 * size * rng.random(m)
                    pos[d] = i[d] + (1 - depth if up else depth)
                    new_x.append(pos)
                    new_q.append(np.full(m, mass / m))
            c.x[s], c.q[s] = np.concatenate(new_x, 1), np.concatenate(new_q)
        target = old + div.ravel()
        error = (target - c.net()).reshape(shape)
        now = c.net() - (c.rho[1] - c.rho[0]).ravel()
        fluid = np.abs(error + (now - leak).reshape(shape))[keep].max()
        near = np.zeros(shape, int)
        for a in (-1, 0, 1):
            for b in (-1, 0, 1):
                near = np.maximum(near, np.roll(label, (a, b), (0, 1)))
        net = max(abs(error[near == p].sum()) for p in (1, 2))
        first = np.sqrt(np.mean(error**2))
        for _ in range(6):
            a = c.matrix()
            phi, _, _ = solve(a, (target - c.net()))
            c.move(phi)
        last = np.sqrt(np.mean((target - c.net()) ** 2))
        print(
            f"  {size:12.1f}   {fluid:11.0e}   {net:14.0e}   {first:10.1e} {last:8.0e}"
        )
        assert fluid < 1e-13 and net < 1e-12


# --------------------------------------------------------- long runs in 1D
PIC, MIXED = (0, 32), (10, 22)
WORKERS = max(1, min(9, (os.cpu_count() or 2) - 2))


def stretch(s, ratio, b_dir):
    """Make the pressure anisotropic: P_perp = ratio * P_par, same trace."""
    b = np.array(b_dir, float) / np.linalg.norm(b_dir)
    par = 3 / (1 + 2 * ratio)
    perp = ratio * par
    shape = perp * np.eye(3) + (par - perp) * np.outer(b, b)
    for f, p in s.pairs:
        f.p = f.p[0, 0] * shape[:, :, None, None]
        mean = p.v.mean(1, keepdims=True)
        c = p.v - mean
        p.v = mean + perp**0.5 * c + (par**0.5 - perp**0.5) * b[:, None] * (b @ c)


def run(case):
    """Averages over the last quarter, or None if a fluid cell fails."""
    name, steps, ratio, kw = case
    s = make(**kw)
    if ratio != 1:
        stretch(s, ratio, kw.get("b_dir", (1, 0, 1)))
    b = np.array(kw.get("b_dir", (1, 0, 1)), float)
    b /= np.linalg.norm(b)
    count = [p.x.size for _, p in s.pairs]
    start = s.totals()
    keep, inside = ~s.mask, max(s.end - s.a, 1)
    inertia = [np.mean(f.rho) for f, _ in s.pairs]
    heat = kw.get("temperature", 0.1) ** 2
    mean = profile = 0.0
    try:
        for it in range(steps):
            s.step()
            if it < steps - steps // 4:
                continue
            row = []
            for f, p in s.pairs:
                mass = np.sum(p.mass)
                u = p.v @ p.mass / mass
                c = p.v - u[:, None]
                row += [mass, np.sum(p.mass * dot(c, c)) / 3 / mass]
                row += [np.sum(p.mass * (b @ c) ** 2) / mass, u[0], u[1]]
                mass = np.sum(f.rho * keep) + 1e-300
                par = np.einsum("i,ijkl,j->kl", b, f.p, b)
                row += [mass, np.sum(trace(f.p) * keep) / 3 / mass]
                row += [np.sum(par * keep) / mass]
                row += list(np.sum(f.rho * f.u * keep, (1, 2))[:2] / mass)
            mean = mean + np.array(row) / (steps // 4)
            dens = [f.rho[:, 0] / i for (f, _), i in zip(s.pairs, inertia)]
            profile = profile + np.array(dens) / (steps // 4)
    except base.PositivityError:
        return None
    # Species, PIC or fluid, (density, T, T_par, u_x, u_y).
    mean = mean.reshape(2, 2, 5)
    for k in (0, 1):
        mean[k, 0, 0] /= inside * inertia[k]
        mean[k, 1, 0] /= max(np.sum(keep), 1) * inertia[k]
        mean[k, :, 1:3] *= inertia[k] / heat
    zigzag = 0.0
    signs = (-1.0) ** np.arange(6)
    for side in s.sides:
        cells = [(side.cell - side.sign * i) % s.n for i in range(6)]
        zigzag = max(zigzag, np.max(np.abs(profile[:, cells] @ signs)) / 6)
    end = s.totals()
    return {
        "mean": mean,
        "mass": np.max(np.abs(end[0] / start[0] - 1)),
        "energy": abs(end[2] / start[2] - 1),
        "zigzag": zigzag,
        "left": s.left_over,
        "fluid": s.fluid_error,
        "clamp": s.clamped / steps,
        "count": [p.x.size / c for (_, p), c in zip(s.pairs, count)],
        "spread": max(np.std(p.mass) / np.mean(p.mass) for _, p in s.pairs),
    }


def table(title, cases, seeds=1):
    """Run (name, steps, anisotropy, options) in parallel, print, check."""
    print(title)
    print(
        "                              n_e    T_e          T_i          T_e,par"
        "      u_x,e         zigzag  count      mass energy"
    )
    jobs = []
    for name, steps, ratio, kw in cases:
        jobs += [(name, steps, ratio, dict(kw, seed=i + 1)) for i in range(seeds)]
    with Pool(WORKERS) as pool:
        done = pool.map(run, jobs, chunksize=1)
    out = {}
    for number, (name, _, _, kw) in enumerate(cases):
        part = done[number * seeds : (number + 1) * seeds]
        assert all(part), f"{name}: a fluid cell fails"
        mean = np.mean([r["mean"] for r in part], 0)
        most = {
            k: np.max([r[k] for r in part])
            for k in ("mass", "energy", "zigzag", "left", "fluid", "clamp", "spread")
        }
        count = np.mean([r["count"] for r in part], 0)
        mixed = kw["region"] != PIC

        def pair(k, q, digits=3):
            text = f"{mean[k, 0, q]:.{digits}f}"
            return text + (f"/{mean[k, 1, q]:.{digits}f}" if mixed else "      ")

        print(
            f"  {name:26s} {mean[0, 0, 0]:.3f}  {pair(0, 1)}  {pair(1, 1)}  "
            f"{pair(0, 2)}  {pair(0, 3)}  {most['zigzag']:.3f}   "
            f"{count[0]:.2f} {count[1]:.2f}  {most['mass']:.0e} {most['energy']:.0e}"
        )
        assert most["mass"] < 1e-13 and most["energy"] < 1e-11, name
        if mixed:
            assert most["zigzag"] < 0.03 and most["left"] < 1e-4, name
            # Without the flux of Ampere's law this is 1e-2.
            assert most["fluid"] < 1e-12, (name, most["fluid"])
            assert most["clamp"] < 1e-2 and most["spread"] < 0.1, name
            assert np.all(np.abs(count - 1) < 0.1), name
        out[name] = mean
    return out


def compare(options, steps, ratio=1, moments=(5, 10)):
    """Cases with full PIC and with fluids of five and ten moments."""
    cases = []
    for name, kw in options.items():
        cases.append((f"{name}, PIC", steps, ratio, dict(kw, region=PIC)))
        for m in moments:
            options = dict(kw, region=MIXED, moments=m)
            cases.append((f"{name}, {m}", steps, ratio, options))
    return cases


def close(out, name, limit, moments=(5, 10)):
    """The PIC cells agree with full PIC, and the fluid keeps its state."""
    full = out[f"{name}, PIC"]
    for m in moments:
        mean = out[f"{name}, {m}"]
        assert abs(mean[0, 0, 0] - 1) < limit, (name, m)
        assert np.all(np.abs(mean[:, 0, 1] / full[:, 0, 1] - 1) < limit), (name, m)


def check_rest():
    cases = {
        "omega_pe h = 1": {"wp": 1.0, "wc": 1e-4},
        "omega_pe h = 3": {},
        "omega_pe h = 10": {"wp": 10.0, "wc": 2.0},
    }
    out = table("Plasma at rest, 1500 steps, PIC/fluid", compare(cases, 1500))
    for name in cases:
        close(out, name, 0.05)


def check_drift():
    cases = {
        "drift across B": {"drift": (0, 0.03, 0), "b_dir": (0, 0, 1)},
        "omega_ce h = 2": {"wc": 2.0, "b_dir": (0, 0, 1)},
    }
    out = table("Motion along the interface, 1500 steps", compare(cases, 1500))
    for name in cases:
        close(out, name, 0.05)
    for m in (5, 10):
        speed = out[f"drift across B, {m}"][:, :, 4]
        assert np.all(np.abs(speed / 0.03 - 1) < 0.05)


def check_flow():
    """Flow through both interfaces. The cold plasma has v_te = 0.1."""
    hot = {"wp": 0.5, "wc": 0.1, "temperature": 0.3, "b_dir": (1, 0, 0)}
    cases = {
        f"v_te = 0.3, U = {u}": dict(hot, drift=(u, 0, 0)) for u in (0.03, 0.1, 0.3)
    }
    cold = "v_te = 0.1, U = 0.03"
    cases[cold] = {"b_dir": (1, 0, 0), "drift": (0.03, 0, 0)}
    out = table("Flow through the interfaces, 1500 steps", compare(cases, 1500))
    for name in cases:
        close(out, name, 0.12 if name == cold else 0.08)
        for m in (5, 10):
            speed = out[f"{name}, {m}"][:, :, 3] / float(name.split()[-1])
            assert np.all(np.abs(speed - 1) < 0.06), (name, m)


def check_tensor():
    """Large gyration orbits, and P_perp = 2 P_par in an oblique field."""
    orbit = {"wp": 1.0, "wc": 0.15, "temperature": 0.3, "b_dir": (0, 0, 1)}
    out = table("Gyration radius of 2 cells", compare({"orbit": orbit}, 1500))
    close(out, "orbit", 0.05)
    oblique = {"oblique": {"wp": 1.0, "wc": 0.3, "temperature": 0.2}}
    out = table("P_perp = 2 P_par", compare(oblique, 500, 2, (10,)), seeds=2)
    close(out, "oblique", 0.05, (10,))


def check_long():
    """Slow exchange of energy, driven by the noise of the particles."""
    cases = [("PIC", 5000, 1, {"region": PIC})]
    cases += [("5 moments", 5000, 1, {"region": MIXED})]
    cases += [("10 moments", 5000, 1, {"region": MIXED, "moments": 10})]
    out = table("At rest, 5000 steps, 3 seeds", cases, seeds=3)
    for name in ("5 moments", "10 moments"):
        assert abs(out[name][0, 0, 0] - 1) < 0.03
        assert np.all(np.abs(out[name][:, 0, 1] / out["PIC"][:, 0, 1] - 1) < 0.08)


TESTS = {
    "geometry": check_geometry,
    "rest": check_rest,
    "drift": check_drift,
    "flow": check_flow,
    "tensor": check_tensor,
    "long": check_long,
}

if __name__ == "__main__":
    for test in sys.argv[1:] or TESTS:
        TESTS[test]()
        print(flush=True)
