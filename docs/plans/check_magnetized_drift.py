"""Linear 3D drift tests for the FLEKS PIC-fluid plan (Sections 2.1, 2.6-2.9, 3.6).

Run with python3 check_magnetized_drift.py (NumPy only, under a minute).

Units: h = dx = 1 and 4*pi is absorbed into the fields and charge. Uniform
electron-ion plasma with common drift U, background B0 and E0 = -U x B0. The
perturbations are isentropic Fourier modes. State per species: fractional
density n and velocity u. Fields: E at nodes, B at cells. There is no Gauss
correction, limiter, entropy mode, particle noise or interface.
"""

import subprocess
import sys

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


def symmetric(v):
    """Symmetric 3x3 matrix from xx, yy, zz, xy, xz, yz."""
    return np.array([[v[0], v[3], v[4]], [v[3], v[1], v[5]], [v[4], v[5], v[2]]])


def components(p):
    return np.array([p[0, 0], p[1, 1], p[2, 2], p[0, 1], p[0, 2], p[1, 2]])


def columns(f, n):
    return np.array([f(e) for e in np.eye(n)]).T


def moment_blocks(k, drift, b0, wp, moments=5, sound=SOUND, closure=0.0, skew=0.0):
    """Linear blocks of each species for the scheme of Sections 2.6 and 2.7.

    State: (n, u, p), (n, u, p, p_par - p_perp) or (n, u, P) with pressure
    divided by background density. skew is (p_par - p_perp)/p of the background
    for six moments.
    Returns transport, local source, response to E, response to B and current.
    """
    w, grad = symbols(k)
    div, x = 1j * w * grad, 1j * w * grad @ drift
    b0 = 0.2 * b0 / np.linalg.norm(b0)
    size, along = moments, b0 / np.linalg.norm(b0)
    blocks = []
    for sign, mass in [(-1.0, 1.0), (1.0, MASS_RATIO)]:
        a, p0 = sign * wp / mass, sound**2 / (5 / 3) / mass
        move = -x * np.eye(size, dtype=complex)
        move[0, 1:4] = -div
        local = np.zeros((size, size), complex)
        spin = -a * cross(b0)
        local[1:4, 1:4] = spin
        if moments < 10:
            move[1:4, 4] = -div
            move[4, 1:4] = -5 / 3 * p0 * div
            if moments == 6:
                # (bb - I/3) . div, for the force and the strain along b.
                along_b = along * (along @ div) - div / 3
                move[1:4, 5] = -along_b
                move[4, 1:4] -= 2 / 3 * skew * p0 * along_b
                move[5, 1:4] = -p0 * (5 / 3 * skew * div + (3 + skew) * along_b)
                local[5, 5] = -closure
        else:

            def strain(u):
                q = p0 * np.outer(div, u)
                return components(-(p0 * np.eye(3) * (div @ u) + q + q.T))

            def turn(v):
                p = symmetric(v)
                deviator = p - np.trace(p) / 3 * np.eye(3)
                return components(spin @ p + p @ spin.T - closure * deviator)

            move[1:4, 4:] = columns(lambda v: -symmetric(v) @ div, 6)
            move[4:, 1:4] = columns(strain, 3)
            local[4:, 4:] = columns(turn, 6)
        # Magnetic rotation of an isotropic background pressure vanishes.
        to_e, to_b = np.zeros((2, size, 3), complex)
        to_e[1:4] = a * w * np.eye(3)
        to_b[1:4] = a * w * w * cross(drift)
        if skew:
            # The background anisotropy follows the direction of the new field.
            tilt = (np.eye(3) - np.outer(along, along)) / np.linalg.norm(b0)
            bend = (along @ div) * tilt + np.outer(along, div @ tilt)
            to_b[1:4] -= skew * p0 * w * w * bend
        current = np.zeros((3, size), complex)
        current[:, 0] = a * mass * w * drift
        current[:, 1:4] = a * mass * w * np.eye(3)
        blocks.append((move, local, to_e, to_b, current))
    return blocks, 1j * cross(grad)


def add_diffusion(blocks, k, drift, b0, wp, sound, switch, shared=True):
    """Fluid-only dissipation of Section 2.9 added to the blocks of each species.

    Around each node, a cell exchanges with the mean of the opposite side. For
    mass, the part between the side means is a nodal flux that carries current.
    The rest is neutral: both species follow the ion density. shared = False
    gives every species its own mass diffusivity. Also returns the coefficient
    of the neutral part and the charge-diffusion work per E0.
    """
    grad = symbols(k)[1]
    mean = np.cos(k / 2) ** 2
    pair = 2 * (1 - np.cos(k) * mean[[1, 0, 0]] * mean[[2, 2, 1]])
    e0 = -np.cross(drift, 0.2 * b0 / np.linalg.norm(b0))
    plasma = sound * np.sqrt(2 / (1 + MASS_RATIO))
    n = len(blocks[0][0])
    out, work = [], []
    for j, (sign, mass) in enumerate([(-1.0, 1.0), (1.0, MASS_RATIO)]):
        move, local, to_e, to_b, current = blocks[j]
        move, current = move.copy(), current.copy()
        own = switch * (abs(drift) + sound / np.sqrt(mass)) / 2
        common = switch * (abs(drift) + plasma) / 2 if shared else own
        flux = -1j * common * grad
        move[0, 0] -= np.sum(common * grad**2)
        for q in range(1, n):
            move[q, q] -= np.sum(own * pair)
        current[:, 0] += sign * wp * flux
        neutral = -np.sum(common * (pair - grad**2))
        if j == 1:
            move[0, 0] += neutral
        out.append((move, local, to_e, to_b, current))
        work.append(symbols(k)[0] * sign * wp * e0 @ flux)
    return out, neutral, work


def moment_operator(*args, **kw):
    """Semidiscrete operator with both species, E and B."""
    blocks, curl = moment_blocks(*args, **kw)
    n = len(blocks[0][0])
    a = np.zeros((2 * n + 6, 2 * n + 6), complex)
    e, b = slice(2 * n, 2 * n + 3), slice(2 * n + 3, 2 * n + 6)
    for j, (move, local, to_e, to_b, current) in enumerate(blocks):
        s = slice(j * n, j * n + n)
        a[s, s], a[s, e], a[s, b], a[e, s] = move + local, to_e, to_b, -current
    a[e, b], a[b, e] = LIGHT**2 * curl, -curl
    return a


def moment_step(
    k,
    drift,
    b0,
    wp,
    sweeps=0,
    theta=0.5,
    implicit_b=True,
    lagged=False,
    switch=0.0,
    shared=True,
    **kw,
):
    """One step of the common scheme. sweeps = 0 solves transport exactly.

    The midpoint fluid state is affine in the unknown E^{n+theta} and is kept as
    a (known, response) pair. implicit_b = False uses B^n in the force. lagged
    takes the pressure force from an explicit half step of the pressure. switch
    is the strength of the dissipation, 1 being the full upwind value.
    """
    blocks, curl = moment_blocks(k, drift, b0, wp, **kw)
    n = len(blocks[0][0])
    sound = kw.get("sound", SOUND)
    blocks, neutral, work = add_diffusion(
        blocks, k, drift, b0, wp, sound, switch, shared
    )
    eye, one = np.eye(2 * n + 6, dtype=complex), np.eye(n)
    e, b = eye[2 * n : 2 * n + 3], eye[2 * n + 3 :]
    source, matrix, fluid = 0, 0, [None, None]
    # Ions first, because the neutral exchange of the electrons follows them.
    for j in (1, 0):
        move, local, to_e, to_b, current = blocks[j]
        old = eye[j * n : j * n + n]
        known = old + to_b @ b / 2
        response = to_e / 2 - implicit_b * to_b @ curl / 4
        if j == 0:
            known[0] += neutral * fluid[1][2][0] / 2
            response[0] += neutral * fluid[1][3][0] / 2
        if lagged:
            force, rest = np.zeros((2, n, n), complex)
            force[1:4, 4:], rest[4:, 4:] = move[1:4, 4:], local[4:, 4:]
            slope = np.zeros((n, n), complex)
            slope[4:] = move[4:]
            half = np.linalg.solve(one - rest / 2, old + slope @ old / 2)
            known, move = known + force @ half / 2, move - force
        inverse = np.linalg.inv(one - local / 2 - (sweeps == 0) * move / 2)
        y0, y1 = (
            (old, 0 * response) if sweeps else (inverse @ known, inverse @ response)
        )
        for _ in range(sweeps):
            y0 = inverse @ (known + move @ y0 / 2)
            y1 = inverse @ (response + move @ y1 / 2)
        source, matrix = source + current @ y0, matrix + current @ y1
        fluid[j] = old, move, y0, y1
    left = np.eye(3) + (theta * LIGHT) ** 2 * curl @ curl + theta * matrix
    mid = np.linalg.solve(left, e + theta * (LIGHT**2 * curl @ b - source))
    new = []
    states = [y0 + y1 @ mid for _, _, y0, y1 in fluid]
    # Heat from the charge-diffusion current, shared equally by the species.
    heat = sum(c * y[0] for c, y in zip(work, states)) / 2
    for j, ((old, move, _, _), y) in enumerate(zip(fluid, states)):
        state, exact = 2 * y - old, old + move @ y
        if j == 0:
            exact[0] += neutral * states[1][0]
        gain = heat / (1.0, MASS_RATIO)[j]
        # Density and internal energy come from the conservative update.
        state[0] = exact[0]
        if n < 10:
            state[4] = exact[4] + 2 / 3 * gain
        else:
            total = exact[4:7].sum(0) + 2 * gain
            state[4:7] += (total - state[4:7].sum(0)) / 3
        new.append(state)
    return np.vstack(new + [(mid - (1 - theta) * e) / theta, b - curl @ mid])


def pass_step(k, drift, b0, wp, passes, switch=0.0, **kw):
    """One step with the pass solver of Section 2.10.

    Each pass takes transport and the change of B from the last pass, and
    solves E together with the local response of the velocity to E.
    """
    blocks, curl = moment_blocks(k, drift, b0, wp, **kw)
    n = len(blocks[0][0])
    sound = kw.get("sound", SOUND)
    blocks, neutral, work = add_diffusion(blocks, k, drift, b0, wp, sound, switch)
    eye, one = np.eye(2 * n + 6, dtype=complex), np.eye(n)
    e, b = eye[2 * n : 2 * n + 3], eye[2 * n + 3 :]
    olds = [eye[j * n : j * n + n] for j in range(2)]
    invs = [np.linalg.inv(one - block[1] / 2) for block in blocks]
    left = np.eye(3) + LIGHT**2 / 4 * curl @ curl
    for (_, _, to_e, _, current), inv in zip(blocks, invs):
        left = left + current @ inv @ to_e / 4
    states, mid = olds, e
    for _ in range(passes):
        known, source = [], 0
        for j, (move, _, _, to_b, current) in enumerate(blocks):
            rhs = olds[j] + move @ states[j] / 2 + to_b @ (b - curl @ mid / 2) / 2
            if j == 0:
                rhs[0] += neutral * states[1][0] / 2
            known.append(invs[j] @ rhs)
            source = source + current @ known[j]
        mid = np.linalg.solve(left, e + (LIGHT**2 * curl @ b - source) / 2)
        states = [
            y + inv @ block[2] @ mid / 2 for y, inv, block in zip(known, invs, blocks)
        ]
    heat = sum(c * y[0] for c, y in zip(work, states)) / 2
    new = []
    for j, (old, y) in enumerate(zip(olds, states)):
        state, exact = 2 * y - old, old + blocks[j][0] @ y
        gain = heat / (1.0, MASS_RATIO)[j]
        state[0] = exact[0] + (neutral * states[1][0] if j == 0 else 0)
        if n < 10:
            state[4] = exact[4] + 2 / 3 * gain
        else:
            total = exact[4:7].sum(0) + 2 * gain
            state[4:7] += (total - state[4:7].sum(0)) / 3
        new.append(state)
    return np.vstack(new + [2 * mid - e, b - curl @ mid])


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


def check_node_flux():
    """Section 2.9 identities for a nodal mass flux on a periodic 3D grid."""
    rng, n = np.random.default_rng(3), 6
    corners = [(i, j, k) for i in (0, 1) for j in (0, 1) for k in (0, 1)]
    flux = rng.standard_normal((3, n, n, n))
    old, new = rng.standard_normal((2, 3, n, n, n))
    axes = (0, 1, 2)

    # Cell c touches node c + corner; q is its share of the nodal divergence.
    def share(corner):
        sign = 2 * np.array(corner) - 1
        at_cell = np.roll(flux, [-c for c in corner], (1, 2, 3))
        return np.einsum("d,dxyz->xyz", sign / 4, at_cell)

    shares = [share(c) for c in corners]

    def spread(field):
        """Sum over the nodes of a cell of the pair flux of a field."""
        out = 0
        for c, q in zip(corners, shares):
            mean = mixed = 0
            for c2, q2 in zip(corners, shares):
                shift = [b - a for a, b in zip(c, c2)]
                near, q_near = (np.roll(f, shift, axes) for f in (field, q2))
                mean, mixed = mean + near / 8, mixed + near * q_near / 8
            out = out + (q * field + q * mean - mixed) / 2
        return out

    divergence = sum(shares)
    constant = np.max(abs(spread(np.ones((n, n, n))) - divergence))
    speed = [(a + b) / 2 for a, b in zip(old, new)]
    momentum = np.array([spread(v) for v in speed])
    total = np.max(abs(momentum.sum((1, 2, 3))))
    # Advective form does no net work.
    work = sum(np.sum(v * (m - v * divergence / 2)) for v, m in zip(speed, momentum))
    print(
        f"\nNodal pair flux in 3D: constant {constant:.0e}, "
        f"conservation {total:.0e}, work {abs(work):.0e}"
    )
    assert max(constant, total, abs(work)) < 1e-11


def check_moment_scheme(moments):
    print(f"\n{moments}-moment one-solve scheme, max spectral radius - 1")
    worst = 0.0
    for k, u, b in samples(3, 50):
        exact = midpoint(moment_operator(k, u, b, 10.0, moments=moments))
        step = moment_step(k, u, b, 10.0, moments=moments)
        worst = max(worst, np.max(abs(step - exact)))
    print(f"  difference from midpoint of the full operator: {worst:.0e}")
    assert worst < 1e-11
    cases = {
        "transport solved": {},
        "solved, 5x sound speed": dict(sound=5 * SOUND),
        "4 joint sweeps": dict(sweeps=4),
        "6 joint sweeps": dict(sweeps=6),
        "8 joint sweeps": dict(sweeps=8),
        "10 joint sweeps": dict(sweeps=10),
        "B^n in the force": dict(implicit_b=False),
        "pressure lagged": dict(lagged=True),
        "theta = 0.51": dict(theta=0.51),
        "dissipation solved": dict(switch=1.0),
        "10% dissipation solved": dict(switch=0.1),
        "dissipation, 10 sweeps": dict(switch=1.0, sweeps=10),
        "separate mass diffusion": dict(switch=1.0, shared=False),
    }
    if moments > 5:
        cases["solved, closure 0.2"] = dict(closure=0.2)
    if moments == 6:
        # These grow in the model itself, see check_six_moments.py.
        cases["p_par = 3 p_perp"] = dict(skew=1.2)
        cases["p_perp = 3 p_par"] = dict(skew=-6 / 7)
    for name, kw in cases.items():
        row = [
            max(
                radius(moment_step(k, u, b, wp, moments=moments, **kw))
                for k, u, b in samples(dim, 150)
            )
            - 1
            for dim in [1, 2, 3]
            for wp in [1.0, 10.0, 100.0]
        ]
        print(f"  {name:22}", " ".join(f"{g:8.1e}" for g in row))
        if "solved" in name:
            assert max(row) < 1e-9
        elif name == "10 joint sweeps":
            assert max(row) < 1e-7
        elif "shared" in kw or "implicit_b" in kw or "theta" in kw:
            assert max(row) > 1e-5
        elif moments == 10 and "lagged" in kw:
            assert max(row) > 1e-5
    print("  pass solver: transport sweep and local field solve in turn")
    runs = [(n, 0, {}) for n in (2, 3, 4, 6, 8)] + [(4, 1, {}), (6, 1, {})]
    if moments == 6:
        runs += [(6, 0, dict(skew=1.2)), (6, 0, dict(skew=-6 / 7))]
    for passes, switch, kw in runs:
        row = [
            max(
                radius(pass_step(k, u, b, wp, passes, switch, moments=moments, **kw))
                for k, u, b in samples(dim, 150)
            )
            - 1
            for dim in [1, 2, 3]
            for wp in [1.0, 10.0, 100.0]
        ]
        name = f"{passes} passes" + (", dissipation" if switch else "")
        name += f", skew {kw['skew']:.1f}" if kw else ""
        print(f"  {name:22}", " ".join(f"{g:8.1e}" for g in row))
    print("  columns: 1D, 2D, 3D, each at omega_pe*h = 1, 10, 100")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        check_moment_scheme(int(sys.argv[1]))
        sys.exit()
    # The moment models run beside the other checks.
    jobs = [
        subprocess.Popen([sys.executable, __file__, n], stdout=-1, stderr=-2, text=True)
        for n in ("5", "6", "10")
    ]
    check_equivalence()
    check_midpoint()
    check_staggered()
    check_node_flux()
    for job in jobs:
        print(job.communicate()[0], end="")
    sys.exit(any(job.returncode for job in jobs))
