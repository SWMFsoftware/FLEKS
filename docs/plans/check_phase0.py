"""Phase 0A physics checks of the moment schemes (Section 6 of the PIC-fluid plan).

Run with python3 check_phase0.py [test ...] (NumPy only, under a minute).
Linear tests use check_magnetized_drift, nonlinear ones check_moment_solvers.
Units as there: h = dx = 1 unless noted and 4*pi is absorbed.
"""

import sys

import check_magnetized_drift as lin
import numpy as np
from check_moment_solvers import GAMMA

LIGHT, MASS = lin.LIGHT, lin.MASS_RATIO


def species_operator(wave, w, flows, b0, wp, moments, sound, light, press):
    """Two species with their own drift. w = 1 and light = c give the continuum.

    press is the background pressure tensor per density of an electron, in
    units of the isotropic one.
    """
    n = 5 if moments == 5 else 10
    a = np.zeros((2 * n + 6, 2 * n + 6), complex)
    e, b = slice(2 * n, 2 * n + 3), slice(2 * n + 3, 2 * n + 6)
    for j, (sign, mass) in enumerate([(-1.0, 1.0), (1.0, MASS)]):
        qom, flow = sign * wp / mass, flows[j]
        p0 = sound**2 / GAMMA / mass * press
        div, s = 1j * wave, slice(j * n, j * n + n)
        block = -(div @ flow) * np.eye(n, dtype=complex)
        spin = -qom * lin.cross(b0)
        block[0, 1:4] = -div
        block[1:4, 1:4] += spin
        to_b = np.zeros((n, 3), complex)
        to_b[1:4] = qom * lin.cross(flow)
        if moments == 5:
            block[1:4, 4], block[4, 1:4] = -div, -GAMMA * p0[0, 0] * div
        else:

            def strain(u, p0=p0):
                q = np.outer(p0 @ div, u)
                return lin.components(-(p0 * (div @ u) + q + q.T))

            def turn(v, spin=spin):
                p = lin.symmetric(v)
                return lin.components(spin @ p + p @ spin.T)

            def twist(field, qom=qom, p0=p0):
                q = -qom * lin.cross(field) @ p0
                return lin.components(q + q.T)

            block[1:4, 4:] = lin.columns(lambda v: -lin.symmetric(v) @ div, 6)
            block[4:, 1:4] = lin.columns(strain, 3)
            block[4:, 4:] += lin.columns(turn, 6)
            to_b[4:] = lin.columns(twist, 3)
        a[s, s], a[s, b] = block, to_b
        a[s, e][1:4] = qom * np.eye(3)
        # w^2 is the weight of the nodal current after rescaling (Section 3.6).
        a[e, s][:, 0] = -sign * wp * w * w * flow
        a[e, s][:, 1:4] = -sign * wp * w * w * np.eye(3)
    curl = 1j * lin.cross(wave)
    a[e, b], a[b, e] = (light / w) ** 2 * curl, -curl
    return a


def discrete(k, flows, b0, wp, moments, sound, press):
    """Operator of the scheme, through the equivalence of Section 3.6."""
    w, grad = lin.symbols(k)
    return species_operator(w * grad, w, flows, b0, wp, moments, sound, LIGHT, press)


def grow(a):
    return np.max(np.linalg.eigvals(a).real)


def background(rng, relative=0.0):
    b0 = rng.standard_normal(3)
    b0 *= 0.2 / np.linalg.norm(b0)
    flow = rng.standard_normal(3)
    flow *= 0.3 / np.linalg.norm(flow)
    along = relative * b0 / np.linalg.norm(b0)
    return [flow + along, flow], b0


def check_streaming():
    """Growth of the scheme must not exceed that of the fluid model.

    Below c_s,e the model has only the long-wave mode of a net current
    (|K| about 0.002 here). The grid maps its shortest waves to small K too,
    but with a vanishing current weight w^2, so they stay stable.
    """
    print("Electron-ion streaming along B, largest growth rate over 400 waves")
    print("                                       scheme   fluid model")
    for moments in (5, 10):
        for relative in (0.02, 0.05, 0.3):
            rng, best = np.random.default_rng(1), np.zeros(2)
            for i in range(400):
                flows, b0 = background(rng, relative)
                # Half of the waves are well resolved.
                k = rng.uniform(-1, 1, 3) * (3.1 if i % 2 else 0.3)
                args = (flows, b0, 1.0, moments, 0.1)
                w, grad = lin.symbols(k)
                model = species_operator(w * grad, 1.0, *args, LIGHT, np.eye(3))
                best = np.maximum(
                    best, [grow(discrete(k, *args, np.eye(3))), grow(model)]
                )
            print(
                f"  {moments:2} moments, drift {relative / 0.1:.1f} c_s,e: "
                f"        {best[0]:.1e}  {best[1]:.1e}"
            )
            assert best[0] < 1.2 * best[1]


def modes(a, h=None):
    """Oscillation frequencies of an operator, or of its midpoint step."""
    if h is None:
        return np.sort(abs(np.linalg.eigvals(a).imag))
    return np.sort(abs(np.angle(np.linalg.eigvals(lin.midpoint(h * a))))) / h


def check_phase():
    """Low-frequency phase speeds at 26 cells per wavelength."""
    print("Phase-speed error of resolved branches, 26 cells per wavelength")
    # Omega_i = 0.002, v_A/c_s,i sets magnetized waves; h resolves each mode.
    k0, worst = 2 * np.pi / 26, 0.0
    for moments in (5, 10):
        for angle in (0, 45, 80):
            t = np.radians(angle)
            b0 = 0.2 * np.array([np.cos(t), np.sin(t), 0])
            k = np.array([k0, 0, 0])
            rest = [np.zeros(3)] * 2
            args = (rest, b0, 1.0, moments, 0.1)
            exact = modes(species_operator(k, 1.0, *args, LIGHT, np.eye(3)))
            step = modes(discrete(k, *args, np.eye(3)), 1.0)
            # Branches with 1e-4 < omega*h < 0.35 are resolved in time.
            # Branches with 1e-4 < omega*h < 0.35 are resolved in time. Slow
            # ones are differences of faster rates, so Omega_i is the floor.
            low = (exact > 1e-4) & (exact < 0.35)
            scale = np.maximum(exact[low], 0.2 / MASS)
            error = np.max(abs(step[low] - exact[low]) / scale)
            names = sorted({f"{x:.4f}" for x in exact[low]})
            print(f"  {moments:2} moments, {angle:2} deg: {error:.3f} at {names}")
            worst = max(worst, error)
    assert worst < 0.02


def check_anisotropy():
    """Ten-moment scheme against its own continuum limit and firehose theory."""
    print("Ten moments, anisotropic background at rest, k along B")
    # Units with v_A^2 = B^2 c^2 / rho and p_par - p_perp of both species.
    rng = np.random.default_rng(2)
    for ratio in (0.7, 1.2, 1.5, 3.0):
        scheme = model = 0.0
        for i in range(400):
            _, b0 = background(rng)
            b = b0 / np.linalg.norm(b0)
            press = np.eye(3) + (ratio - 1) * np.outer(b, b)
            k = rng.uniform(-1, 1, 3) * (3.1 if i % 2 else 0.3)
            args = ([np.zeros(3)] * 2, b0, 1.0, 10, 0.1)
            w, grad = lin.symbols(k)
            scheme = max(scheme, grow(discrete(k, *args, press)))
            model = max(
                model, grow(species_operator(w * grad, 1.0, *args, LIGHT, press))
            )
        print(
            f"  p_par/p_perp {ratio}: scheme {scheme:.1e}, ten-moment model {model:.1e}"
        )
        assert scheme < 1.2 * model + 1e-10
    print("  firehose: threshold of beta_par - beta_perp at long wavelength, theory 2")
    k, grown = np.array([0.001, 0, 0]), []
    for excess in (1.8, 1.95, 2.05, 2.2):
        # B^2 c^2 = 0.04 * 100; both species carry the same pressures.
        field = 0.02
        b0 = np.array([field, 0, 0])
        jump = excess * (field * LIGHT) ** 2 / 2 / 2
        p0 = 0.1**2 / GAMMA
        press = np.eye(3) + np.diag([jump / p0, 0, 0])
        a = discrete(k, [np.zeros(3)] * 2, b0, 1.0, 10, 0.1, press)
        grown.append(grow(a))
        print(f"    {excess}: growth rate {grown[-1]:.1e}")
    assert max(grown[:2]) < 0.02 * grown[-1]


def check_options():
    """#UPWINDE and #UPWINDB dissipation around the fluid step.

    The damping of all of E in the grid frame changes div(E) and feeds the
    negative-energy waves of a drifting fluid. FLEKS damps only the part with a
    curl in fluid cells.
    """
    print("Fluid step with field upwinding, spectral radius - 1")
    for moments in (5, 10):
        for name, up_e, up_b, curl_only in [
            ("all of E", 1, 0, False),
            ("curl of E", 1, 0, True),
            ("B", 0, 1, True),
            ("curl of E and B", 1, 1, True),
        ]:
            for limit in (1.0, 0.3):
                worst = 0.0
                for k, u, b0 in lin.samples(3, 100):
                    for wp in (1.0, 10.0, 100.0):
                        rate = limit * upwind_rate(k, u)
                        rates = up_e * rate, up_b * rate
                        g = upwind_step(k, u, b0, wp, moments, *rates, curl_only)
                        worst = max(worst, lin.radius(g) - 1)
                print(
                    f"  {moments:2} moments, upwind {name}, strength {limit}: {worst:.1e}"
                )
                assert (worst > 1e-3) == (name == "all of E")


def check_upwind_b():
    """The curl type of #UPWINDB with the old or the new B, five moments."""
    print("Upwind diffusion of the old or the new B, spectral radius - 1")
    print("   u/c  c h/dx   old B    new B")
    for flow in (0.003, 0.03, 0.1, 0.3):
        for light in (0.5, 1.0, 2.0, 5.0, 10.0):
            worst = [0.0, 0.0]
            for k, u, b0 in lin.samples(3, 100):
                u = u * min(flow * light / lin.SPEED, 1.0)
                for wp in (0.01, 1.0, 10.0, 100.0):
                    for i in range(2):
                        g = upwind_step(
                            k, u, b0, wp, 5, 0, upwind_rate(k, u), light=light, old_b=i == 0
                        )
                        worst[i] = max(worst[i], lin.radius(g) - 1)
            print(f"  {flow:5} {light:5} {worst[0]:9.1e} {worst[1]:8.1e}")
            assert worst[1] < {0.003: 1e-9, 0.03: 1e-5, 0.1: 2e-4, 0.3: 3e-3}[flow]


def upwind_rate(k, drift):
    """Damping per step of the upwind diffusion without a limiter."""
    return np.sum(abs(drift) * 4 * np.sin(k / 2) ** 2) / 2


def upwind_step(
    k, drift, b0, wp, moments, damp_e, damp_b, curl_only=False, light=LIGHT, old_b=False
):
    """lin.moment_step without dissipation, with damped E solve and B update."""
    blocks, curl = lin.moment_blocks(k, drift, b0, wp, moments=moments)
    n = len(blocks[0][0])
    eye, one = np.eye(2 * n + 6, dtype=complex), np.eye(n)
    e, b = eye[2 * n : 2 * n + 3], eye[2 * n + 3 :]
    part = np.eye(3)
    grad = lin.symbols(k)[1]
    if curl_only and grad @ grad > 1e-12:
        part = part - np.outer(grad, grad) / (grad @ grad)
    left, right, parts = np.eye(3) + damp_e / 2 * part, e, []
    left = left + light**2 / 4 * curl @ curl
    right = right + light**2 * curl @ b / 2
    for j, (move, local, to_e, to_b, current) in enumerate(blocks):
        old = eye[j * n : j * n + n]
        inverse = np.linalg.inv(one - (local + move) / 2)
        y0 = inverse @ (old + to_b @ b / 2)
        y1 = inverse @ (to_e / 2 - to_b @ curl / 4)
        left, right = left + current @ y1 / 2, right - current @ y0 / 2
        parts.append((old, y0, y1))
    mid = np.linalg.solve(left, right)
    new = [2 * (y0 + y1 @ mid) - old for old, y0, y1 in parts]
    new_b = b - curl @ mid
    new_b = new_b - damp_b * (b if old_b else new_b)
    return np.vstack(new + [2 * mid - e, new_b])


TESTS = {k[6:]: v for k, v in list(globals().items()) if k.startswith("check_")}

if __name__ == "__main__":
    for name in sys.argv[1:] or TESTS:
        TESTS[name]()
