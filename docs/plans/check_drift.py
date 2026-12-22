"""Linear longitudinal counterexample for the proposed FLEKS midpoint iteration.

Run with python3 check_drift.py (NumPy only). No FLEKS binary required.
Periodic 1D, h = dx = 1, uniform common drift, no background fields.
The perturbation variables for species s are sqrt(rho0_s) * (dn_s/n0_s, du_s).
Field variable is dE/sqrt(4*pi). Restrict to isentropic perturbations.
The signed frequencies w_s are sign(q_s)*omega_ps*h.
"""

import numpy as np


def operators(k, drift=0.3):
    flux = np.zeros((5, 5), complex)
    source = np.zeros_like(flux)
    gauss = np.zeros(5, complex)
    gauss[-1] = 2j * np.sin(k / 2)
    for j, w, sound in [(0, -1.0, 0.1), (2, 0.1, 0.01)]:
        flux[j : j + 2, j : j + 2] = (
            -1j * np.sin(k) * np.array([[drift, 1], [sound**2, drift]])
        )
        source[j + 1, 4] = w * np.cos(k / 2)
        # Linearized current contains n0*du + drift*dn at the new midpoint.
        source[4, j : j + 2] = -w * np.cos(k / 2) * np.array([drift, 1])
        gauss[j] = -w
    return flux, source, gauss


def check(k):
    h, s, gauss = operators(k)
    eye = np.eye(5)
    assert np.linalg.norm(gauss @ (h + s)) < 1.0e-13
    y = eye
    for _ in range(3):
        y = np.linalg.solve(eye - s / 2, eye + h @ y / 2)
    three = 2 * y - eye
    full = np.linalg.solve(eye - (s + h) / 2, eye + (s + h) / 2)
    # Strang composition with SSPRK3 transport and implicit midpoint sources.
    z = h / 2
    transport = eye + z + z @ z / 2 + z @ z @ z / 6
    split = transport @ np.linalg.solve(eye - s / 2, eye + s / 2) @ transport
    initial = eye[:, 1]  # electron velocity only, unit linear perturbation
    assert gauss @ initial == 0
    for name, g in [("three", three), ("converged", full), ("split", split)]:
        radius = np.max(np.abs(np.linalg.eigvals(g)))
        defect = np.linalg.norm(gauss @ g - gauss)
        field = abs((np.linalg.matrix_power(g, 2000) @ initial)[4])
        print(
            f"k*dx/pi={k / np.pi:.4f} {name:9} radius={radius:.12f} "
            f"Gauss defect={defect:.4e} |E_scaled(2000)|={field:.6g}"
        )
        if name == "converged":
            assert defect < 1.0e-12 and abs(radius - 1) < 1.0e-12
        elif name == "three" and k == np.pi / 2:
            assert radius > 1.002 and field > 100
        elif name == "split" and k == np.pi / 2:
            assert radius > 1.0001 and defect > 0.05


if __name__ == "__main__":
    for k in [np.pi / 16, np.pi / 8, np.pi / 4, np.pi / 2]:
        check(k)
