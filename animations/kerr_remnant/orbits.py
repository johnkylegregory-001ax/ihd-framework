"""Spherical photon orbits of a spinning black hole (Teo 2003), for the picture of the remnant.  G = c = M = 1.

For each radius between the two equatorial light rings there is one orbit of light at constant radius.  It is
integrated in Mino time and returned sampled evenly in the time of a distant observer.

Run with:  uv run python orbits.py     (writes orbits.npz)
"""

from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

A = 0.68
HERE = Path(__file__).parent


def constants(r):
    phi = -(r**3 - 3 * r**2 + A * A * r + A * A) / (A * (r - 1))
    q = -(r**3) * (r**3 - 6 * r**2 + 9 * r - 4 * A * A) / (A * A * (r - 1) ** 2)
    return phi, q


def orbit(r, turns=7, n=2400):
    phi_c, q = constants(r)
    delta = r * r - 2 * r + A * A
    p = r * r + A * A - A * phi_c
    if q < 1e-9:                                                       # equatorial circle
        dphi = A * p / delta - A + phi_c
        dt = (r * r + A * A) * p / delta + A * (phi_c - A)
        t = np.linspace(0, turns * 2 * np.pi * abs(dt / dphi), n)
        return t, np.full(n, np.pi / 2), dphi / dt * t

    def rhs(tau, y):                                                   # y = theta, p_theta, phi, t
        th, pth = y[0], y[1]
        s, c = np.sin(th), np.cos(th)
        dtheta_pot = 2 * c * s * (phi_c**2 / s**2 - A * A) + 2 * c**3 * phi_c**2 / s**3
        return [pth, 0.5 * dtheta_pot, A * p / delta - A + phi_c / s**2, (r * r + A * A) * p / delta + A * (phi_c - A * s * s)]

    period = 2 * np.pi / np.sqrt(max(q, 1e-9))                         # rough latitudinal period in Mino time
    sol = solve_ivp(rhs, (0, turns * period * 1.6), [np.pi / 2, np.sqrt(q), 0.0, 0.0], method="DOP853", rtol=1e-10, atol=1e-12, dense_output=True)
    tt = np.linspace(0, sol.y[3][-1], n)
    tau = np.interp(tt, sol.y[3], sol.t)
    y = sol.sol(tau)
    return tt, y[0], y[2]


if __name__ == "__main__":
    rp = 1 + np.sqrt(1 - A * A)
    r_pro = 2 * (1 + np.cos(2 / 3 * np.arccos(-A)))
    r_ret = 2 * (1 + np.cos(2 / 3 * np.arccos(A)))
    r_polar = brentq(lambda r: constants(r)[0], r_pro + 1e-6, r_ret - 1e-6)
    radii = [r_pro, 0.5 * (r_pro + r_polar), r_polar, 0.5 * (r_polar + r_ret), r_ret]
    out = {"a": A, "r_plus": rp, "omega_h": A / (2 * rp), "radii": np.array(radii)}
    for k, r in enumerate(radii):
        t, th, ph = orbit(r)
        out[f"t{k}"], out[f"theta{k}"], out[f"phi{k}"] = t, th, ph
        print(f"r = {r:.4f}: Phi = {constants(r)[0]:+.4f}, Q = {constants(r)[1]:.4f}; latitude reaches {np.degrees(np.arcsin(np.abs(np.cos(th)).max())):.1f} deg;"
              f" mean angular rate d phi / dt = {ph[-1] / t[-1]:+.4f}")
    print(f"horizon r+ = {rp:.4f}, Omega_H = {A / (2 * rp):.4f}; light rings at {r_pro:.4f} (with the spin) and {r_ret:.4f} (against); polar orbit at {r_polar:.4f}")
    np.savez(HERE / "orbits.npz", **out)
