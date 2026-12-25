"""What the potential barrier of a spinning black hole does to a wave coming from inside.

l = m = 2, units M = 1, real frequency omega.  Uses the Teukolsky solutions of kerr_response.py.
In terms of Sasaki-Nakamura horizon amplitudes (ingoing e^{-ikr*}, outgoing e^{+ikr*},
k = omega - m Omega_H), the solution that is purely outgoing at infinity is
    X_up = -Q X_in + P X_out      at the horizon,
so a wave leaving the film stack upward is sent back down with amplitude ratio R_bh = -Q/P.

At zero spin |R_bh|^2 is the reflected energy fraction.  With spin it is not: the
Sasaki-Nakamura ingoing and outgoing amplitudes carry different energy per unit amplitude.
Energy fractions are computed from the Teukolsky fluxes in kerr_greybody.py, which also
measures the conversion factor.  This module supplies the amplitude ratio and its phase.

Run with:  uv run python kerr_barrier.py
"""

import json
from pathlib import Path

import numpy as np

import kerr_response as kr
from film_stack import geometric, stack_reflectivity

HERE = Path(__file__).parent


def inner_reflection(a, omega, guess):
    """R_bh at real omega, and the angular constant for continuation."""
    sep = kr.separation(a, omega, guess)
    lam = sep + a * a * omega * omega - 2.0 * a * kr.M_AZ * omega
    p, q = kr.wronskians(a, omega, lam, np.pi / 2.0 if omega > 0 else -np.pi / 2.0)
    c_in, c_out, norm = kr.sn_horizon_constants(a, omega, lam)
    rp, rm, d = kr.horizon(a)
    k = omega - kr.M_AZ * a / (2.0 * rp)
    x = 1e-9
    n_in = x ** (2.0 - 1j * ((rp * rp + a * a) * omega - a * kr.M_AZ) / d) / (
        (x * (x + d)) ** 2 * np.exp(-1j * k * kr.tortoise(rp + x, a)))
    return -(c_in / c_out) * (q / norm) / (p / n_in), sep, lam


def scan(a, omegas):
    """R_bh along a grid, continuing the angular constant outward from the mode frequency."""
    w_ref, a_ref, _ = kr._MODE(a=a)
    order = np.argsort(np.abs(omegas - w_ref.real))
    res, seps = {}, {}
    for i in order:
        near = min(seps, key=lambda j: abs(omegas[j] - omegas[i])) if seps else None
        guess = a_ref if near is None else seps[near]
        res[i], seps[i], _ = inner_reflection(a, float(omegas[i]), guess)
    return np.array([res[i] for i in range(len(omegas))])


if __name__ == "__main__":
    out = {}
    print("1. Zero spin against the Zerilli and Regge-Wheeler barrier")
    r0, _, _ = inner_reflection(0.0, 0.37367, kr._MODE(a=0.0)[1])
    print(f"   |R_bh| = {abs(r0):.5f} (echo_transfer.py: 0.72900);  1 - |R_bh|^2 = {1 - abs(r0) ** 2:.6f} (Rev 14.7: 0.468594)")
    out["zero_spin_check"] = {"abs_R_bh": float(abs(r0)), "greybody": float(1 - abs(r0) ** 2)}

    spin = 0.68
    w_mode = kr._MODE(a=spin)[0]
    grid = np.round(np.arange(0.20, 1.2001, 0.02), 4)
    rb = scan(spin, grid)
    print(f"\n2. Spin {spin}: Sasaki-Nakamura amplitude ratio (not an energy ratio; see kerr_greybody.py)")
    for w in (0.30, 0.44, 0.52, 0.60, 0.80):
        i = int(np.argmin(np.abs(grid - w)))
        print(f"   omega = {grid[i]:.2f}: |R_bh,SN| = {abs(rb[i]):.4f}, phase {np.degrees(np.angle(rb[i])):+.1f} deg")
    out["spin"] = spin
    out["grid"] = {"omega": grid.tolist(), "re": rb.real.tolist(), "im": rb.imag.tolist()}
    (HERE / "kerr_barrier.json").write_text(json.dumps(out, indent=1))
