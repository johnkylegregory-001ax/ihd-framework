"""A pulse sent into the well of the spinning remnant, with the film stack inside: the wave everywhere, at every time.

The remnant: spin 0.68, 62.7 solar masses; the wave: l = m = 2, turning the same way as the hole.  There is no wave
equation in one space dimension with a fixed potential for a spinning hole, so the field is built frequency by frequency
from solutions of Teukolsky's radial equation (analysis/ringdown/kerr_response.py), written in the Sasaki-Nakamura
function X, which is a plain wave at both ends:

    X_in   ->  e^{-ikx}                          at the horizon;   I e^{-i omega x} + J e^{+i omega x}  far away
    X_up   ->  R_bh e^{-ikx} + e^{+ikx}          at the horizon;   outgoing only                        far away

with x the tortoise coordinate and k = omega - m Omega_H.  With the stack's reflectivity rho (in this convention) and an
incoming pulse of spectrum a(omega),

    X = (a / I) [ X_in + rho / (1 - rho R_bh) X_up ].

Above the stack the two plane waves have amplitudes 1 / (1 - rho R_bh) and rho / (1 - rho R_bh); between the films they
follow from the film rule (film_stack.py).  The first term is general relativity's answer; the second is the echoes.

Run with:  uv run python solve.py            (writes well_spin.npz; about ten minutes)
           uv run python solve.py --check    (tests at a few frequencies)
"""

import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parents[1] / "notebooks" / "revision-analysis" / "ringdown"))
import echo_model as em  # noqa: E402
import kerr_response as kr  # noqa: E402
from film_depth import L_BAND_HBAR, bit_depth, floor_bit, lapse_constant, stack_from_floor, surface_gravity  # noqa: E402
from film_stack import stack_reflectivity  # noqa: E402
from kerr_greybody import starobinsky_sq  # noqa: E402
from kerr_transfer import pieces  # noqa: E402

SPIN, MASS, REDSHIFT, Y0 = 0.68, 62.7, 0.09, 0.5
W_LO, W_HI, DW = 0.22, 1.02, 0.002
W_C, W_SIG, X_START, X_OBS = 0.60, 0.10, 60.0, 100.0
X_NEAR, X_DRAW, DX = -14.0, 10.0, 0.25                # the stretch where the solutions are not plain waves and are drawn
X_FIT = np.arange(70.0, 118.01, 0.5)
T_END, DT = 1140.0, 3.0
M = kr.M_AZ
RP, RM, D = kr.horizon(SPIN)


def radius(x):
    """Radius at tortoise coordinate x."""
    return brentq(lambda r: kr.tortoise(r, SPIN) - x, RP + 1e-14, abs(x) + 60.0, xtol=1e-15, rtol=1e-15)


def sn(r, R, dR, om, lam, a=SPIN):
    """Sasaki-Nakamura function from Teukolsky's (s = -2)."""
    rp, rm, _ = kr.horizon(a)
    delta = (r - rp) * (r - rm)
    kk = (r * r + a * a) * om - a * M
    beta = 2 * delta * (-1j * kk + r - 1 - 2 * delta / r)
    alpha = -1j * kk * beta / delta**2 + 3j * (2 * r * om) + lam + 6 * delta / r**2
    return np.sqrt(r * r + a * a) / delta * (alpha * R + beta / delta * dR)


X_GRID = np.concatenate([np.arange(X_NEAR, X_DRAW + 1e-9, DX), X_FIT])
I_OBS = int(np.argmin(np.abs(X_FIT - X_OBS)))
R_GRID = np.array([radius(x) for x in X_GRID])


def one(args):
    """X_in and X_up on X_GRID, normalised as in the header, and R_bh and I, at one frequency."""
    om, sep_guess, a = args
    pc = pieces(a, om, sep_guess)
    lam = pc["lam"]
    rp, rm, d = kr.horizon(a)
    k = om - M * a / (2 * rp)
    _, _, norm = kr.sn_horizon_constants(a, om, lam)
    x = 1e-9
    n_in = x ** (2.0 - 1j * ((rp * rp + a * a) * om - a * M) / d) / ((x * (x + d)) ** 2 * np.exp(-1j * k * kr.tortoise(rp + x, a)))
    f = kr._teukolsky_rhs(a, om, lam)
    r_grid = R_GRID if a == SPIN else np.array([brentq(lambda r: kr.tortoise(r, a) - xx, rp + 1e-14, abs(xx) + 60.0, xtol=1e-15) for xx in X_GRID])
    x0 = 0.2 * d
    near = r_grid - rp <= x0
    out = []
    for sign, scale in ((-1, n_in), (+1, norm)):
        sigma, c = kr.frobenius(a, om, lam, sign)
        vals = np.array([kr._series_value(sigma, c, r - rp) for r in r_grid[near]], dtype=complex).reshape(-1, 2)
        y0 = np.array(kr._series_value(sigma, c, x0), dtype=complex)
        far = solve_ivp(lambda r, y: f(r, y), (rp + x0, r_grid[-1]), y0, method="DOP853", rtol=1e-12, atol=1e-16, t_eval=r_grid[~near]).y.T
        both = np.concatenate([vals, far]) / scale
        out.append(sn(r_grid, both[:, 0], both[:, 1], om, lam, a))
    x_in = out[0] / pc["c_in"]
    x_up = (pc["A"] * out[0] + pc["B"] * out[1]) / (pc["c_out"] * pc["B"])
    r_bh = pc["c_in"] * pc["A"] / (pc["c_out"] * pc["B"])
    n_draw = len(X_GRID) - len(X_FIT)
    rf, xf = r_grid[n_draw:], X_GRID[n_draw:]
    basis = np.stack([np.exp(s * 1j * om * xf) / rf**p for s in (-1, +1) for p in (0, 1, 2)], axis=1)
    coef_in = np.linalg.lstsq(basis, x_in[n_draw:], rcond=None)[0]
    coef_up = np.linalg.lstsq(basis, x_up[n_draw:], rcond=None)[0]
    return {"om": om, "x_in": x_in[:n_draw], "x_up": x_up[:n_draw], "obs_in": x_in[n_draw + I_OBS], "obs_up": x_up[n_draw + I_OBS], "r_bh": r_bh, "inc": coef_in[0], "ref": coef_in[3], "up_inc": coef_up[0], "up_out": coef_up[3],
            "sep": pc["sep"], "lam": lam}


def separations(omegas, a=SPIN):
    """Angular constants along the frequency grid, each found from its neighbour, starting at the ringdown frequency."""
    w_ref, sep_ref, _ = kr._MODE(a=a)
    order = np.argsort(np.abs(omegas - w_ref.real))
    seps = {}
    for i in order:
        near = min(seps, key=lambda j: abs(omegas[j] - omegas[i])) if seps else None
        seps[i] = kr.separation(a, omegas[i], sep_ref if near is None else seps[near])
    return [seps[i] for i in range(len(omegas))]


def gaps(k, films, a_down):
    """Canonical amplitudes (down, up, referred to x = 0) above the stack and below each film, for unit conventions of film_stack.py."""
    rho = stack_reflectivity(k, films)
    amp = [(a_down, rho * a_down)]
    for depth, y, _ in sorted(films, key=lambda f_: f_[0]):
        u, v = amp[-1][0] * np.exp(1j * k * depth), amp[-1][1] * np.exp(-1j * k * depth)
        u2, v2 = u - 0.5 * y * (u + v), v + 0.5 * y * (u + v)
        amp.append((u2 * np.exp(-1j * k * depth), v2 * np.exp(1j * k * depth)))
    return amp


if __name__ == "__main__":
    if "--check" in sys.argv:
        print("1. No spin: the Sasaki-Nakamura function obeys the Regge-Wheeler equation, and flux is conserved")
        for om in (0.3, 0.5, 0.8):
            r = one((om, kr._MODE(a=0.0)[1], 0.0))
            n = len(r["x_in"])
            xg = X_GRID[:n]
            rg = np.array([brentq(lambda rr: kr.tortoise(rr, 0.0) - xx, 2 + 1e-14, abs(xx) + 60.0, xtol=1e-15) for xx in xg])
            v = (1 - 2 / rg) * (6 / rg**2 - 6 / rg**3)
            res = (r["x_in"][2:n] - 2 * r["x_in"][1:n - 1] + r["x_in"][:n - 2]) / DX**2 + (om**2 - v[1:-1]) * r["x_in"][1:n - 1]
            print(f"   omega {om}: residual of X'' + (omega^2 - V) X on the grid, relative {np.abs(res).max() / (om**2 * np.abs(r['x_in'][:n]).max()):.1e} (second differences, step {DX});"
                  f" |X_in e^(ikx) - 1| at x = {X_NEAR}: {abs(r['x_in'][0] * np.exp(1j * om * X_NEAR) - 1):.1e};"
                  f" |I|^2 - |J|^2 = {abs(r['inc'])**2 - abs(r['ref'])**2:.6f} (1 expected); incoming part of X_up {abs(r['up_inc']) / abs(r['up_out']):.1e}")
        print(f"2. Spin {SPIN}: against the stored kernel")
        rem = em.Remnant(MASS, SPIN, REDSHIFT)
        k_ = em.kerr_kernel.load(SPIN)
        gb = dict(zip(np.round(k_["omega"], 4), k_["greybody"]))
        for om in (0.30, 0.45, 0.60, 0.90):
            r = one((om, kr._MODE(a=SPIN)[1], SPIN))
            k = om - rem.m_omega_h
            # the outgoing and ingoing parts of X far away carry energy in the ratio |C|^2 / |c0|^2 (Teukolsky-Starobinsky constant over the transformation's)
            c0 = r["lam"] * (r["lam"] + 2) - 12j * om - 12 * SPIN * om * (SPIN * om - M)
            weight = starobinsky_sq(SPIN, om, r["lam"]).real / abs(c0) ** 2
            print(f"   omega {om}: R_bh {r['r_bh']:.5f} (kernel {complex(rem.r_bh(om)):.5f}); |X_in e^(ikx) - 1| at x = {X_NEAR}: {abs(r['x_in'][0] * np.exp(1j * k * X_NEAR) - 1):.1e};"
                  f" X_up against R_bh e^(-ikx) + e^(ikx) there: {abs(r['x_up'][0] - r['r_bh'] * np.exp(-1j * k * X_NEAR) - np.exp(1j * k * X_NEAR)):.1e};"
                  f" energy crossing the barrier, 1 - |J/I|^2 |C|^2/|c0|^2 = {1 - abs(r['ref'] / r['inc'])**2 * weight:+.5f} (kernel {gb[round(om, 4)]:+.5f}); incoming part of X_up {abs(r['up_inc']) / abs(r['up_out']):.1e}")
        sys.exit()

    rem = em.Remnant(MASS, SPIN, REDSHIFT)
    n_out, n_films, _ = stack_from_floor(SPIN, MASS, REDSHIFT, L_BAND_HBAR)
    kappa = surface_gravity(SPIN)
    step = np.log(2.0) / kappa
    d1 = bit_depth(SPIN, n_out)
    films = [(d1 + step * j, Y0 * 0.5**j, 0.0) for j in range(n_films)]
    n_floor = floor_bit(SPIN, MASS)
    print(f"spin {SPIN}: {n_films} films from {n_out:.2f} bits (depth {d1:.2f}) to {n_out + n_films - 1:.2f}; floor at {n_floor:.2f} bits (depth {bit_depth(SPIN, n_floor):.2f});"
          f" round trip to the outermost film {2 * d1:.1f} GM/c^3 = {2 * d1 * rem.unit * 1e3:.1f} ms; m Omega_H = {rem.m_omega_h:.4f}")

    omegas = np.round(np.arange(W_LO, W_HI + 1e-9, DW), 6)
    t0 = time.time()
    seps = separations(omegas)
    with Pool(8) as pool:
        rows = pool.map(one, [(float(w), s, SPIN) for w, s in zip(omegas, seps)], chunksize=4)
    print(f"{len(omegas)} frequencies in {time.time() - t0:.0f} s")
    x_in, x_up = np.array([r["x_in"] for r in rows]), np.array([r["x_up"] for r in rows])
    r_bh, inc = np.array([r["r_bh"] for r in rows]), np.array([r["inc"] for r in rows])
    print(f"   R_bh against the kernel: largest difference {np.abs(r_bh - rem.r_bh(omegas)).max():.2e}; incoming part of X_up: largest {max(abs(r['up_inc'] / r['up_out']) for r in rows):.1e}")

    k = omegas - rem.m_omega_h
    conv = rem.sqrt_g(omegas) * rem.parity(omegas)                 # canonical up-going amplitude -> Sasaki-Nakamura
    rho = stack_reflectivity(k.astype(complex), films) * conv
    pulse = np.exp(-0.5 * ((omegas - W_C) / W_SIG) ** 2) * np.exp(1j * omegas * X_START)
    pulse = pulse / (np.sum(np.exp(-0.5 * ((omegas - W_C) / W_SIG) ** 2)) * DW)          # unit height of the incoming pulse
    p = pulse / inc
    echo = rho / (1 - rho * r_bh)
    a_down, a_up = p / (1 - rho * r_bh), p * echo

    # the rings of the drawing: the tube in bits (floor to the join), then the mouth by radius
    c_lapse = lapse_constant(SPIN, 0.0)
    r_join, r_top = 1.01 * RP, 3.5 * RP
    n_join = -0.5 * np.log2((r_join - RP) * (r_join - RM) / (r_join**2 + SPIN**2))
    ring_bits = np.concatenate([np.arange(n_floor, 100.0, -0.04), np.arange(100.0, n_join, -0.33)])
    tube_x = -(ring_bits * np.log(2) + c_lapse) / kappa
    for i in np.flatnonzero(ring_bits < 14):                       # near the mouth the logarithmic rule is not exact: invert the lapse itself
        r_i = brentq(lambda r: (r - RP) * (r - RM) / (r * r + SPIN**2) - 4.0 ** -ring_bits[i], RP + 1e-13, 4.0, xtol=1e-15)
        tube_x[i] = kr.tortoise(r_i, SPIN)
    mouth_r = np.geomspace(r_join, r_top, 70)
    mouth_x = np.array([kr.tortoise(r, SPIN) for r in mouth_r])
    ring_x = np.concatenate([tube_x, mouth_x])
    print(f"   tube joins the mouth at {n_join:.2f} bits: x = {tube_x[-1]:.3f} (tube) against {mouth_x[0]:.3f} (mouth); mouth top at x = {mouth_x[-1]:.2f}")

    # field at each ring and frequency
    amps = gaps(k.astype(complex), films, a_down)                  # canonical amplitudes, one pair per gap
    depths = np.array([f_[0] for f_ in films])
    field = np.zeros((len(omegas), len(ring_x)), dtype=complex)
    n_draw = x_in.shape[1]
    for j, xr in enumerate(ring_x):
        if xr >= X_NEAR:
            w = (xr - X_NEAR) / DX
            i0 = min(int(w), n_draw - 2)
            fr = w - i0
            prof = lambda arr: (1 - fr) * arr[:, i0] + fr * arr[:, i0 + 1]
            field[:, j] = p * (prof(x_in) + echo * prof(x_up))
        else:
            g = int(np.sum(depths < -xr))                          # number of films above this ring
            dn, up = amps[g]
            field[:, j] = dn * np.exp(-1j * k * xr) + conv * up * np.exp(1j * k * xr)
    obs_in, obs_up = np.array([r["obs_in"] for r in rows]), np.array([r["obs_up"] for r in rows])
    obs_f = p * (obs_in + echo * obs_up)
    obs_gr = p * obs_in
    times = np.arange(0.0, T_END + 1e-9, DT)
    phase = np.exp(-1j * np.outer(times, omegas)) * DW
    psi = (phase @ field).astype(np.complex64)
    t_fine = np.arange(0.0, T_END + 1e-9, 0.5)
    ph_f = np.exp(-1j * np.outer(t_fine, omegas)) * DW
    obs, obs0 = ph_f @ obs_f, ph_f @ obs_gr
    i_echo = t_fine > 600
    print(f"   largest |psi| on the rings {np.abs(psi).max():.3f}; observer at x = {X_OBS}: direct signal peaks {np.abs(obs).max():.4f} at t = {t_fine[np.argmax(np.abs(obs))]:.1f};"
          f" echo peaks {np.abs(obs[i_echo]).max():.4f} at t = {t_fine[i_echo][np.argmax(np.abs(obs[i_echo]))]:.1f}"
          f" (expected about {X_START + X_OBS + 2 * d1:.0f}); general relativity alone after t = 600: {np.abs(obs0[i_echo]).max():.1e}")
    np.savez_compressed(HERE / "well_spin.npz", psi=psi, t=times, ring_x=ring_x, ring_bits=ring_bits, n_tube=len(tube_x), mouth_r=mouth_r, obs=obs.astype(np.complex64),
                        t_obs=t_fine, film_bits=np.array([n_out + j for j in range(n_films)]), n_floor=n_floor, n_join=n_join, x_films=-depths, y0=Y0,
                        spin=SPIN, mass=MASS, unit_ms=rem.unit * 1e3, m_omega_h=rem.m_omega_h, w_c=W_C, rp=RP, delay=2 * d1)
    print("wrote well_spin.npz")
