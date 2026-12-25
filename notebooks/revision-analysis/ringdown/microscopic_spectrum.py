"""The microscopic spectrum: what the film stack fixes in the horizon channel, and what the
corpus's own floor integrals give for candidate shapes in the cosmological channel.

Horizon channel (LEAF_FILM_STACK.md section 2; Horizon sector Rev3 sections 12-15, 23-26)
    self-energy            Pi(k; r*) = -i k sum_j y_j delta(r* + d_j)
    memory spectral density  J_j(nu) = -2 Im Pi_j = 2 y_j nu          (Ohmic)
    kernel seen from outside K(t) = y0 sum_n 2^-n delta(t - 2 n a),   a = ln 2 / kappa
    noise                    S_j(nu) = hbar J_j(nu) [n(nu) + 1/2],    n = 1/(e^(2 pi nu/kappa) - 1)

Cosmological channel (Rev 9.1 sections 5-9; Rev 10.1 section 6; Rev 15.2-15.4)
    A(u) = 2 r cosh 2u,   r = hbar H / E_*,   eps_I = (E_*/L) int sqrt(A) n_I du,
    M_Z = <sech 2u>_E = 2 r I_- / I_+ .

Units G = c = 1 on the horizon side; SI on the cosmological side.

Run with:  uv run python microscopic_spectrum.py
"""

import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import beta as beta_fn

from film_depth import L_LOG, PLANCK_LENGTH, surface_gravity

HERE = Path(__file__).parent
HBAR, C, G, KB = 1.054571817e-34, 2.99792458e8, 6.67430e-11, 1.380649e-23
T_GAMMA, T_PLANCK = 2.72548, 1.416784e32
MPC = 3.0856775814913673e22
H0 = 67.8134755e3 / MPC                      # active registry (Rev 15.3)
ALPHA_I = 0.70579199495                      # Rev 14.11
EPS_REV9 = 5.473833394e-10                   # J/m^3, Rev 9 frozen value


def stack_reflectivity(k, strengths, step):
    """Exact even-parity reflectivity of films `strengths` (outermost first), `step` apart, floor behind."""
    rho = 0.0 + 0.0j
    for y in strengths[::-1]:
        adm = (1 - rho) / (1 + rho) + y
        rho = (1 - adm) / (1 + adm)
        rho = rho * np.exp(2j * k * step)
    return rho * np.exp(-2j * k * step)       # referred to the outermost film


def horizon_channel(out):
    print("HORIZON CHANNEL")
    spin, n_films = 0.68, 28
    kappa = surface_gravity(spin)
    a = np.log(2.0) / kappa
    weights = 0.5 ** np.arange(n_films)
    print(f"  spin {spin}: kappa = {kappa:.5f}, one depth step a = ln 2 / kappa = {a:.4f}, {n_films} films")
    print(f"  total Ohmic strength sum_j y_j / y0 = {weights.sum():.9f}   (2 (1 - 2^-N) = {2 * (1 - 0.5 ** n_films):.9f})")
    print("  J_total(nu) = 4 y0 nu (1 - 2^-N): slope / y0 =", f"{2 * weights.sum():.9f}")

    # Master-clock ratios of Rev3 section 23 for the stack's kernel
    delays = 2 * a * np.arange(n_films)
    print("  Master-moment ratios tau_n = M_(n+1) / ((n+1) M_n), in units of 1/kappa (2/kappa is the memory time):")
    ratios = []
    for n in range(8):
        m_n = np.sum(weights * delays ** n) if n else weights.sum()
        m_n1 = np.sum(weights * delays ** (n + 1))
        ratios.append(m_n1 / ((n + 1) * m_n) * kappa)
    print("     " + "  ".join(f"{r:.4f}" for r in ratios))
    out["master_moment_ratios_times_kappa"] = [float(r) for r in ratios]

    # Weak-film structure factor against the exact stack
    print("  Structure factor: exact stack against -S/2 with S = y0 / (1 - 2^(2ik/kappa - 1))")
    rows = []
    for y0 in (0.01, 0.1, 0.3):
        worst = 0.0
        for k in np.linspace(0.02, 1.2, 60):
            exact = stack_reflectivity(k, y0 * weights, a)
            weak = -0.5 * y0 / (1 - 0.5 * np.exp(2j * k * a))
            worst = max(worst, abs(exact - weak) / abs(weak))
        rows.append((y0, worst))
        print(f"     y0 = {y0:4.2f}: largest relative difference {worst:.4f}")
    out["weak_film_check"] = [{"y0": y, "max_rel_diff": float(w)} for y, w in rows]

    # Noise: quantum form and its classical limit, per film, in units of y_j k T_H
    print("  Noise per film S_j / (2 y_j k T_H) = (pi nu/kappa) coth(pi nu/kappa):")
    for x in (0.01, 0.1, 0.5, 1.0, 2.5066):
        val = np.pi * x / np.tanh(np.pi * x)
        print(f"     nu/kappa = {x:6.4f}: {val:.4f}")
    # Equal local noise on every film
    mass = 62.7
    kappa_si = kappa * C ** 3 / (G * mass * 1.98847e30)
    t_h = HBAR * kappa_si / (2 * np.pi * KB)
    floor = np.log2(C / (kappa_si * PLANCK_LENGTH))
    print(f"  GW250114 remnant: T_H = {t_h:.3e} K, floor at {floor:.2f} bits")
    js = np.array([0, 1, 13, 27])
    t_loc = T_PLANCK / (2 * np.pi * 2.0 ** js)
    y_rel = 2.0 ** (js - 27.0)
    for j, t, y in zip(js, t_loc, y_rel):
        print(f"     film at 2^{j:<2d} l_P: T = {t:.3e} K, y/y0 = {y:.3e}, y T / y0 = {y * t:.4e} K")
    out["yT_over_y0_kelvin"] = float(y_rel[-1] * t_loc[-1])


def cosmological_channel(out):
    print("\nCOSMOLOGICAL CHANNEL")
    rho_c = 3 * H0 ** 2 * C ** 2 / (8 * np.pi * G)
    eps_active = ALPHA_I * rho_c
    e_star = 2 * HBAR * H0 * np.sqrt(ALPHA_I)
    r = HBAR * H0 / e_star
    delta = (1 + 4 * r * r) ** -0.5
    L = np.log(np.sqrt(2 * np.pi) * T_PLANCK / T_GAMMA)
    print(f"  L_log = {L:.8f}; rho_c0 = {rho_c:.6e} J/m^3; eps_I = alpha_I rho_c0 = {eps_active:.6e} (Rev 9 frozen: {EPS_REV9:.6e})")
    print(f"  bare E_* = {e_star / 1.602176634e-19:.6e} eV; r = hbar H0 / E_* = 1/(2 sqrt(alpha_I)) = {r:.6f}; Delta_0 = {delta:.7f}")

    A = lambda u: 2 * r * np.cosh(2 * u)
    half = L / 2
    ua = 0.5 * np.arctanh(delta)
    shapes = {}
    # number-flat over the whole support
    ip = 2 * quad(lambda u: np.sqrt(A(u)), 0, half, epsabs=0, epsrel=1e-12)[0]
    im = 2 * quad(lambda u: 1 / np.sqrt(A(u)), 0, half)[0]
    shapes["number-flat, whole support"] = (ip, im, 2 * r * im / ip)
    closed = 0.5 * beta_fn(0.25, 0.5) / np.sqrt(2 * r)
    print(f"  closed forms: I_- -> B(1/4,1/2) / (2 sqrt(2r)) = {closed:.6f} (numerical {im:.6f});"
          f" I_+ -> 2 sqrt(r) e^(L/2) = {2 * np.sqrt(r) * np.exp(half):.6e} (numerical {ip:.6e})")
    # energy-flat over the whole support: n proportional to 1/sqrt(A)
    ip_e = L
    im_e = 2 * quad(lambda u: 1 / A(u), 0, half)[0]
    shapes["energy-flat, whole support"] = (ip_e, im_e, 2 * r * im_e / ip_e)
    print(f"  energy-flat: M_Z = (1/L) int sech 2u du = (2/L) arctan(sinh L)/2... = {2 * r * im_e / ip_e:.6f}; pi/(2L) = {np.pi / (2 * L):.6f}")
    # number-flat over the accessible band only
    ipa = 2 * quad(lambda u: np.sqrt(A(u)), 0, ua)[0]
    ima = 2 * quad(lambda u: 1 / np.sqrt(A(u)), 0, ua)[0]
    shapes["number-flat, accessible band only"] = (ipa, ima, 2 * r * ima / ipa)
    shapes["balance mode only"] = (np.sqrt(2 * r), 1 / np.sqrt(2 * r), 1.0)
    print(f"  {'shape':38s}{'M_Z':>12s}{'omega_map/H0':>14s}")
    out["shapes"] = {}
    for name, (p, m, mz) in shapes.items():
        w = np.sqrt(p / m) / r
        out["shapes"][name] = {"M_Z": float(mz), "omega_map_over_H0": float(w)}
        print(f"  {name:38s}{mz:12.4e}{w:14.4e}")
    # width that gives the corpus's stress-test value M_Z = 0.8, number-flat
    from scipy.optimize import brentq
    mz_of = lambda w: 2 * r * quad(lambda u: 1 / np.sqrt(A(u)), 0, w)[0] / quad(lambda u: np.sqrt(A(u)), 0, w)[0]
    w08 = brentq(lambda w: mz_of(w) - 0.8, 0.05, 3.0)
    print(f"  number-flat occupation of half-width {w08:.4f} gives M_Z = 0.8; the accessible half-width today is {ua:.4f}")
    out["half_width_for_MZ_0p8"] = float(w08)

    # Identity 1: rho_c = T S / V for the Hubble sphere
    t_ds = HBAR * H0 / (2 * np.pi * KB)
    s_ds = np.pi * (C / H0) ** 2 / PLANCK_LENGTH ** 2
    vol = 4 * np.pi / 3 * (C / H0) ** 3
    print(f"  identity: k T S / V of the Hubble sphere = {KB * t_ds * s_ds / vol:.6e} J/m^3; rho_c0 = {rho_c:.6e}")
    h_eps = H0 * np.sqrt(ALPHA_I)
    print(f"  depth of the cosmological well for the floor alone: log2(c / (H_eps l_P)) = {np.log2(C / (h_eps * PLANCK_LENGTH)):.3f} bits;"
          f" with today's H0: {np.log2(C / (H0 * PLANCK_LENGTH)):.3f}; band {L / np.log(2):.3f} bits")
    out["identity_TS_over_V"] = float(KB * t_ds * s_ds / vol)

    # Identity 2: one bit of accessible width
    d = 0.6
    print(f"  identity: artanh(3/5) = {np.arctanh(d):.12f}; ln 2 = {np.log(2):.12f}; Delta = 3/5 needs E_*0 / (hbar H) = {2 * d / np.sqrt(1 - d * d):.6f}")
    print(f"  accessible width today: artanh(Delta_0) = {np.arctanh(delta):.5f} = {np.arctanh(delta) / np.log(2):.4f} bits")

    # The numerical relation with the radiation density (recorded, not derived)
    u_gamma = np.pi ** 2 * (KB * T_GAMMA) ** 4 / (15 * (HBAR * C) ** 3)
    print(f"  photon energy density u_gamma = {u_gamma:.6e} J/m^3")
    for label, eps in (("Rev 9 frozen", EPS_REV9), ("active registry", eps_active)):
        print(f"     eps_I / (L^2 u_gamma), {label}: {eps / (L * L * u_gamma):.5f}")
    print(f"     for comparison: 12/5 = 2.40000, 2 zeta(3) = 2.40411, 7/3 = 2.33333, sqrt(6) = 2.44949")
    for h in (67.4, 67.81, 68.5, 73.0):
        rc = 3 * (h * 1e3 / MPC) ** 2 * C ** 2 / (8 * np.pi * G)
        print(f"     with H0 = {h}: eps_I = alpha_I rho_c0 gives {ALPHA_I * rc / (L * L * u_gamma):.4f}")
    out["eps_over_L2_u_gamma"] = {"rev9": float(EPS_REV9 / (L * L * u_gamma)), "active": float(eps_active / (L * L * u_gamma))}


if __name__ == "__main__":
    out = {}
    horizon_channel(out)
    cosmological_channel(out)
    (HERE / "microscopic_spectrum.json").write_text(json.dumps(out, indent=1))
