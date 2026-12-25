"""The normalisation of the energy floor: what is exact, what form an H0-free value must take, and one candidate.

Conventions follow the author's decision of 2026-10-11: the top of the band is the Planck energy built with hbar,
so L = ln(T_P / T_gamma).  The corpus's earlier value, with sqrt(2 pi), is carried alongside.

    H_eps   = sqrt(8 pi G eps_I / 3 c^2)        the expansion rate the floor alone would give
    H_gamma = sqrt(8 pi G u_gamma / 3 c^2)      the same for today's photons alone
    E_*0    = 2 hbar H_eps                      (Rev 15.3: a function of eps_I alone)

Run with:  uv run python normalisation.py
"""

import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).parent
HBAR, C, G, KB = 1.054571817e-34, 2.99792458e8, 6.67430e-11, 1.380649e-23
T_GAMMA, SIGMA_T_GAMMA = 2.72548, 0.00057            # Fixsen 2009, as in Rev 14.4
T_PLANCK = 1.416784e32
L_PLANCK = np.sqrt(HBAR * G / C**3)
MPC = 3.0856775814913673e22
H0_REG, ALPHA_REG = 67.8134755, 0.70579199495        # active registry (Rev 14.11, 15.3)
EPS_REV9 = 5.473833394e-10                           # J/m^3
OMEGA_R = 9e-5
L_HBAR = np.log(T_PLANCK / T_GAMMA)
L_H = np.log(np.sqrt(2 * np.pi) * T_PLANCK / T_GAMMA)
U_GAMMA = np.pi**2 * (KB * T_GAMMA) ** 4 / (15 * (HBAR * C) ** 3)
RHO_100 = 3 * (100e3 / MPC) ** 2 * C**2 / (8 * np.pi * G)          # critical energy density for h = 1


def rho_crit(h0):
    return RHO_100 * (h0 / 100.0) ** 2


def f_i(alpha, L):
    delta = np.sqrt(alpha / (1 + alpha))
    return 1 - (np.arctanh(delta) + delta) / L


def omega_m(eps, h0, L):
    alpha = eps / rho_crit(h0)
    return 1 - OMEGA_R - alpha * f_i(alpha, L)


def alpha_from_omega_m(om, L):
    return brentq(lambda a: 1 - OMEGA_R - a * f_i(a, L) - om, 0.3, 1.5)


if __name__ == "__main__":
    out = {}
    eps_active = ALPHA_REG * rho_crit(H0_REG)
    print(f"L with hbar at the top: {L_HBAR:.6f} ({L_HBAR / np.log(2):.3f} bits); with h: {L_H:.6f}; u_gamma = {U_GAMMA:.6e} J/m^3")
    print(f"eps_I: Rev 9 frozen {EPS_REV9:.6e}, active registry {eps_active:.6e} J/m^3")

    print("\n1. Exact statements about the floor's own horizon (zeta_I = 1)")
    h_eps = np.sqrt(8 * np.pi * G * eps_active / (3 * C**2))
    e_star = 2 * HBAR * h_eps
    t_eps = HBAR * h_eps / (2 * np.pi * KB)
    s_eps = np.pi * (C / h_eps) ** 2 / L_PLANCK**2
    v_eps = 4 * np.pi / 3 * (C / h_eps) ** 3
    n_quanta = eps_active * v_eps / e_star
    print(f"   H_eps = {h_eps:.6e} 1/s = {h_eps * MPC / 1e3:.4f} km/s/Mpc; E_*0 = 2 hbar H_eps = {e_star / 1.602176634e-19:.6e} eV; E_*0 / (k T_eps) = {e_star / (KB * t_eps):.6f} (4 pi = {4 * np.pi:.6f})")
    print(f"   eps_I V / (k T S) = {eps_active * v_eps / (KB * t_eps * s_eps):.9f}; quanta of E_*0 in that volume / (S / 4 pi) = {n_quanta / (s_eps / (4 * np.pi)):.9f}")
    n_i = eps_active / e_star
    print(f"   density of quanta eps_I / E_*0 = {n_i:.6e} per m^3; (3 / 4 pi) (H_eps / c) / (4 l_P^2) = {3 / (4 * np.pi) * h_eps / C / (4 * L_PLANCK**2):.6e}")
    out["identities"] = {"E_star_over_kT": float(e_star / (KB * t_eps)), "quanta_over_S_4pi": float(n_quanta / (s_eps / (4 * np.pi)))}

    print("\n2. The only H0-free form: eps_I = C L^p (k T_gamma)^4 / (hbar c)^3")
    unit = (KB * T_GAMMA) ** 4 / (HBAR * C) ** 3
    for label, eps in (("Rev 9", EPS_REV9), ("active", eps_active)):
        fval = eps / unit
        print(f"   {label}: eps_I / [(kT)^4/(hbar c)^3] = {fval:.2f} = e^{np.log(fval):.3f}; (T_gamma / T_P) = e^-{L_HBAR:.2f}")
        print("      C for p = 1, 2, 3, 4: " + ", ".join(f"{fval / L_HBAR**p:.4g}" for p in (1, 2, 3, 4)) + f";  p for C = 1: {np.log(fval) / np.log(L_HBAR):.4f}")
    h_gamma = np.sqrt(8 * np.pi * G * U_GAMMA / (3 * C**2))
    print(f"   in rates: H_gamma = {h_gamma:.6e} 1/s; hbar H_gamma E_P / (k T_gamma)^2 = {HBAR * h_gamma * np.sqrt(HBAR * C**5 / G) / (KB * T_GAMMA) ** 2:.6f} (sqrt(8 pi^3 / 45) = {np.sqrt(8 * np.pi**3 / 45):.6f})")
    rows = {}
    for label, eps in (("Rev 9", EPS_REV9), ("active", eps_active)):
        he = np.sqrt(8 * np.pi * G * eps / (3 * C**2))
        rows[label] = {"hbar": he / (L_HBAR * h_gamma), "h": he / (L_H * h_gamma), "eps_over_L2u_hbar": eps / (L_HBAR**2 * U_GAMMA)}
        print(f"   {label}: H_eps / (L H_gamma) = {he / (L_HBAR * h_gamma):.5f} with hbar ({he / (L_H * h_gamma):.5f} with h); eps_I / (L^2 u_gamma) = {eps / (L_HBAR**2 * U_GAMMA):.5f}")
    print(f"   pi/2 = {np.pi / 2:.5f}; pi^2/4 = {np.pi**2 / 4:.5f}")
    out["ratios"] = rows

    print("\n3. What independent data allow (flat LCDM values read as the floor's projected density, F_I = 0.9807)")
    for label, om, som, h, sh in (("Planck 2018", 0.3153, 0.0073, 67.36, 0.54), ("DESI DR2 + CMB", 0.3027, 0.0036, 68.17, 0.28)):
        dens = (1 - om) * rho_crit(h) / 0.9807
        err = np.hypot(som / (1 - om), 2 * sh / h)
        print(f"   {label}: eps_I = {dens:.4e} J/m^3 +- {100 * err:.1f}% (errors added as if independent): eps_I / (L^2 u_gamma) = {dens / (L_HBAR**2 * U_GAMMA):.3f} +- {dens / (L_HBAR**2 * U_GAMMA) * err:.3f}")

    print("\n4. Candidates of the form eps_I = c L^2 u_gamma, hbar convention")
    cands = (("12/5", 2.4), ("sqrt(6)", np.sqrt(6)), ("pi^2/4", np.pi**2 / 4), ("5/2", 2.5))
    print(f"   {'c':10s}{'eps_I, J/m^3':>14s}{'vs active':>11s}{'physical density':>18s}{'Omega_m at 67.8135':>20s}{'H0 for alpha_I':>16s}")
    out["candidates"] = {}
    for name, c in cands:
        eps = c * L_HBAR**2 * U_GAMMA
        om = omega_m(eps, H0_REG, L_HBAR)
        h_for_alpha = 100 * np.sqrt(eps / RHO_100 / ALPHA_REG)
        out["candidates"][name] = {"c": float(c), "eps": float(eps), "omega_eps_h2": float(eps / RHO_100), "omega_m_at_registry_H0": float(om), "H0_for_registry_alpha": float(h_for_alpha)}
        print(f"   {name:10s}{eps:14.5e}{100 * (eps / eps_active - 1):+10.2f}%{eps / RHO_100:18.5f}{om:20.5f}{h_for_alpha:16.2f}")

    print("\n5. The candidate c = pi^2/4 through the corpus's blind equation")
    eps = np.pi**2 / 4 * L_HBAR**2 * U_GAMMA
    sig = 4 * SIGMA_T_GAMMA / T_GAMMA
    print(f"   eps_I = {eps:.6e} J/m^3; uncertainty from T_gamma {100 * sig:.3f}% (the gate asks for 0.33%); from T_P through L: {100 * 2 * 1.1e-5 / L_HBAR:.5f}%")
    print(f"   E_*0 = pi L hbar H_gamma = {np.pi * L_HBAR * HBAR * h_gamma / 1.602176634e-19:.6e} eV (registry {e_star / 1.602176634e-19:.6e})")
    print("   Omega_m(H0): " + ", ".join(f"{h}: {omega_m(eps, h, L_HBAR):.4f}" for h in (67.36, 67.81, 68.17, 68.51, 73.04)))
    slope = (omega_m(eps, H0_REG * 1.001, L_HBAR) - omega_m(eps, H0_REG * 0.999, L_HBAR)) / 0.002
    print(f"   d Omega_m / d ln H0 = {slope:.4f}")
    cross = brentq(lambda h: omega_m(eps, h, L_HBAR) - 0.1430 / (h / 100) ** 2, 60, 75)
    print(f"   with the CMB's Omega_m h^2 = 0.1430: H0 = {cross:.2f}, Omega_m = {omega_m(eps, cross, L_HBAR):.4f}")
    for label, om, som in (("DESI DR2 BAO alone on the IHD background", 0.2971, 0.0086), ("low-z BAO + Lyman-alpha full shape (Rev 15.4)", 0.30138, 0.0077)):
        a = alpha_from_omega_m(om, L_HBAR)
        a_hi, a_lo = alpha_from_omega_m(om - som, L_HBAR), alpha_from_omega_m(om + som, L_HBAR)
        h = 100 * np.sqrt(eps / RHO_100 / a)
        dh = 50 * np.sqrt(eps / RHO_100) * abs(a_lo**-0.5 - a_hi**-0.5)
        print(f"   with Omega_m = {om} +- {som} ({label}): alpha_I = {a:.4f}, H0 = {h:.2f} +- {dh:.2f}")
        out[label] = {"alpha": float(a), "H0": float(h), "sigma": float(dh)}
    rd = lambda h, big_a: C / 1e3 / (h * big_a)
    print(f"   sound horizon implied with A = c/(H0 r_d) = 29.647 (Rev 15.4 fit): r_d = {rd(100 * np.sqrt(eps / RHO_100 / alpha_from_omega_m(0.30138, L_HBAR)), 29.64738722):.1f} Mpc (Planck: 147.09 +- 0.26)")

    print("\n6. The epoch")
    ratio = lambda a: eps_active / (np.pi**2 / 4 * (L_HBAR + np.log(a)) ** 2 * U_GAMMA / a**4)
    a_x = brentq(lambda a: ratio(a) - 1, 0.9, 1.1)
    gyr = 977.8 / H0_REG
    print(f"   eps_I(active) = (pi^2/4) L(a)^2 u_gamma(a) holds exactly at a = {a_x:.5f}, {abs(a_x - 1) * gyr * 1e3:.1f} million years {'from now' if a_x > 1 else 'ago'}")
    print(f"   the right-hand side falls by 1% every {0.01 / 4 * gyr * 1e3:.0f} million years; at z = 0.2219818 the ratio is {1 / ratio(1 / 1.2219818):.3f}, at z = 1: {1 / ratio(0.5):.2f}")

    print("\n7. Effect of hbar at the top of the band on the cosmological numbers")
    for label, L in (("h", L_H), ("hbar", L_HBAR)):
        delta = np.sqrt(ALPHA_REG / (1 + ALPHA_REG))
        print(f"   {label:5s}: L = {L:.5f}; f = artanh(Delta_0)/L = {np.arctanh(delta) / L:.7f}; F_I = {f_i(ALPHA_REG, L):.7f}; Omega_m = {1 - OMEGA_R - ALPHA_REG * f_i(ALPHA_REG, L):.6f}")
    out["epoch_exact_a"] = float(a_x)
    (HERE / "normalisation.json").write_text(json.dumps(out, indent=1))
