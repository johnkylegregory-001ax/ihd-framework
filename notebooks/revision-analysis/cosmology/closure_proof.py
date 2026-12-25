"""Towards a proof of the closure eps_I = c L^2 u_gamma: the four things a proof must supply.

1. The link between the floor and the bath.   2. The two powers of L.   3. The constant.   4. The epoch.

Run with:  uv run python closure_proof.py
"""

import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize_scalar

import candidate_tests as ct
from normalisation import (ALPHA_REG, C, EPS_REV9, G, H0_REG, HBAR, KB, L_HBAR, MPC, OMEGA_R, RHO_100, T_GAMMA, T_PLANCK, U_GAMMA,
                           f_i, rho_crit)

HERE = Path(__file__).parent
E_PLANCK = KB * T_PLANCK
EV = 1.602176634e-19


def h_of(eps):
    return np.sqrt(8 * np.pi * G * eps / (3 * C**2))


if __name__ == "__main__":
    out = {}
    eps_active = ALPHA_REG * rho_crit(H0_REG)
    h_gamma = h_of(U_GAMMA)
    kt = KB * T_GAMMA
    sets = (("Rev 9 frozen", EPS_REV9), ("active registry", eps_active))

    print("1. The link.  Energies that T_gamma and T_P can make, against E_*0 = 2 hbar H_eps")
    e_star = 2 * HBAR * h_of(eps_active)
    for n in (0, 1, 2):
        e = kt ** (1 + n) / E_PLANCK**n
        print(f"   (k T_gamma)^{1 + n} / E_P^{n} = {e / EV:.3e} eV;  E_*0 / that = {e_star / e:.3e}")
    print(f"   hbar H_gamma = sqrt(8 pi^3/45) (kT)^2/E_P = {HBAR * h_gamma / EV:.6e} eV   (ratio to (kT)^2/E_P: {HBAR * h_gamma * E_PLANCK / kt**2:.6f})")
    print(f"   the corpus's dressed scale sqrt(E_*0^2 + 4 hbar^2 H^2) when photons alone drive H: 2 hbar H_gamma = {2 * HBAR * h_gamma / EV:.6e} eV")

    print("\n2. Two powers of L.  eps_I = 3 c^2 E_*0^2 / (32 pi G hbar^2) exactly; so the question is the power of L in E_*0")
    print(f"   check: {3 * C**2 * e_star**2 / (32 * np.pi * G * HBAR**2):.9e} against eps_I = {eps_active:.9e}")
    print("   E_*0 / (L^p hbar H_gamma), active registry: " + ", ".join(f"p = {p}: {e_star / (L_HBAR**p * HBAR * h_gamma):.4g}" for p in (0, 0.5, 1, 2)))
    print("      p = 1/2 is addition in quadrature over the e-folds of the band; p = 1 is direct addition")

    print("\n3. The constant, in three equivalent forms (hbar convention)")
    print(f"   {'':22s}{'H_eps/(L H_gamma)':>19s}{'E_*0/(L hbar H_gamma)':>23s}{'k T_eps/(L hbar H_gamma)':>26s}")
    rows = {}
    for label, eps in sets:
        r = h_of(eps) / (L_HBAR * h_gamma)
        rows[label] = float(r)
        print(f"   {label:22s}{r:19.5f}{2 * r:23.5f}{r / (2 * np.pi):26.5f}")
    for label, cval in (("c = pi^2/4", np.pi**2 / 4), ("c = sqrt(6)", np.sqrt(6)), ("c = 5/2", 2.5), ("data, 2.52 +- 0.03", 2.52)):
        r = np.sqrt(cval)
        print(f"   {label:22s}{r:19.5f}{2 * r:23.5f}{r / (2 * np.pi):26.5f}")
    print(f"   data error on the last column: {np.sqrt(2.55) / (2 * np.pi) - np.sqrt(2.52) / (2 * np.pi):.4f}")
    out["constant"] = rows

    print("\n4. The epoch.  Photon-floor equality, u_gamma (1 + z_b)^4 = eps_I")
    for label, eps in sets:
        zb = (eps / U_GAMMA) ** 0.25 - 1
        kt_b = (15 * eps * (HBAR * C) ** 3 / np.pi**2) ** 0.25
        l_b = np.log(E_PLANCK / kt_b)
        n_b = np.log(1 + zb)
        closure_n = brentq(lambda n: np.exp(2 * n) - np.pi / 2 * (l_b + n), 0.5, 6.0)
        print(f"   {label}: z_b = {zb:.4f}; band at equality L_b = ln(E_P / k T_b) = {l_b:.4f}; e-folds since, N = {n_b:.4f};"
              f" the closure with pi^2/4 requires N = {closure_n:.4f}, i.e. the present {100 * (np.exp(closure_n - n_b) - 1):+.2f}% in scale factor from now")
        out[label] = {"z_b": float(zb), "L_b": float(l_b), "N_now": float(n_b), "N_closure": float(closure_n)}
    rho_planck = E_PLANCK**4 / (HBAR * C) ** 3
    print(f"   L_b = (1/4) ln(pi^2 rho_Planck / 15 eps_I): rho_Planck / eps_I = 10^{np.log10(rho_planck / eps_active):.2f}")
    gyr = 977.8 / H0_REG
    print(f"   coefficient eps_I / (L(a)^2 u_gamma(a)) at a = 0.9, 0.99, 1, 1.01, 1.1: "
          + ", ".join(f"{eps_active / ((L_HBAR + np.log(a)) ** 2 * U_GAMMA / a**4):.3f}" for a in (0.9, 0.99, 1.0, 1.01, 1.1)))

    print("\n   An epoch the corpus defines without reference to now: the one-bit crossing, E_*0 = (3/2) hbar H, Delta = 3/5")

    def crossing(alpha):
        om = 1 - OMEGA_R - alpha * f_i(alpha, L_HBAR)
        fx = 1 - (np.log(2) + 0.6) / L_HBAR
        zx = brentq(lambda z: om * (1 + z) ** 3 + OMEGA_R * (1 + z) ** 4 + alpha * fx - 16 * alpha / 9, -0.6, 5.0)
        return om, zx

    def coeff(alpha, h):
        om, zx = crossing(alpha)
        eps = alpha * RHO_100 * h * h
        l_x = L_HBAR - np.log(1 + zx)
        return h_of(eps) * 4 / 3 / (l_x * h_gamma * (1 + zx) ** 2), zx, om

    k_reg, zx_reg, _ = coeff(ALPHA_REG, H0_REG / 100)
    print(f"   registry: z_x = {zx_reg:.6f}; H_x / (L_x H_gamma,x) = {k_reg:.5f}")

    def omega_m_crossing(k, h):
        a = brentq(lambda al: coeff(al, h)[0] - k, 0.45, 0.98)
        return 1 - OMEGA_R - a * f_i(a, L_HBAR)

    ref_all = ct.minimize(lambda p: ct.chi2_bao_bbn(p[0], p[1], ct.PLANCK_OB) - ((ct.PLANCK_OB - ct.BBN[0]) / ct.BBN[1]) ** 2 + ct.chi2_cmb(p[0], p[1]),
                          [0.305, 0.68], method="Nelder-Mead", options={"xatol": 1e-6, "fatol": 1e-7})
    k_data = coeff(brentq(lambda al: 1 - OMEGA_R - al * f_i(al, L_HBAR) - ref_all.x[0], 0.45, 0.98), ref_all.x[1])[0]
    print(f"   DESI + Planck best fit (Omega_m = {ref_all.x[0]:.4f}, H0 = {100 * ref_all.x[1]:.2f}): H_x / (L_x H_gamma,x) = {k_data:.5f}")
    print("   with the law stated at the crossing and its constant fixed, H0 the only free number (DESI + Planck):")
    out["crossing"] = {"registry": float(k_reg), "data_best_fit": float(k_data), "tests": {}}
    for label, k in (("4 pi / 9", 4 * np.pi / 9), ("7/5", 1.4), ("registry value", k_reg), ("sqrt(2)", np.sqrt(2)), ("data value", k_data)):
        f = lambda h: ct.chi2_bao_bbn(omega_m_crossing(k, h), h, ct.PLANCK_OB) - ((ct.PLANCK_OB - ct.BBN[0]) / ct.BBN[1]) ** 2 + ct.chi2_cmb(omega_m_crossing(k, h), h)
        r = minimize_scalar(f, bounds=(0.655, 0.70), method="bounded", options={"xatol": 1e-6})
        out["crossing"]["tests"][label] = {"k": float(k), "H0": 100 * r.x, "omega_m": float(omega_m_crossing(k, r.x)), "dchi2": float(r.fun - ref_all.fun)}
        print(f"      constant {label:15s} = {k:.4f}: H0 = {100 * r.x:.2f}, Omega_m = {omega_m_crossing(k, r.x):.4f}, chi2 above the free fit {r.fun - ref_all.fun:+.2f}")
    (HERE / "closure_proof.json").write_text(json.dumps(out, indent=1))
