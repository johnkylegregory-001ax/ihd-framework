"""The expansion history of the corpus's background, for the film of the energy floor (Revision 16.1 sections 5, 12, 13).

    E^2(a) = Omega_m a^-3 + Omega_r a^-4 + alpha F(Delta),     F = 1 - (artanh Delta + Delta) / L,
    Delta  = E_*0 / sqrt(E_*0^2 + 4 hbar^2 H^2) = sqrt(alpha / (alpha + E^2)),     E_*0 = 2 hbar H_eps,

with the registry's alpha_I and H0 and L = ln(T_P / T_gamma) (analysis/cosmology/normalisation.py).  artanh Delta is the
width of the accessible band in nats; it is ln 2 where E_*0 = (3/2) hbar H, the one-bit crossing.

Run with:  uv run python history.py      (prints the landmarks)
"""

import sys
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).parents[2] / "notebooks" / "revision-analysis" / "cosmology"))
from normalisation import ALPHA_REG, C, G, H0_REG, HBAR, KB, L_HBAR, MPC, OMEGA_R, T_GAMMA, T_PLANCK, U_GAMMA, f_i, rho_crit  # noqa: E402

EV, GYR = 1.602176634e-19, 3.15576e16
H0 = H0_REG * 1e3 / MPC
RHO_C = rho_crit(H0_REG)
EPS_I = ALPHA_REG * RHO_C
OMEGA_M = 1 - OMEGA_R - ALPHA_REG * f_i(ALPHA_REG, L_HBAR)
OMEGA_GAMMA = U_GAMMA / RHO_C
E_STAR = 2 * HBAR * H0 * np.sqrt(ALPHA_REG)                       # the floor's quantum, J
H_GAMMA0 = np.sqrt(8 * np.pi * G * U_GAMMA / (3 * C**2))          # the rate today's photons alone would give


def floor_factor(delta):
    return 1 - (np.arctanh(delta) + delta) / L_HBAR


def e2(a):
    """H^2 / H0^2 at scale factor a (array), by iteration on the floor's slowly varying factor."""
    a = np.asarray(a, float)
    base = OMEGA_M / a**3 + OMEGA_R / a**4
    val = base + ALPHA_REG
    for _ in range(60):
        val = base + ALPHA_REG * floor_factor(np.sqrt(ALPHA_REG / (ALPHA_REG + val)))
    return val


delta = lambda a: np.sqrt(ALPHA_REG / (ALPHA_REG + e2(a)))
band_bits = lambda a: np.arctanh(delta(a)) / np.log(2)             # width of the accessible band
support_bits = lambda a: (L_HBAR + np.log(a)) / np.log(2)          # from the photons' energy to the Planck energy
photons = lambda a: U_GAMMA / np.asarray(a, float) ** 4
matter = lambda a: OMEGA_M * RHO_C / np.asarray(a, float) ** 3
floor = lambda a: EPS_I * floor_factor(delta(a))

_grid = np.geomspace(1e-8, 40.0, 20000)
_age = cumulative_trapezoid(1 / (_grid * H0 * np.sqrt(e2(_grid))), _grid, initial=0.0) / GYR
age_gyr = lambda a: np.interp(a, _grid, _age)

A_PHOTON = brentq(lambda a: photons(a) - floor(a), 1e-3, 1.0)       # the floor overtakes the photon bath
A_MATTER = brentq(lambda a: matter(a) - floor(a), 0.1, 1.0)         # the floor overtakes matter
A_CROSS = brentq(lambda a: e2(a) - 16 * ALPHA_REG / 9, 0.3, 1.0)    # E_*0 = (3/2) hbar H
L_CROSS = L_HBAR + np.log(A_CROSS)
H_CROSS = H0 * np.sqrt(e2(A_CROSS))
K_REGISTRY = H_CROSS / (L_CROSS * H_GAMMA0 / A_CROSS**2)

if __name__ == "__main__":
    print(f"Omega_m = {OMEGA_M:.5f}, Omega_gamma = {OMEGA_GAMMA:.3e}, eps_I = {EPS_I:.5e} J/m^3, E_*0 = {E_STAR / EV:.4e} eV, hbar H0 = {HBAR * H0 / EV:.4e} eV")
    for name, a in (("floor overtakes the photon bath", A_PHOTON), ("floor overtakes matter", A_MATTER), ("one-bit crossing", A_CROSS), ("today", 1.0), ("far future", 30.0)):
        print(f"   {name:32s} a = {a:.5f}, z = {1 / a - 1:9.4f}, age {age_gyr(a):6.2f} Gyr, T_gamma = {T_GAMMA / a:8.3f} K, support {support_bits(a):.2f} bits,"
              f" Delta = {delta(a):.4f}, accessible band {band_bits(a):.4f} bits, E_*0 / hbar H = {E_STAR / (HBAR * H0 * np.sqrt(e2(a))):.4f}, floor factor {floor_factor(delta(a)):.4f}")
    print(f"at the crossing: L = {L_CROSS:.3f} e-folds = {L_CROSS / np.log(2):.2f} bits; H_x / (L_x H_gamma,x) = {K_REGISTRY:.4f} (the data give 1.396 +- 0.007);"
          f" step per e-fold E_*0 / L_x = {E_STAR / L_CROSS / EV:.3e} eV; lookback {age_gyr(1.0) - age_gyr(A_CROSS):.2f} Gyr")
    print(f"today: eps_I / (L^2 u_gamma) = {EPS_I / (L_HBAR**2 * U_GAMMA):.4f} (pi^2/4 = {np.pi**2 / 4:.4f}); k T_gamma = {KB * T_GAMMA / EV:.4e} eV; E_Planck = {KB * T_PLANCK / EV:.4e} eV")
