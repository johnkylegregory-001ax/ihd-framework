"""Replication of the Wei et al. statistical-parameter extraction pipeline.

Stage 1 of the two-stage Gate 4 plan: rebuild their procedure exactly and see
whether it reproduces their published intermediates. This module reproduces the
METHOD only; nothing here reads Fig3b.

Their procedure, from the paper's Methods:

  forward model   GES (Haldane-Wu) on 1D harmonic levels E_j = (j+1/2) hbar w,
                  transverse frozen
  observable      (1/hbar w) d(eps)/d(N_1D) = g(xi_gamma * xi_T, alpha)
  reduction       xi_T = -a_1D/lambda_T,  lambda_T = sqrt(2 pi hbar^2/(m kB T))
                  xi_gamma = -a_ho/(a_1D sqrt(N_1D)),  a_ho = sqrt(hbar/(m w))
  extraction      linear fit of eps vs N_1D per temperature, then invert g on a
                  grid in alpha of step 0.1
  transverse      applied afterwards to the fitted parameter: alpha~ = alpha/D_perp^2

THE REDUCTION COLLAPSES. a_1D cancels from the product:

    xi_gamma * xi_T = a_ho / (lambda_T sqrt(N_1D))
                    = sqrt( t / (2 pi N_1D) )
                    = 1 / sqrt(2 pi y),        y = N_1D / t,  t = kB T/(hbar w_z)

So their universal two-argument function is a one-argument function of y, and it
is the derivative of the reduced energy that JWL_M06 already derives. The
scattering length never enters. This is worth stating plainly: the "two reduced
parameters" of Methods C are, for this observable, a single reduced parameter.

ALSO: (1/hbar w) d(eps)/d(N_1D) == d[eps/(kB T)]/dy exactly, since
eps/(kB T) = f(y) and y = N/t.
"""

from __future__ import annotations

import math

import numpy as np

HBAR = 1.054571817e-34
K_B = 1.380649e-23
ATOMIC_MASS_UNIT = 1.66053906660e-27
BOHR_RADIUS = 5.29177210903e-11

LI2_DIMER_MASS = 2 * 6.0151228 * ATOMIC_MASS_UNIT
LATTICE_WAVELENGTH = 1064e-9
MOLECULAR_SCATTERING_LENGTH = 743.0 * BOHR_RADIUS
ONE_D_SCATTERING_LENGTH = 2831.6 * BOHR_RADIUS
AXIAL_FREQUENCY_HZ = 213.0
TRANSVERSE_FREQUENCY_HZ = 6950.0

RECOIL_ENERGY = 2 * math.pi**2 * HBAR**2 / (LI2_DIMER_MASS * LATTICE_WAVELENGTH**2)
RECOIL_ENERGY_NK = RECOIL_ENERGY / K_B * 1e9


def thermal_de_broglie(temperature_nk: float) -> float:
    """lambda_T = sqrt(2 pi hbar^2 / (m kB T))."""
    return math.sqrt(2 * math.pi * HBAR**2 / (LI2_DIMER_MASS * K_B * temperature_nk * 1e-9))


def oscillator_length(frequency_hz: float = AXIAL_FREQUENCY_HZ) -> float:
    """a_ho = sqrt(hbar / (m omega))."""
    return math.sqrt(HBAR / (LI2_DIMER_MASS * 2 * math.pi * frequency_hz))


def xi_temperature(temperature_nk: float) -> float:
    return -ONE_D_SCATTERING_LENGTH / thermal_de_broglie(temperature_nk)


def xi_gamma(n_1d, frequency_hz: float = AXIAL_FREQUENCY_HZ):
    return -oscillator_length(frequency_hz) / (ONE_D_SCATTERING_LENGTH * np.sqrt(n_1d))


def reduced_variable(n_1d, temperature_nk: float, frequency_hz: float = AXIAL_FREQUENCY_HZ):
    """xi_gamma * xi_T, the paper's single reduced coordinate."""
    return xi_gamma(n_1d, frequency_hz) * xi_temperature(temperature_nk)


def axial_level_nk(frequency_hz: float = AXIAL_FREQUENCY_HZ) -> float:
    """hbar omega_z / kB, in nK."""
    return HBAR * 2 * math.pi * frequency_hz / K_B * 1e9


def reduced_temperature(temperature_nk: float, frequency_hz: float = AXIAL_FREQUENCY_HZ) -> float:
    """t = kB T / (hbar omega_z)."""
    return temperature_nk / axial_level_nk(frequency_hz)


def y_from_reduced_variable(reduced):
    """Invert xi_gamma xi_T = 1/sqrt(2 pi y)."""
    return 1.0 / (2 * math.pi * np.asarray(reduced, dtype=float) ** 2)


def recoil_slope_to_dimensionless(slope_in_recoil_per_particle,
                                  frequency_hz: float = AXIAL_FREQUENCY_HZ):
    """Convert d(eps)/d(N_1D) in E_r per particle to (1/hbar omega) d(eps)/d(N_1D)."""
    return np.asarray(slope_in_recoil_per_particle, dtype=float) * (
        RECOIL_ENERGY_NK / axial_level_nk(frequency_hz)
    )


def transverse_degeneracy_factor(temperature_nk,
                                 frequency_hz: float = TRANSVERSE_FREQUENCY_HZ):
    """D_perp = kB T / (hbar omega_perp)."""
    level = HBAR * 2 * math.pi * frequency_hz / K_B * 1e9
    return np.asarray(temperature_nk, dtype=float) / level


def apply_transverse_correction(alpha, temperature_nk):
    """The paper's post-hoc correction, alpha~ = alpha / D_perp^2.

    Applied to the FITTED PARAMETER, not to the data or the forward model. The
    paper calls the underlying argument rough. Since D_perp is proportional to
    T, this imposes a T^-2 factor on the corrected parameter by construction.
    """
    return np.asarray(alpha, dtype=float) / transverse_degeneracy_factor(temperature_nk) ** 2


def linear_slope_and_intercept(x, y, y_err=None):
    """Weighted straight-line fit, returning (slope, intercept, slope_err)."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    weights = np.ones_like(x) if y_err is None else 1.0 / np.asarray(y_err, float) ** 2
    s_w = weights.sum()
    s_x = (weights * x).sum()
    s_y = (weights * y).sum()
    s_xx = (weights * x * x).sum()
    s_xy = (weights * x * y).sum()
    denominator = s_w * s_xx - s_x * s_x
    slope = (s_w * s_xy - s_x * s_y) / denominator
    intercept = (s_xx * s_y - s_x * s_xy) / denominator
    slope_err = math.sqrt(s_w / denominator)
    return slope, intercept, slope_err
