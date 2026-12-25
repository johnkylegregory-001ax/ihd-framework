"""Gate 4 helpers for the blinded Wei et al. analysis.

The current Gate 4 specification is rev 5. It uses the calibration-free
intercept construction ``K = 2 a E_r/(k_B T)`` to decide whether a temperature
is inside the exclusion-statistics family before any alpha value is reported.
Legacy rev 4 slope helpers remain in this module because the preregistration
history and preflight logs still document the abandoned route.

Never read Fig3b1 or Fig3b2 here -- the blind holds until JWL_05.
"""

from __future__ import annotations

import math
import re
from pathlib import Path

import numpy as np

from lieb_liniger import (UniformThermodynamics, reduced_temperature_ll,
                          trap_at_number, trap_curvature)
from thermodynamics import anisotropic_axial_energy, level_sum_internal_energy
from thermodynamics import TRANSVERSE_LEVEL_OVER_KB_NK
from wei_replication import (RECOIL_ENERGY_NK, axial_level_nk,
                             linear_slope_and_intercept,
                             transverse_degeneracy_factor)

PROJECT_ROOT = Path(__file__).resolve().parents[1]
RAW = PROJECT_ROOT / "data" / "raw" / "wei_2026" / "extracted" / "origin_data"
PROCESSED = PROJECT_ROOT / "data" / "processed" / "wei_2026"

PRIMARY_DOMAIN = (260, 525, 840, 1330, 1680, 2607, 3102, 3911)   # T < T_TG = 4000 nK
OMEGA_Z_AMPLITUDE = 210.8      # Hz at 260 nK, rev 4 section 1a
OMEGA_Z_EXPONENT = 0.383
OMEGA_Z_LOG_SCATTER = 0.156


def omega_z(temperature_nk, amplitude=OMEGA_Z_AMPLITUDE, exponent=OMEGA_Z_EXPONENT):
    return amplitude * (np.asarray(temperature_nk, float) / 260.0) ** exponent


def reduced_t(temperature_nk, frequency_hz):
    return temperature_nk / axial_level_nk(frequency_hz)


# ----------------------------------------------------------------- GES slope
def ges_slope(y: float, t_reduced: float, alpha: float, step: float = 1e-3) -> float:
    """d[eps_internal/(kB T)]/dy for the GES model on 1D harmonic levels."""
    h = step * max(y, 1e-3)
    hot = level_sum_internal_energy((y + h) * t_reduced, t_reduced, alpha)
    cold = level_sum_internal_energy((y - h) * t_reduced, t_reduced, alpha)
    return (hot - cold) / (2 * h)


def aniso_slope(y: float, t_reduced: float, transverse: float, alpha: float,
                step: float = 1e-3) -> float:
    h = step * max(y, 1e-3)
    hot = anisotropic_axial_energy((y + h) * t_reduced, alpha, t_reduced, transverse)
    cold = anisotropic_axial_energy((y - h) * t_reduced, alpha, t_reduced, transverse)
    return (hot - cold) / (2 * h)


class SlopeInverter:
    """alpha from a slope. The GES slope is linear in alpha to high accuracy
    (d(slope)/d(alpha) = 1/2 exactly in the continuum), so two evaluations
    define the whole map and the Monte Carlo costs nothing."""

    def __init__(self, y: float, t_reduced: float, transverse: float | None = None):
        self.y, self.t = y, t_reduced
        if transverse is None:
            self.s0 = ges_slope(y, t_reduced, 1e-9)
            self.s1 = ges_slope(y, t_reduced, 1.0)
            self.s_mid = ges_slope(y, t_reduced, 0.5)
        else:
            self.s0 = aniso_slope(y, t_reduced, transverse, 1e-9)
            self.s1 = aniso_slope(y, t_reduced, transverse, 1.0)
            self.s_mid = aniso_slope(y, t_reduced, transverse, 0.5)
        self.linearity_error = abs(self.s_mid - 0.5 * (self.s0 + self.s1)) / max(
            abs(self.s1 - self.s0), 1e-30)

    def alpha(self, target):
        """Linear inversion. Returns values outside [0,1] rather than clipping,
        so falsifier F6 can see them."""
        return (np.asarray(target, float) - self.s0) / (self.s1 - self.s0)

    def leverage(self):
        """Full alpha = 0 -> 1 span of the slope, for decision rule R4."""
        return abs(self.s1 - self.s0)


# ------------------------------------------------------------------- the data
def _bracketed(text, key):
    return np.array([float(v) for v in re.search(rf"{key}\s*:\s*\[([^\]]*)\]", text).group(1).split(",")])


def load_n1d_mapping():
    text = (RAW / "FigS2a_N1D-Ntotal.txt").read_text()
    return _bracketed(text, "Ntotal"), _bracketed(text, "0.3V")


def load_fig2e():
    import openpyxl

    book = openpyxl.load_workbook(RAW / "Fig2e_tilde{epsilon}-N1D.xlsx", read_only=True)
    out = {}
    for sheet in book.sheetnames:
        for row in book[sheet].iter_rows(values_only=True):
            if row and str(row[0]).strip() == "N1D":
                out[int(sheet.replace("T=", "").replace("nK", ""))] = np.sort(
                    np.array([float(v) for v in row[1:] if v is not None]))
                break
    return out


def measured_slope(temperature_nk: int, frequency_hz: float):
    """Weighted linear fit of eps vs N_1D, converted to the dimensionless slope."""
    import pandas as pd

    frame = pd.read_csv(PROCESSED / f"fig2b_epsilon_ntotal__t_{temperature_nk}nk.csv").sort_values("n_avg")
    n_total = frame["n_avg"].to_numpy()
    fig2e = load_fig2e()
    if temperature_nk in fig2e and len(fig2e[temperature_nk]) == len(n_total):
        n_1d, source = fig2e[temperature_nk], "Fig2e"
    else:
        grid, curve = load_n1d_mapping()
        n_1d, source = np.interp(n_total, grid, curve), "FigS2a 0.3V"
    slope, _, slope_err = linear_slope_and_intercept(
        n_1d, frame["ε_avg"].to_numpy(), frame["ε_err"].to_numpy())
    scale = RECOIL_ENERGY_NK / axial_level_nk(frequency_hz)
    return float(slope * scale), float(slope_err * scale), float(n_1d.mean()), source


def yang_yang_slope(n_1d: float, temperature_nk: float, frequency_hz: float,
                    table: UniformThermodynamics | None = None) -> float:
    """Route A: the interacting-gas prediction of the same dimensionless slope."""
    if table is None:
        table = UniformThermodynamics(reduced_temperature_ll(temperature_nk),
                                      mu_max=3.0, mu_points=110)
    curvature = trap_curvature(frequency_hz)
    step = 0.05 * n_1d
    hot = trap_at_number(n_1d + step, table, curvature)[1]
    cold = trap_at_number(n_1d - step, table, curvature)[1]
    return reduced_t(temperature_nk, frequency_hz) * (hot - cold) / (2 * step)


def transverse_correction(alpha, temperature_nk):
    return np.asarray(alpha, float) / transverse_degeneracy_factor(temperature_nk) ** 2


# ---------------------------------------------------------------------------
# Rev 5 estimator -- calibration-free
#
# Both Fig2b observables are INTERNAL energy. In reduced form, y = N_1D/t:
#
#     f (y,a) = (a/4) y + F(y)/2      intercept, eps/(kB T)
#     f'(y,a) =  a/4    + F'(y)/2     slope,     d[eps/(kB T)]/dy
#
# Subtracting y f' from f cancels BOTH alpha and omega_z:
#
#     2 [ f - y f' ] = F(y) - y F'(y) = K(y)
#
# and for a straight-line fit eps(N) = a + bN, the quantity eps - N deps/dN IS
# the intercept a, exactly, at every N. So K_data = 2 a E_r/(kB T) depends only
# on the fitted intercept, E_r and T -- not on omega_z, not on alpha, and not on
# the N_total -> N_1D mapping, since rescaling N leaves the intercept untouched.
#
# K decreases monotonically from K -> 1 as y -> 0, so K <= 1 is equivalent to
# eps(0)/(kB T) <= 1/2, the Maxwell-Boltzmann limit the paper draws itself.
# K > 1 puts the data outside the exclusion family for EVERY alpha and EVERY
# trap frequency.
# ---------------------------------------------------------------------------

from thermodynamics import eos_universal_part as _F

K_DILUTE_LIMIT = 1.0


def _F_prime(y: float, step: float = 1e-5) -> float:
    return (_F(y + step) - _F(y - step)) / (2 * step)


def K_of_y(y: float) -> float:
    """K(y) = F(y) - y F'(y). Monotone decreasing, K -> 1 as y -> 0."""
    return _F(y) - y * _F_prime(y)


def y_from_K(k: float, y_max: float = 400.0):
    """Invert K. Returns None when k exceeds the dilute limit -- i.e. when the
    data lies outside the model family for every alpha and every omega_z."""
    lower = 1e-4
    if k >= K_of_y(lower):
        return None
    upper = y_max
    for _ in range(200):
        mid = 0.5 * (lower + upper)
        if K_of_y(mid) > k:
            lower = mid
        else:
            upper = mid
    return 0.5 * (lower + upper)


def K_from_intercept(intercept_recoil: float, temperature_nk: float) -> float:
    """K_data = 2 a E_r / (kB T). The paper's Fig2c is a/(kB T), so K = 2 x Fig2c."""
    return 2.0 * intercept_recoil * RECOIL_ENERGY_NK / temperature_nk


def rev5_invert(intercept_recoil: float, slope_recoil: float, n_bar: float,
                temperature_nk: float):
    """Rev 5 chain: K -> y -> omega_z -> alpha. omega_z is an OUTPUT.

    Returns a dict; alpha and omega_z are None when K exceeds the bound.
    """
    k = K_from_intercept(intercept_recoil, temperature_nk)
    y = y_from_K(k)
    if y is None:
        return {"K": k, "y": None, "omega_z_hz": None, "alpha": None,
                "feasible": False,
                "reason": "K > 1: outside the exclusion family for any alpha and any omega_z"}
    axial_level = y * temperature_nk / n_bar          # hbar w_z / kB, in nK
    omega = axial_level * 20.8366                     # Hz
    slope_reduced = slope_recoil * RECOIL_ENERGY_NK / axial_level
    alpha = 4.0 * (slope_reduced - 0.5 * _F_prime(y))
    return {"K": k, "y": y, "axial_level_nk": axial_level, "omega_z_hz": omega,
            "alpha": alpha, "feasible": True, "reason": ""}
