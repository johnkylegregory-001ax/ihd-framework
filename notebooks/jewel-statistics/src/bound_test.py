"""JWL_04A -- the one-sided Maxwell-Boltzmann bound test.

WHAT THIS REPLACES.  GATE4_PREREGISTRATION rev 5 section 2a asserts that for a
straight-line fit eps = a + b N the quantity eps - N deps/dN IS the intercept a,
exactly, and then feeds that intercept to the identity

    2 [ f(y) - y f'(y) ]  =  F(y) - y F'(y)  =  K(y).

The identity is a TANGENT construction: f' is the derivative of the true eps at
the point of evaluation.  A least-squares line supplies a SECANT slope averaged
over the fit window, and the two agree only as the window shrinks to zero.  The
Wei windows span a factor of ~7 in y, so they do not agree; measured bias runs
+0.02 to +0.13 in K (outputs/logs/JWL_04_postrun_diagnostics.json, diagnostic 3).

WHAT SURVIVES.  The bias is signed, and it is signed the safe way:

    K is monotone decreasing  =>  K' = -y F'' < 0  =>  F is convex
    a chord of a convex function, extrapolated below its window, lies BELOW it
    alpha enters f as (alpha/4) y, a line through the origin, so it adds
        exactly zero to the intercept and cannot lift it
    =>  2a < K(0) = 1  for EVERY window, EVERY weighting, EVERY alpha

So the model family cannot produce a secant intercept above 1.  K_secant > 1 is
a valid falsifier; K_secant < 1 is evidence of nothing.  This module implements
that one-sided test and nothing else -- no inversion, no y, no omega_z, no alpha.

BLIND STATUS: OPEN.  Authored after exposure E4 (outputs/logs/BLIND_EXPOSURE_E4.json).
Fig3b1 was read; Fig3b2 remains sealed.  Results derived here carry the OPEN label.
"""

from __future__ import annotations

import math
import re
from pathlib import Path

import numpy as np

from thermodynamics import (eos_universal_part as F,
                            TRANSVERSE_LEVEL_OVER_KB_NK,
                            TRANSVERSE_ZERO_POINT_2D_OVER_KB_NK,
                            TRANSVERSE_ZERO_POINT_1DOF_OVER_KB_NK)
from wei_replication import RECOIL_ENERGY_NK

PROJECT_ROOT = Path(__file__).resolve().parents[1]
RAW = PROJECT_ROOT / "data" / "raw" / "wei_2026" / "extracted" / "origin_data"
PROCESSED = PROJECT_ROOT / "data" / "processed" / "wei_2026"

SEALED = ("Fig3b1", "Fig3b2")

# The rev 5 primary domain was cut at T < T_TG = 4000 nK because the INVERSION
# needed a Tonks-regime justification.  The bound test needs only E_r and T, so
# 04A runs the full published series.
ALL_TEMPERATURES = (260, 525, 840, 1330, 1680, 2607, 3102, 3911, 4233,
                    4939, 5468, 6043, 6678, 7129, 7680)
REV5_PRIMARY_DOMAIN = ALL_TEMPERATURES[:8]


def _guard(path: Path) -> Path:
    """Refuse to open a sealed file. E4 happened because no such guard existed."""
    if any(tag in path.name for tag in SEALED):
        raise PermissionError(
            f"{path.name} is sealed under the blind protocol and must not be read here.")
    return path


# ----------------------------------------------------------------- fitting
def weighted_line_fit(x, y, y_err):
    """Weighted straight line, returning slope, intercept and BOTH errors.

    wei_replication.linear_slope_and_intercept returns only slope_err; the bound
    test needs sigma on the intercept, so the full covariance is computed here
    rather than by patching a function five other call sites depend on.
    """
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    w = 1.0 / np.asarray(y_err, float) ** 2
    s_w, s_x = w.sum(), (w * x).sum()
    s_y, s_xx = (w * y).sum(), (w * x * x).sum()
    s_xy = (w * x * y).sum()
    det = s_w * s_xx - s_x * s_x
    slope = (s_w * s_xy - s_x * s_y) / det
    intercept = (s_xx * s_y - s_x * s_xy) / det
    return {
        "slope": float(slope),
        "intercept": float(intercept),
        "slope_err": float(math.sqrt(s_w / det)),
        "intercept_err": float(math.sqrt(s_xx / det)),
        "cov_slope_intercept": float(-s_x / det),
        "n_points": int(x.size),
    }


def load_fig2b(temperature_nk: int):
    """N_1D, eps (recoil units), eps_err for one temperature."""
    import pandas as pd
    from gate4 import load_fig2e, load_n1d_mapping

    path = _guard(PROCESSED / f"fig2b_epsilon_ntotal__t_{temperature_nk}nk.csv")
    frame = pd.read_csv(path).sort_values("n_avg")
    n_total = frame["n_avg"].to_numpy()
    fig2e = load_fig2e()
    if temperature_nk in fig2e and len(fig2e[temperature_nk]) == len(n_total):
        n_1d, source = fig2e[temperature_nk], "Fig2e"
    else:
        grid, curve = load_n1d_mapping()
        n_1d, source = np.interp(n_total, grid, curve), "FigS2a 0.3V"
    return n_1d, frame["ε_avg"].to_numpy(), frame["ε_err"].to_numpy(), source


def load_fig2c():
    """Their published intercepts eps(0)/(kB T) and errors, by temperature."""
    text = _guard(RAW / "Fig2c_interval.txt").read_text()

    def grab(tag):
        m = re.search(rf"^{tag}:\s*\[(.*?)\]", text, re.S | re.M)
        return [float(v) for v in m.group(1).replace("\n", " ").split(",")]

    return dict(zip([int(t) for t in grab("T")], zip(grab("y"), grab("yerror"))))


# ----------------------------------------------------------------- the test
def K_secant(temperature_nk: int, temperature_err_nk: float = 0.0, draws: int = 4000,
             seed: int = 4):
    """K = 2 a E_r/(kB T) from our own weighted fit, with a Monte Carlo sigma.

    The intercept and T are drawn; nothing else enters, which is the whole point
    of the construction -- no N_1D calibration, no omega_z, no alpha.
    """
    n_1d, eps, eps_err, source = load_fig2b(temperature_nk)
    fit = weighted_line_fit(n_1d, eps, eps_err)
    scale = 2.0 * RECOIL_ENERGY_NK
    k = fit["intercept"] * scale / temperature_nk

    rng = np.random.default_rng(seed + temperature_nk)
    a = rng.normal(fit["intercept"], fit["intercept_err"], draws)
    t = (rng.normal(temperature_nk, temperature_err_nk, draws)
         if temperature_err_nk > 0 else np.full(draws, float(temperature_nk)))
    sample = a * scale / t
    return {
        "T_nK": int(temperature_nk),
        "K": float(k),
        "sigma_K": float(sample.std()),
        "intercept": fit["intercept"],
        "intercept_err": fit["intercept_err"],
        "slope": fit["slope"],
        "slope_err": fit["slope_err"],
        "n_points": fit["n_points"],
        "N_1D_range": [float(n_1d.min()), float(n_1d.max())],
        "n1d_source": source,
    }


def verdict(k: float, sigma_k: float):
    """The one-sided call. Only 'outside' is informative; 'inside' is not evidence."""
    if sigma_k > 0 and k > 1.0 + 2.0 * sigma_k:
        return "OUTSIDE_FAMILY"
    if k > 1.0:
        return "ABOVE_BOUND_NOT_SIGNIFICANT"
    return "INSIDE_BOUND_UNINFORMATIVE"


# -------------------------------------------------- the licensing certificate
def convexity_certificate(n_windows: int = 40, n_alpha: int = 5, seed: int = 4):
    """Numerically certify max(2a) < 1 over windows, weightings and alpha.

    This is what licenses the one-sided reading. If it ever returns a maximum at
    or above 1, the test in this module is invalid and must not be reported.
    """
    rng = np.random.default_rng(seed)
    worst, arg = -np.inf, None
    for lo in np.geomspace(0.01, 20.0, n_windows):
        for hi in np.geomspace(lo * 1.05, lo * 1.05 + 60.0, n_windows):
            y = np.linspace(lo, hi, 12)
            base = np.array([F(v) for v in y]) / 2.0
            for alpha in np.linspace(0.0, 1.0, n_alpha):
                f = (alpha / 4.0) * y + base
                for trial in range(2):
                    w = np.ones_like(y) if trial == 0 else rng.uniform(0.1, 10.0, y.size)
                    A = np.vstack([np.ones_like(y), y]).T
                    W = np.diag(w)
                    a, _ = np.linalg.solve(A.T @ W @ A, A.T @ W @ f)
                    if 2 * a > worst:
                        worst, arg = float(2 * a), (float(lo), float(hi), float(alpha))
    return {
        "max_secant_2a": worst,
        "bound_K0": 1.0,
        "margin": 1.0 - worst,
        "attained_at": {"y_lo": arg[0], "y_hi": arg[1], "alpha": arg[2]},
        "certified": bool(worst < 1.0),
        "note": ("A chord of the convex F, extrapolated to y=0, lies strictly below "
                 "F(0)=1. alpha rides on a line through the origin and adds nothing "
                 "to the intercept. The maximum is approached only as the window "
                 "collapses toward y=0, which is the vanishing-window limit in which "
                 "secant and tangent coincide."),
    }


# ------------------------------------------------------ energy bookkeeping
def transverse_scales(temperature_nk: float):
    """The three transverse energy scales, kept apart on purpose.

    Level spacing and E_zp^(xy) are numerically equal (333.5 nK) and are not the
    same quantity; E_zp^(1), one radial degree of freedom, is half that.
    """
    return {
        "T_nK": float(temperature_nk),
        "level_spacing_nK": TRANSVERSE_LEVEL_OVER_KB_NK,
        "E_zp_xy_nK": TRANSVERSE_ZERO_POINT_2D_OVER_KB_NK,
        "E_zp_1dof_nK": TRANSVERSE_ZERO_POINT_1DOF_OVER_KB_NK,
        "D_perp": temperature_nk / TRANSVERSE_LEVEL_OVER_KB_NK,
        "kT_over_Ezp_1dof": temperature_nk / TRANSVERSE_ZERO_POINT_1DOF_OVER_KB_NK,
        "g_perp": 1.0 - math.exp(-temperature_nk / TRANSVERSE_LEVEL_OVER_KB_NK),
    }
