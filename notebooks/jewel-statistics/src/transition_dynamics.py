"""JWL_04B -- the transition layer, and the kinematics/dynamics diagnostic.

WHY THIS IS A SEPARATE LAYER. Statistical availability of a state does not imply
dynamical reachability. 4A stopped at the state count by contract ("NOT
implemented here, by contract: matrix elements, Fermi-golden-rule rates,
density-response weights"). That contract is discharged here, and the two
failure modes are kept apart:

    WRONG KINEMATICS   the required states, phase-space volume, conservation
                       conditions or statistical population cannot support the
                       observed behaviour.
    WRONG DYNAMICS     the states exist and are statistically accessible, but
                       the matrix elements are too weak to drive the transition.

They are reported as TWO numbers with two thresholds. They are never combined
into one goodness-of-fit score, because a single score cannot distinguish them
and the distinction is the diagnostic.

WHAT IS A THEOREM AND WHAT IS MEASURED (spec rev 8 section 5e.1, rule S14).

    For any HERMITIAN coupling V,  <h|V|p> = <p|V|h>*,  so |M_ph|^2 = |M_hp|^2
    identically. Microreversibility is automatic. Do not "test" it -- assert
    Hermiticity and move on.

    The KMS relation survives arbitrary Hermitian |M|^2 weighting:

        Omega~(u) = SUM_hp |M_hp|^2 theta_h (1-theta_p) delta(eps_p-eps_h-u)
        Omega~(-u) = e^{-u} Omega~(u)                    exactly, any spectrum

    What |M|^2 CAN change is the bound. With |M|^2 = exp[c' (eps_h+eps_p)/2k_BT],
    sup_u dlnOmega~/du = max(1/2, c'/2), so a saddle needs

        c' >= 2        a factor e^2 = 7.39 per k_B T of mean pair energy

    c' is therefore the measured number that decides whether the probe can move
    the saddle. That is falsifier G4 and rule S14.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from spectral_saddle import spectral_density


# ===========================================================================
# 1 - Hermitian couplings and their matrix elements
# ===========================================================================

def assert_hermitian(V: np.ndarray, tolerance: float = 1e-12) -> dict:
    """Hermiticity is the ASSUMPTION; |M|^2 symmetry is its consequence.

    Returns a report rather than raising, so the value is recorded.
    """
    V = np.asarray(V)
    residual = float(np.max(np.abs(V - V.conj().T))) if V.size else 0.0
    return {"hermitian": residual <= tolerance, "residual": residual,
            "tolerance": tolerance, "dimension": int(V.shape[0]) if V.ndim == 2 else 0}


def matrix_element_squared(V: np.ndarray) -> np.ndarray:
    """|<f|V|i>|^2 for every ordered pair. Symmetric whenever V is Hermitian."""
    V = np.asarray(V)
    return np.abs(V) ** 2


def exponential_coupling_weight(eps_h: np.ndarray, eps_p: np.ndarray,
                                T_reduced: float, c_prime: float) -> np.ndarray:
    """|M|^2 = exp[c' (eps_h + eps_p) / (2 k_B T)], the one-parameter family of
    rev 8 section 5e.1. c' is the growth rate per k_B T of mean pair energy.
    """
    mean_energy = 0.5 * (np.asarray(eps_h) + np.asarray(eps_p)) / float(T_reduced)
    return np.exp(np.clip(c_prime * mean_energy, -700.0, 700.0))


def measure_matrix_element_growth(eps_mean_over_T: np.ndarray,
                                  weight: np.ndarray) -> float:
    """c' = d ln|M|^2 / d[(eps_h+eps_p)/2k_BT], by least squares (rule S14)."""
    x = np.asarray(eps_mean_over_T, dtype=float).ravel()
    w = np.asarray(weight, dtype=float).ravel()
    good = np.isfinite(x) & np.isfinite(w) & (w > 0)
    if good.sum() < 3:
        return float("nan")
    return float(np.polyfit(x[good], np.log(w[good]), 1)[0])


# ===========================================================================
# 2 - The weighted excitation density and its KMS check
# ===========================================================================

@dataclass
class TransitionSpectrum:
    T_nK: float
    u: np.ndarray
    omega_unweighted: np.ndarray      # SUM theta_h (1-theta_p) rho rho delta(...)
    omega_weighted: np.ndarray        # the same with |M|^2
    c_prime_requested: float
    c_prime_measured: float
    delta_E_mean_nK: float
    delta_E2_nK2: float               # <Delta E^2>
    delta_E_var_nK2: float
    kms_residual_max: float
    kms_table: list = field(default_factory=list)
    metadata: dict = field(default_factory=dict)


def build_transition_spectrum(T_nK: float, n_1d: float, c_prime: float = 0.0,
                              u_grid: np.ndarray | None = None,
                              xi_cut: float = 60.0, k_points: int = 12001,
                              lambda_cut: float = 12.0,
                              momentum_points: int = 2001) -> TransitionSpectrum:
    """Omega~(u) on the real dressed band, with and without |M|^2.

    Delegates the quadrature to spectral_saddle.spectral_density, which already
    solves the two problems a naive construction hits: the piecewise-linear
    inversion k(e) that put a staircase into d lnOmega/du, and the band-bottom
    (e - e_min)^{-1/2} divergence. An earlier version of this function
    histogrammed a k_h x k_p grid into u bins instead; the aliasing gave
    sup_u dlnOmega/du = 902 at c' = 0, where the true value is -0.025. Do not
    reintroduce a histogram here.

    THE KMS CHECK IS NOT CIRCULAR. omega_occ carries theta_h (1-theta_p) and
    omega_rev carries theta_p (1-theta_h) -- the reverse process, integrated
    independently over the same pair set. Their ratio is e^{-u} pointwise, so
    the integrated ratio is a test the code can fail.

    CUTOFF, declared. For c' > 0 the weighted integrand has no convergent tail:
    the coupling grows as exp(c' xi/2) while (1 - theta) -> 1. xi_cut is
    therefore part of the DEFINITION of the weighted spectrum, not a numerical
    convenience, and the KMS residual it leaves is a property of that cutoff --
    measured at 6.2e-3 / 1.4e-2 / 2.2e-2 for xi_cut = 20 / 40 / 60 at c' = 2,
    and flat under k-grid refinement. Rev 8 section 5e.1 verified KMS under
    weighting to 1.6e-14 on a FINITE discrete ladder, where no tail exists; on
    the continuum band the statement needs the cutoff named.
    """
    if u_grid is None:
        u_grid = np.arange(0.0025, 20.0, 0.0025)
    sd = spectral_density(T_nK, n_1d, u_grid, lambda_cut=lambda_cut,
                          k_points=k_points, c_prime=c_prime, xi_cut=xi_cut,
                          momentum_points=momentum_points)
    sd0 = (sd if c_prime == 0.0 else
           spectral_density(T_nK, n_1d, u_grid, lambda_cut=lambda_cut,
                            k_points=k_points, c_prime=0.0, xi_cut=xi_cut,
                            momentum_points=momentum_points))

    u = np.asarray(u_grid, dtype=float)
    window = (u > 0.2) & (u < 8.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = sd.omega_rev[window] / sd.omega_occ[window]
    target = np.exp(-u[window])
    rel = np.abs(ratio / target - 1.0)
    worst = float(np.nanmax(rel)) if rel.size else float("nan")
    kms_rows = [{"u": float(uu), "omega_forward": float(f), "omega_reverse": float(r),
                 "ratio": float(r / f), "exp_minus_u": float(math.exp(-uu)),
                 "rel_error": float(abs((r / f) / math.exp(-uu) - 1.0))}
                for uu, f, r in ((probe,
                                  float(np.interp(probe, u, sd.omega_occ)),
                                  float(np.interp(probe, u, sd.omega_rev)))
                                 for probe in (0.5, 1.0, 2.0, 4.0))
                if f > 0]

    # Second moments under the THERMAL measure. The bare availability measure is
    # dominated by the band edge, which is a statement about lambda_cut rather
    # than about transitions, so e^{-u} is included and that is said out loud.
    weight = sd.omega_occ * np.exp(-u)
    norm = float(np.trapezoid(weight, u))
    mean_u = float(np.trapezoid(u * weight, u)) / norm
    mean_u2 = float(np.trapezoid(u ** 2 * weight, u)) / norm

    # c' measured back off the built spectrum rather than echoed from the input:
    # ln[Omega~(u)/Omega~_0(u)] = c' * u/2 + const, because the coupling
    # contributes exp(c'(xi_h + xi_p)/2) = exp(c'(2 xi_h + u)/2).
    fit_window = (u > 1.0) & (u < 6.0) & (sd.omega_occ > 0) & (sd0.omega_occ > 0)
    fit_quality = float("nan")
    if c_prime == 0.0:
        c_measured, fit_quality = 0.0, 1.0
    elif fit_window.sum() > 5:
        lhs = np.log(sd.omega_occ[fit_window] / sd0.omega_occ[fit_window])
        slope, intercept = np.polyfit(u[fit_window], lhs, 1)
        c_measured = 2.0 * float(slope)
        model = slope * u[fit_window] + intercept
        ss_res = float(np.sum((lhs - model) ** 2))
        ss_tot = float(np.sum((lhs - lhs.mean()) ** 2))
        fit_quality = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")
    else:
        c_measured = float("nan")

    return TransitionSpectrum(
        T_nK=float(T_nK), u=u,
        omega_unweighted=sd0.omega_occ, omega_weighted=sd.omega_occ,
        c_prime_requested=float(c_prime), c_prime_measured=c_measured,
        delta_E_mean_nK=mean_u * float(T_nK),
        delta_E2_nK2=mean_u2 * float(T_nK) ** 2,
        delta_E_var_nK2=(mean_u2 - mean_u ** 2) * float(T_nK) ** 2,
        kms_residual_max=worst, kms_table=kms_rows,
        metadata={"omega_reverse": sd.omega_rev, "omega_dos": sd.omega_dos,
                  "T_reduced": sd.T_reduced, "mu": sd.mu, "xi_cut": float(xi_cut),
                  "k_points": int(k_points), "lambda_cut": float(lambda_cut),
                  "mean_u": mean_u, "momentum_points": int(momentum_points),
                  "c_prime_fit_R2": fit_quality,
                  "c_prime_fit_note": (
                      "ln[Omega~/Omega~_0] is linear in u only while the xi_cut "
                      "tail is subdominant. A low R^2 means the recovered c' is "
                      "distorted by the cutoff, NOT that the coupling was applied "
                      "wrongly -- c_prime_requested is exact by construction. "
                      "Use find_saddle_threshold() for the S14 number.")})


def transition_intensity(spectrum: TransitionSpectrum) -> np.ndarray:
    """I_{i->f} proportional to |<f|V|i>|^2 times the density of final states.

    On the binned axis this is exactly omega_weighted(u): the |M|^2-weighted
    density of admissible final states at transfer u. Returned separately so the
    Fermi-golden-rule reading is explicit rather than implied.
    """
    return spectrum.omega_weighted


# ===========================================================================
# 3 - The two diagnostics, kept apart
# ===========================================================================

SADDLE_SLOPE_REQUIRED = 1.0     # d lnOmega/du must reach 1 for a saddle
C_PRIME_REQUIRED = 2.0          # |M|^2 growth needed to supply it (G4 / S14)


def log_slope(u: np.ndarray, omega: np.ndarray, edge_trim: int = 3) -> np.ndarray:
    good = omega > 0
    uu, oo = np.asarray(u)[good], np.asarray(omega)[good]
    if edge_trim > 0 and uu.size > 2 * edge_trim + 5:
        uu, oo = uu[edge_trim:-edge_trim], oo[edge_trim:-edge_trim]
    if uu.size < 5:
        return np.array([np.nan])
    return np.gradient(np.log(oo), uu, edge_order=2)


def kinematic_diagnostic(u: np.ndarray, omega: np.ndarray,
                         accessible_fraction: float | None = None) -> dict:
    """Can the state space support it at all?  margin = sup_u dlnOmega/du - 1.

    Negative margin means the required growth of the state count is not there:
    no choice of coupling strength fixes that, because |M|^2 multiplies the
    count rather than steepening the admissibility factor. This is the
    WRONG-KINEMATICS number.
    """
    slope = log_slope(u, omega)
    sup = float(np.nanmax(slope)) if np.isfinite(slope).any() else float("nan")
    return {
        "diagnostic": "kinematic",
        "sup_dlnOmega_du": sup,
        "required": SADDLE_SLOPE_REQUIRED,
        "margin": sup - SADDLE_SLOPE_REQUIRED,
        "sufficient": bool(sup >= SADDLE_SLOPE_REQUIRED),
        "accessible_fraction": accessible_fraction,
        "reading": ("state space supports the required growth"
                    if sup >= SADDLE_SLOPE_REQUIRED else
                    "state space CANNOT support the required growth"),
    }


def dynamic_diagnostic(c_prime_measured: float) -> dict:
    """Are the matrix elements strong enough?  margin = c' - 2.

    Negative margin means that even with the states present and populated, the
    coupling does not grow fast enough with pair energy to drive the transition.
    This is the WRONG-DYNAMICS number. It is reported separately and is NOT
    combined with the kinematic margin.
    """
    c = float(c_prime_measured)
    return {
        "diagnostic": "dynamic",
        "c_prime": c,
        "required": C_PRIME_REQUIRED,
        "margin": c - C_PRIME_REQUIRED,
        "sufficient": bool(np.isfinite(c) and c >= C_PRIME_REQUIRED),
        "growth_per_kBT": float(math.exp(c)) if np.isfinite(c) else float("nan"),
        "reading": ("coupling grows fast enough to move the bound"
                    if np.isfinite(c) and c >= C_PRIME_REQUIRED else
                    "coupling CANNOT move the bound"),
    }


def classify_failure(kinematic: dict, dynamic: dict) -> dict:
    """Name which of the two is missing. Never a single score.

    The four cases are distinct claims about the physics, and the point of
    keeping two numbers is that they can be read off independently.
    """
    k, d = bool(kinematic["sufficient"]), bool(dynamic["sufficient"])
    if k and d:
        verdict = "both sufficient"
    elif k and not d:
        verdict = "WRONG DYNAMICS -- states exist and are populated; coupling too weak"
    elif d and not k:
        verdict = "WRONG KINEMATICS -- coupling adequate; state space cannot support it"
    else:
        verdict = "BOTH INSUFFICIENT -- state space and coupling each fall short"
    return {
        "verdict": verdict,
        "kinematic_sufficient": k, "dynamic_sufficient": d,
        "kinematic_margin": kinematic["margin"],
        "dynamic_margin": dynamic["margin"],
        "note": ("If a saddle appears only once c' >= 2, it is a property of the "
                 "PROBE, not of the state count -- a response object, not a "
                 "thermodynamic one (falsifier G4)."),
    }


def find_saddle_threshold(T_nK: float, n_1d: float,
                          c_grid: np.ndarray | None = None,
                          u_grid: np.ndarray | None = None,
                          **kwargs) -> dict:
    """The S14 / G4 number: the c' at which sup_u dlnOmega~/du first reaches 1.

    Rev 8 section 5e.1 put the threshold at c' = 2 on a FLAT density of states.
    This measures it on the real Lieb-Liniger spectrum, where the 1D DOS falls
    as E^{-1/2} and therefore works against the coupling, so the threshold is
    expected slightly above 2.
    """
    if c_grid is None:
        c_grid = np.arange(0.0, 3.01, 0.25)
    rows = []
    for c in np.atleast_1d(np.asarray(c_grid, dtype=float)):
        spec = build_transition_spectrum(T_nK, n_1d, c_prime=float(c),
                                         u_grid=u_grid, **kwargs)
        kin = kinematic_diagnostic(spec.u, spec.omega_weighted)
        rows.append({"c_prime": float(c),
                     "growth_per_kBT": float(math.exp(c)),
                     "sup_dlnOmega_du": kin["sup_dlnOmega_du"],
                     "saddle": kin["sufficient"],
                     "kms_residual": spec.kms_residual_max})
    threshold = None
    for a, b in zip(rows[:-1], rows[1:]):
        if a["sup_dlnOmega_du"] < 1.0 <= b["sup_dlnOmega_du"]:
            span = b["sup_dlnOmega_du"] - a["sup_dlnOmega_du"]
            frac = (1.0 - a["sup_dlnOmega_du"]) / span if span else 0.0
            threshold = a["c_prime"] + frac * (b["c_prime"] - a["c_prime"])
            break
    return {"T_nK": float(T_nK), "table": rows,
            "c_prime_threshold": threshold,
            "flat_dos_reference": C_PRIME_REQUIRED,
            "note": ("A threshold above the flat-DOS value of 2 means the 1D DOS "
                     "is working against the coupling, as section 5b requires.")}
