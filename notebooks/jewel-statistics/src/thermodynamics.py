"""Thermodynamic helper functions for later Jewel notebooks."""

from __future__ import annotations


BOLTZMANN_CONSTANT_J_PER_K = 1.380649e-23


def beta_from_temperature_kelvin(temperature_kelvin: float) -> float:
    """Return inverse thermal energy ``1 / (k_B T)`` for SI-energy inputs."""

    if temperature_kelvin <= 0:
        raise ValueError("temperature_kelvin must be positive.")
    return 1.0 / (BOLTZMANN_CONSTANT_J_PER_K * temperature_kelvin)



# ---------------------------------------------------------------------------
# Equation of state for an ideal fractional-exclusion gas in a 1D harmonic trap
#
# Derived for JWL_M06 / JWL_06. Exact in the semiclassical limit, where the 1D
# harmonic trap has a constant density of states rho = 1 / (hbar omega).
#
# The Haldane-Wu relation
#
#     g ln w + (1 - g) ln(1 + w) = x,     n = 1 / (w + g),   x = beta(eps - mu)
#
# has the key property that its Jacobian cancels the occupation exactly:
#
#     dx = (g + w) / (w(1 + w)) dw   =>   n dx = dw / (w(1 + w)) = du,
#     u = ln(w / (1 + w))
#
# so the particle-number integral is independent of g:
#
#     N = t * (0 - u0) = -t u0,   t = k_B T / (hbar omega),   s = exp(u0)
#     => s = exp(-N / t)
#
# and, using x = -ln(1 - e^u) + g u,
#
#     E / (N k_B T) = (g / 2)(N / t) + F(N / t)
#     F(y) = ln(1 - e^-y) + [pi^2/6 - Li2(e^-y)] / y
#
# CONSEQUENCE, and it is the whole point of the notebook: g enters the energy
# per particle ONLY through the linear term (g/2)(N/t). Everything else is a
# universal, statistics-independent function. So g is carried entirely by the
# slope of E/N against N at fixed T -- which is what Fig2d measures.
#
# Verified against a direct sum over trap levels to 2.1e-10 at N ~ 2e4 with the
# midpoint convention eps_k = (k + 1/2) hbar omega. Under the convention
# eps_k = k hbar omega the closed form exceeds the level sum by exactly
# 1/(2t) = hbar omega / (2 k_B T) per particle, independent of g -- a constant
# offset that does not touch the slope, hence does not touch g.
# ---------------------------------------------------------------------------

import math

PI_SQUARED_OVER_SIX = math.pi**2 / 6.0


def dilogarithm(z: float) -> float:
    """Real dilogarithm Li2(z) for 0 <= z <= 1, to about 1e-15.

    Implemented directly rather than pulled from scipy: the project depends on
    numpy alone, and an EOS that needs a new dependency is an EOS that is
    harder to reproduce.
    """
    if z < 0.0 or z > 1.0:
        raise ValueError("dilogarithm is implemented for 0 <= z <= 1 only.")
    if z == 0.0:
        return 0.0
    if z == 1.0:
        return PI_SQUARED_OVER_SIX
    if z > 0.5:
        # reflection: Li2(z) = pi^2/6 - ln(z) ln(1-z) - Li2(1-z)
        return PI_SQUARED_OVER_SIX - math.log(z) * math.log1p(-z) - dilogarithm(1.0 - z)
    total = 0.0
    term = 1.0
    for k in range(1, 200):
        term *= z
        contribution = term / (k * k)
        total += contribution
        if contribution < 1e-18 * max(total, 1e-300):
            break
    return total


def eos_universal_part(y: float) -> float:
    """F(y), the statistics-independent part of E/(N k_B T). y = N / t."""
    if y <= 0.0:
        raise ValueError("y = N/t must be positive.")
    s = math.exp(-y)
    return math.log1p(-s) + (PI_SQUARED_OVER_SIX - dilogarithm(s)) / y


def eos_exclusion_part(y: float, g: float) -> float:
    """The entire g-dependence of E/(N k_B T): (g/2) y."""
    if not 0.0 <= g <= 1.0:
        raise ValueError("g must lie in [0, 1].")
    return 0.5 * g * y


def reduced_energy_per_particle(n_total: float, t_reduced: float, g: float) -> float:
    """E / (N k_B T) for an ideal FES gas in a 1D harmonic trap.

    n_total   -- N, total particle number
    t_reduced -- t = k_B T / (hbar omega)
    g         -- exclusion parameter in [0, 1]
    """
    y = n_total / t_reduced
    return eos_exclusion_part(y, g) + eos_universal_part(y)


def energy_per_particle_in_trap_quanta(n_total: float, t_reduced: float, g: float) -> float:
    """E / (N hbar omega). Same content, expressed in trap quanta."""
    return t_reduced * reduced_energy_per_particle(n_total, t_reduced, g)


def level_convention_offset(t_reduced: float) -> float:
    """Difference between the closed form and a level sum using eps_k = k hbar omega.

    closed_form - level_sum = 1 / (2 t), independent of g. Slope-preserving.
    """
    return 0.5 / t_reduced


def statistic_sensitive_slope(y: float, g: float) -> float:
    """d[E/(N k_B T)] / d(N/t), the quantity Fig2d probes.

    Equals g/2 plus a universal term, so a measured slope maps onto g with no
    other free parameter once the universal part is subtracted.
    """
    s = math.exp(-y)
    d_universal = (
        s / (1.0 - s)
        - (PI_SQUARED_OVER_SIX - dilogarithm(s)) / (y * y)
        - math.log1p(-s) / y
    )
    return 0.5 * g + d_universal


# ---------------------------------------------------------------------------
# Level-sum equation of state -- the Gate 4 fit model
#
# GATE4_PREREGISTRATION rev 2 section 2b: the closed form above converges only
# as O(1/t) and fails for g -> 0 at large y, so the likelihood is evaluated by
# direct summation over trap levels. Wei et al. give omega_z/2pi ~ 213 Hz, so
# hbar*omega_z/k_B ~ 10.2 nK and t = k_B T/(hbar omega_z) runs from about 25 at
# 260 nK to about 750 at 7680 nK -- squarely inside the regime where the closed
# form is not fit-grade.
#
# Levels: eps_k = (k + 1/2) hbar omega, the midpoint convention, which is the
# one the closed form reproduces exactly as t -> infinity.
# ---------------------------------------------------------------------------

import numpy as np

from haldane_wu import solve_haldane_wu_log_w


def _level_occupations(t_reduced, beta_mu, g, level_cap):
    k = np.arange(level_cap, dtype=float)
    reduced_levels = (k + 0.5) / t_reduced
    x = reduced_levels - beta_mu
    if g <= 0.0:
        # Bose-Einstein has no exclusion ceiling: mu must stay below the lowest
        # level or occupations go negative. Enforce it rather than returning
        # nonsense the caller has to detect downstream.
        ground = 0.5 / t_reduced
        if beta_mu >= ground:
            raise ValueError(
                f"beta*mu = {beta_mu} is at or above the ground level {ground} at g = 0; "
                "the Bose gas is unbounded there."
            )
        w = np.expm1(x)
    elif g >= 1.0:
        w = np.exp(x)
    else:
        w = np.exp(np.asarray(solve_haldane_wu_log_w(x, g), dtype=float))
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        occupation = 1.0 / (w + g)
    return reduced_levels, occupation


def _default_level_cap(t_reduced: float) -> int:
    """Enough levels that the tail is numerically dead.

    Occupancy at 40 k_B T above the chemical potential is ~1e-17, below double
    precision, so 40t is as good as 60t and costs a third less. This matters:
    the level sum is the inner loop of the Gate 4 Monte Carlo.
    """
    return int(max(2500, 40.0 * t_reduced))


def level_sum_state(t_reduced: float, beta_mu: float, g: float, level_cap: int | None = None):
    """Return (N, E_total/(N k_B T)) from a direct sum over trap levels."""
    cap = level_cap or _default_level_cap(t_reduced)
    reduced_levels, occupation = _level_occupations(t_reduced, beta_mu, g, cap)
    n_total = float(occupation.sum())
    if not np.isfinite(n_total) or n_total <= 0.0:
        raise ValueError(f"level sum did not converge: N = {n_total}")
    return n_total, float((reduced_levels * occupation).sum() / n_total)


def solve_beta_mu_for_number(n_target: float, t_reduced: float, g: float,
                             level_cap: int | None = None, iterations: int = 60) -> float:
    """N is strictly increasing in beta*mu, so bisect."""
    cap = level_cap or _default_level_cap(t_reduced)
    lower, upper = -200.0, 200.0
    if g <= 0.0:
        # ceiling set by the ground level, approached but never reached
        ground = 0.5 / t_reduced
        upper = ground - 1e-15 * max(1.0, abs(ground))
    for _ in range(iterations):
        mid = 0.5 * (lower + upper)
        if level_sum_state(t_reduced, mid, g, cap)[0] < n_target:
            lower = mid
        else:
            upper = mid
    return 0.5 * (lower + upper)


def level_sum_total_energy(n_total: float, t_reduced: float, g: float,
                           level_cap: int | None = None) -> float:
    """E_total/(N k_B T) at fixed particle number, by level sum.

    This is the trap TOTAL energy: kinetic plus trap potential.
    """
    cap = level_cap or _default_level_cap(t_reduced)
    beta_mu = solve_beta_mu_for_number(n_total, t_reduced, g, cap)
    return level_sum_state(t_reduced, beta_mu, g, cap)[1]


def level_sum_internal_energy(n_total: float, t_reduced: float, g: float,
                              level_cap: int | None = None) -> float:
    """E_internal/(N k_B T) -- the quantity Wei et al. Fig. 2b reports.

    Fig. 2b plots eps = eps_total - eps_V, the INTERNAL energy per particle,
    obtained from the momentum distribution as E = int n(k) k^2 dk / 2m. It
    excludes the trap potential.

    For any ideal gas in a harmonic trap the virial theorem gives
    <E_kin> = <E_pot> exactly, independent of the statistics, so

        E_internal = E_total / 2

    That factor is exact, not a fitted scale. Omitting it biases g by 2x.
    """
    return 0.5 * level_sum_total_energy(n_total, t_reduced, g, level_cap)


RECOIL_ENERGY_OVER_KB_NK = 703.06
"""E_r/k_B in nK for Li2 dimers at lambda = 1064 nm.

E_r = 2 pi^2 hbar^2/(m lambda^2), m = 2 x 6.0151228 u. Fig. 2b reports eps in
units of E_r, so eps_measured * RECOIL_ENERGY_OVER_KB_NK / T_nK is the
dimensionless E_internal/(N k_B T) the model predicts.
"""


def recoil_units_to_reduced(epsilon_in_recoil, temperature_nk):
    """Convert Fig. 2b's eps (in E_r) to E_internal/(N k_B T)."""
    return np.asarray(epsilon_in_recoil, dtype=float) * RECOIL_ENERGY_OVER_KB_NK / float(temperature_nk)


def transverse_degeneracy(temperature_nk, transverse_frequency_hz=6950.0):
    """D_perp = k_B T / (hbar omega_perp).

    The 1D reduction assumes the tubes are frozen in the transverse ground
    state, i.e. D_perp << 1. At omega_perp/2pi = 6.95 kHz, hbar omega_perp/k_B
    is about 334 nK, so D_perp exceeds 20 at the top of Wei et al.'s series.
    The 1D model is not defensible there and Gate 4 must state a temperature
    cut rather than fitting the whole range silently.
    """
    hbar, k_b = 1.054571817e-34, 1.380649e-23
    level_nk = hbar * 2.0 * np.pi * transverse_frequency_hz / k_b * 1e9
    return np.asarray(temperature_nk, dtype=float) / level_nk


# ---------------------------------------------------------------------------
# Anisotropic-trap generalization -- the model Gate 4 actually needs
#
# Wei et al. run ~3000 tubes with omega_perp/2pi = 6.95 kHz, so
# hbar*omega_perp/k_B ~ 334 nK and the transverse degeneracy
# D_perp = k_B T/(hbar omega_perp) exceeds 1 for FOURTEEN of the fifteen
# temperatures. The strictly-1D model above is defensible only at 260 nK.
#
# Levels:   eps_{k,n} = (k + 1/2) hbar w_z + (n + 1) hbar w_perp,
#           transverse degeneracy (n + 1)
#
# Each transverse mode is an independent 1D CHANNEL with reduced chemical
# potential m_n = beta*mu - (n+1)*Lam, present in (n+1) copies. The channel
# results carry over unchanged, because the Jacobian identity n dx = dw/(w(1+w))
# is indifferent to the density of states:
#
#     m_n = -g ln s + ln(1 - s)          <- solve for s in (0,1)
#     N_ch = t (-ln s)
#     I    = pi^2/6 - Li2(s) - g (ln s)^2 / 2
#     E_ch = m_n N_ch + t I              <- axial energy, already the midpoint
#                                           level sum, so no zero-point is added
#
# WHAT IS MEASURED. Fig. 2b's eps comes from the AXIAL momentum distribution,
# E = int n(k_z) k_z^2 dk_z / 2m. The virial theorem holds per degree of freedom
# in a harmonic trap, so the observable is half the axial energy per particle.
# The transverse direction never enters the energy directly; it enters only by
# redistributing particles among channels.
#
# Validated against the full discrete double sum over (k, n): worst relative
# disagreement 1.3e-4 at t = 25 (the lowest temperature), 5e-7 at t = 300,
# converging as O(1/t^2).
# ---------------------------------------------------------------------------

AXIAL_LEVEL_OVER_KB_NK = 10.23
"""hbar*omega_z/k_B in nK at omega_z/2pi = 213 Hz (Wei et al. Methods A).

The paper calibrates omega_z(u_ODT) = b1*sqrt(u + b2) but never states b1, b2
and never tabulates omega_z per run, so this is a reference point, not a fixed
value. Gate 4 treats t_T as a constrained nuisance, not a known constant.
"""

# --------------------------------------------------------------------------
# Transverse energy scales.  THESE ARE THREE DIFFERENT QUANTITIES that happen
# to share a number, which is exactly why they get conflated.  Use the name
# that matches the physics being written, never the one that matches the value.
#
#   level spacing            hbar*omega_perp            = 333.5 nK
#   2D ground-state energy   E_zp^(xy) = 2 x (1/2)hw    = 333.5 nK   <- equal by
#                                                                       coincidence
#   one radial dof           E_zp^(1dof) = (1/2)hw      = 166.8 nK
#
# The 2D isotropic oscillator has E_n = (n+1) hbar*omega_perp with degeneracy
# (n+1), n = 0,1,2,...  So its GROUND state already sits one full quantum above
# the trap bottom, and the level spacing equals the 2D zero-point energy.  That
# numerical accident is invisible in a plot and fatal in an argument.
#
# anisotropic_state() below implements the (n+1) convention on both counts: the
# same arange(1, cap+1) supplies the energy offset AND the multiplicity, which
# is correct for a 2D isotropic oscillator.  No physics change is implied here;
# this block exists so the symbols stop overloading.
TRANSVERSE_LEVEL_OVER_KB_NK = 333.5
"""hbar*omega_perp/k_B in nK at omega_perp/2pi = 6.95 kHz (Wei et al. Methods A).

LEVEL SPACING.  This is what D_perp = k_B T / hbar*omega_perp divides by, and
what sets the mode offsets in anisotropic_state().
"""

TRANSVERSE_ZERO_POINT_2D_OVER_KB_NK = 333.5
"""E_zp^(xy)/k_B = hbar*omega_perp/k_B: the GROUND-STATE energy of the two
degenerate radial degrees of freedom, 2 x (1/2)hbar*omega_perp.

Numerically equal to the level spacing above.  Different quantity.  Cite this
one when the statement is about an absolute energy floor; cite the level
spacing when the statement is about excitation.
"""

TRANSVERSE_ZERO_POINT_1DOF_OVER_KB_NK = 166.775
"""E_zp^(1dof)/k_B = (1/2)hbar*omega_perp/k_B, ONE radial degree of freedom.

Against this scale k_B T / E_zp^(1dof) = 2 D_perp, so thermal energy exceeds
the single-dof zero point at T = 166.8 nK, not 333.6 nK.  The 260 nK point sits
at 1.56 on that ratio and 0.78 on D_perp -- above one threshold and below the
other.  Whichever is quoted, the code must name which.
"""


def _channel_log_s(reduced_mu: float, g: float, iterations: int = 300):
    """Solve m = -g*v + log1p(-exp(v)) for v = ln s, v < 0.

    Bisecting in log space rather than in s: the physical variable downstream is
    u0 = ln s, and s itself underflows for a channel far above the chemical
    potential, which is exactly where a deeply populated trap puts most modes.
    Returns None when the channel is unpopulated (Bose above its edge).
    """
    if g <= 0.0:
        if reduced_mu >= 0.0:
            return None  # Bose: mu must sit below the channel edge
        return math.log1p(-math.exp(reduced_mu))
    lower, upper = -745.0, -1e-13   # exp(-745) is the double-precision floor
    if -g * lower + math.log1p(-math.exp(lower)) < reduced_mu:
        # mu sits above everything this branch can resolve: the channel is
        # enormously occupied, NOT empty. Returning the floor keeps N monotone
        # in mu, which the bracketing solver above depends on.
        return lower
    for _ in range(iterations):
        mid = 0.5 * (lower + upper)
        if -g * mid + math.log1p(-math.exp(mid)) > reduced_mu:
            lower = mid
        else:
            upper = mid
    return 0.5 * (lower + upper)


def anisotropic_state(reduced_mu: float, g: float, t_reduced: float,
                      transverse_reduced: float, mode_cap: int | None = None):
    """Return (N, axial kinetic energy per particle / k_B T).

    reduced_mu          -- beta*mu
    t_reduced           -- t = k_B T / (hbar omega_z)
    transverse_reduced  -- Lam = hbar omega_perp / (k_B T) = 1 / D_perp

    Vectorised over transverse modes. At D_perp ~ 12 there are several hundred
    populated modes, and solving each with its own Python-level bisection is
    what made the first version unusable inside a Monte Carlo.
    """
    if mode_cap is None:
        # a channel is empty once its offset sits ~30 kB T above mu
        mode_cap = int(max(4, (30.0 + max(reduced_mu, 0.0)) / max(transverse_reduced, 1e-6) + 2))
        mode_cap = min(mode_cap, 20000)

    # For the 2D isotropic transverse oscillator, level n has energy
    # (n+1) hbar*omega_perp AND multiplicity (n+1).  One array, two roles --
    # kept as one name because they are the same integer, flagged because they
    # are not the same quantity.  Index 1 is the transverse GROUND state, whose
    # energy is E_zp^(xy) = hbar*omega_perp, not zero.
    level_index = np.arange(1, mode_cap + 1, dtype=float)   # energy, in hbar*omega_perp
    degeneracy = level_index                                 # multiplicity, dimensionless
    mu_n = reduced_mu - level_index * transverse_reduced

    if g <= 0.0:
        live = mu_n < 0.0
        u0 = np.full(mode_cap, -1e-300)
        u0[live] = np.log1p(-np.exp(mu_n[live]))
    else:
        # bisect v = ln s in [-745, 0) for all modes at once; RHS is decreasing
        lower = np.full(mode_cap, -745.0)
        upper = np.full(mode_cap, -1e-13)
        for _ in range(200):
            mid = 0.5 * (lower + upper)
            rhs = -g * mid + np.log1p(-np.exp(mid))
            hit = rhs > mu_n
            lower = np.where(hit, mid, lower)
            upper = np.where(hit, upper, mid)
        u0 = 0.5 * (lower + upper)

    n_channel = t_reduced * (-u0)
    s = np.exp(u0)
    integral = PI_SQUARED_OVER_SIX - _dilogarithm_array(s) - 0.5 * g * u0 * u0
    e_channel = mu_n * n_channel + t_reduced * integral

    n_total = float((degeneracy * n_channel).sum())
    axial = float((degeneracy * e_channel).sum())
    if n_total <= 0.0:
        raise ValueError("anisotropic level sum produced no particles")
    return n_total, 0.5 * axial / n_total


def _dilogarithm_array(z):
    """Vectorised Li2 on [0, 1], matching dilogarithm() to ~1e-15."""
    z = np.asarray(z, dtype=float)
    out = np.zeros_like(z)
    high = z > 0.5
    low = ~high & (z > 0.0)
    if np.any(low):
        zz = z[low]
        total = np.zeros_like(zz)
        term = np.ones_like(zz)
        for k in range(1, 200):
            term = term * zz
            total = total + term / (k * k)
        out[low] = total
    if np.any(high):
        zz = z[high]
        w = 1.0 - zz
        total = np.zeros_like(w)
        term = np.ones_like(w)
        for k in range(1, 200):
            term = term * w
            total = total + term / (k * k)
        out[high] = PI_SQUARED_OVER_SIX - np.log(zz) * np.log1p(-zz) - total
    out[z >= 1.0] = PI_SQUARED_OVER_SIX
    return out


def anisotropic_axial_energy(n_target: float, g: float, t_reduced: float,
                             transverse_reduced: float, iterations: int = 200) -> float:
    """Axial kinetic energy per particle, in k_B T, at fixed particle number."""
    lower = -400.0 * max(1.0, transverse_reduced)
    upper = (transverse_reduced - 1e-12) if g <= 0.0 else 400.0 * max(1.0, transverse_reduced)
    for _ in range(iterations):
        mid = 0.5 * (lower + upper)
        try:
            n_here = anisotropic_state(mid, g, t_reduced, transverse_reduced)[0]
        except ValueError:
            n_here = 0.0
        if n_here < n_target:
            lower = mid
        else:
            upper = mid
    return anisotropic_state(0.5 * (lower + upper), g, t_reduced, transverse_reduced)[1]
