"""The frozen 4A candidate partition object, and its 4B closure tests.

THIS MODULE DOES NOT DEFINE A PARTITION FUNCTION. It consumes the one 4A froze:

    Z_J = INT dGamma exp[-S_J(Gamma; T, g)]        the Weighted Accessibility
                                                   Phase Space Integral (WAPSI)
    S_J(Gamma) = beta H(Gamma) + D_J(Gamma)
    D_J        = -ln A_g(Gamma, T)
    A_g        = 1 - exp(-k_B T / Delta E) = 1 - e^{-1/u},  u = beta Delta E

so that equivalently Z_J = INT dGamma A_g e^{-beta H}, with the reference object

    Z_0 = INT dGamma e^{-beta H},      f_acc = Z_J / Z_0.

`dressed_accessibility.accessibility_summary` is the implementation 4A executed;
`outputs/tables/JWL_04A_accessibility_summary.csv` holds its frozen values, and
`reproduce_frozen_4a()` below checks this module against them rather than
against itself.

THREE REPRESENTATIONS OF THE SAME OBJECT, cross-checked in `representations()`:

    phase space   Z_J = SUM_Gamma A_g e^{-beta H}
    energy space  Z_J = INT dE Omega_J(E, g) e^{-beta E}
    spectral      Z_J = SUM_n a_n(g) e^{-beta E_n}

They are exact rearrangements of one another because A_g depends on Gamma only
through Delta E, so the accessibility folds into the density of states:
Omega_J(E, g) = A_g(E) W(E), with W the dressed pair measure density.

THE CLOSURE CHAIN, in the order 4A established and 4B must follow:

    Omega_J -> S_acc -> Phi_J -> E_s -> P_J(E) -> Z_J -> U_J -> S_J -> C_J

`S_acc = ln Omega_J` is the accessible entropy, `Phi_J(u) = u - ln Omega_J(u)` the
large-deviation exponent whose stationary point E_s would dominate Z_J, and
`P_J(E) = Omega_J e^{-beta E}/Z_J` the canonical Jewel energy distribution.

NOTE ON TWO DISTINCT ACTIONS, because the symbols collide. 4A's
`action_curve(u) = u - ln(1 - e^{-1/u})` is S_J for a SINGLE Gamma -- the
integrand's exponent. Phi_J(u) here is the exponent of the ENERGY-space integral
after the density of states has been folded in. Both are reported; they are not
the same function and neither is a typo for the other.

PROMOTION GATE. Z_J stays the candidate object -- the WAPSI -- unless all four
of these hold, and `promotion_gate()` returns them individually:
    1. the thermodynamic identities close;
    2. the explicit T-dependence of A_g is handled correctly;
    3. the Bose and Fermi endpoint limits are recovered;
    4. the phase-space, energy-space, spectral and saddle representations agree.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from spectral_saddle import spectral_density
from dressed_accessibility import (
    ParticleHoleCloud,
    accessibility_summary,
    bounded_accessibility,
    build_yang_yang_state,
    construct_particle_hole_cloud,
    solve_dressed_spectrum,
)

# 4A built its clouds on a 200-point grid. Reproducing the frozen numbers needs
# the same grid, so this is the default here and is stated rather than assumed.
CLOUD_POINTS_4A = 200
K_B = 1.380649e-23


# ===========================================================================
# 1 - the frozen object
# ===========================================================================

@dataclass
class WAPSI:
    """One temperature's candidate object, in every representation 4A defined."""
    T_nK: float
    n_1d: float
    cloud: ParticleHoleCloud
    A_g: np.ndarray               # accessibility weight, per Gamma
    D_J: np.ndarray               # -ln A_g, per Gamma
    S_J_gamma: np.ndarray         # beta H + D_J, per Gamma
    u: np.ndarray                 # energy grid, u = beta Delta E
    Omega_J: np.ndarray           # accessible Jewel DOS, density in u
    Omega_0: np.ndarray           # the same without A_g
    Z_J_phase_space: float        # frozen 4A cloud sum
    Z_0_phase_space: float
    Z_J_energy: float             # same integral, smooth quadrature
    Z_0_energy: float
    metadata: dict = field(default_factory=dict)

    @property
    def f_acc(self) -> float:
        """f_acc from the CONVERGED energy-space form. See f_acc_cloud."""
        return self.Z_J_energy / self.Z_0_energy if self.Z_0_energy > 0 else float("nan")

    @property
    def f_acc_cloud(self) -> float:
        """f_acc as the frozen 4A 200-point cloud sum computed it."""
        return (self.Z_J_phase_space / self.Z_0_phase_space
                if self.Z_0_phase_space > 0 else float("nan"))

    @property
    def D_eff(self) -> float:
        "D_eff = -ln f_acc, so that Delta F_J = F_J - F_0 = k_B T D_eff."
        f = self.f_acc
        return -math.log(f) if f > 0 else float("inf")


def build_wapsi(T_nK: float, n_1d: float, u_grid: np.ndarray | None = None,
                points: int = CLOUD_POINTS_4A, momentum_points: int = 1201,
                k_points: int = 12001, lambda_cut: float = 12.0) -> WAPSI:
    """Build the frozen 4A object, in the phase-space AND energy representations.

    TWO QUADRATURES OF ONE INTEGRAL, and the difference between them matters.

    The phase-space form is exactly what 4A executed: `accessibility_summary`'s
    Z_J_state, a Riemann sum of A_g e^{-beta H} over a 200 x 200 cloud. It is
    NOT converged. At 840 nK, f_acc reads 0.7345 / 0.7312 / 0.7540 / 0.7762 /
    0.7849 / 0.7867 at 100 / 150 / 200 / 300 / 400 / 600 cloud points, and just
    NINE pairs of 19878 carry half of Z_J -- near-diagonal pairs where
    Delta E -> 0, so A_g -> 1 and e^{-beta H} -> 1 while every other pair is
    suppressed. The frozen 200-point value therefore sits about 6% low.

    The energy-space form integrates the SAME object,
    Z_J = INT dE Omega_J(E,g) e^{-beta E}, using the exact 1-D quadrature that
    `spectral_saddle.spectral_density` already builds for Omega_occ -- the one
    that was written to defeat the band-bottom (E - E_min)^{-1/2} divergence and
    the k(e) inversion staircase. It gives f_acc = 0.801064, stable to 1e-6
    under refinement of k_points, lambda_cut and u_max. This is not a different
    object; it is the same integral, done properly.

    NORMALISATION. The cloud measure carries dk^2 and the quadrature carries
    T dk_h, so the two differ by a fixed overall constant. Every
    normalisation-independent quantity agrees -- f_acc, D_eff, P_J(E), U, C_J,
    and entropy DIFFERENCES. Absolute F and absolute S carry the usual additive
    constant of a classical continuous phase space and are reported as such.
    """
    state = build_yang_yang_state(T_nK, n_1d, momentum_points=momentum_points)
    spectrum = solve_dressed_spectrum(state)
    cloud = construct_particle_hole_cloud(spectrum, points=points)
    A_g = bounded_accessibility(cloud)
    summary = accessibility_summary(cloud, A_g)

    measure = np.nan_to_num(cloud.measure)
    Ag = np.nan_to_num(A_g)
    valid = np.isfinite(cloud.delta_E_nK) & (cloud.delta_E_nK > 0.0) & (measure > 0)
    u_pair = np.where(valid, cloud.delta_E_nK / float(T_nK), np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        D_J = -np.log(np.clip(Ag, 1e-300, 1.0))
    S_J_gamma = np.where(valid, u_pair + D_J, np.nan)

    if u_grid is None:
        u_grid = np.arange(0.0025, 40.0, 0.0025)
    u_grid = np.asarray(u_grid, dtype=float)

    sd = spectral_density(T_nK, n_1d, u_grid, lambda_cut=lambda_cut,
                          k_points=k_points, momentum_points=momentum_points)
    A_of_u = 1.0 - np.exp(-np.clip(1.0 / u_grid, 0.0, 700.0))
    Omega_0 = sd.omega_occ                     # dressed pair DOS
    Omega_J = Omega_0 * A_of_u                 # accessible Jewel DOS

    boltz = np.exp(-u_grid)
    Z_J_energy = float(np.trapezoid(Omega_J * boltz, u_grid))
    Z_0_energy = float(np.trapezoid(Omega_0 * boltz, u_grid))

    return WAPSI(
        T_nK=float(T_nK), n_1d=float(n_1d), cloud=cloud, A_g=Ag, D_J=D_J,
        S_J_gamma=S_J_gamma, u=u_grid, Omega_J=Omega_J, Omega_0=Omega_0,
        Z_J_phase_space=float(summary["Z_J_state"]),
        Z_0_phase_space=float(summary["Z_0"]),
        Z_J_energy=Z_J_energy, Z_0_energy=Z_0_energy,
        metadata={"P_J_kin": summary["P_J_kin"], "P_0_kin": summary["P_0_kin"],
                  "P_fraction": summary["P_fraction"],
                  "valid_pairs": int(valid.sum()),
                  "cloud_points": int(points),
                  "momentum_points": int(momentum_points),
                  "k_points": int(k_points), "lambda_cut": float(lambda_cut),
                  "u_window": [float(u_grid[0]), float(u_grid[-1])],
                  "A_of_u": A_of_u,
                  "note": summary["note"]})


def cloud_convergence(T_nK: float, n_1d: float,
                      point_grid=(100, 150, 200, 300, 400, 600)) -> list[dict]:
    """Is the frozen phase-space sum converged in the cloud grid? Measured."""
    state = build_yang_yang_state(T_nK, n_1d, momentum_points=1201)
    spectrum = solve_dressed_spectrum(state)
    rows = []
    for p in point_grid:
        cloud = construct_particle_hole_cloud(spectrum, points=int(p))
        Ag = bounded_accessibility(cloud)
        s = accessibility_summary(cloud, Ag)
        m = np.nan_to_num(cloud.measure)
        contrib = m * np.nan_to_num(Ag) * np.exp(
            -np.clip(np.nan_to_num(cloud.delta_E_nK) / float(T_nK), 0.0, 700.0))
        flat = np.sort(contrib.ravel())[::-1]
        cum = np.cumsum(flat) / max(s["Z_J_state"], 1e-300)
        rows.append({"cloud_points": int(p),
                     "valid_pairs": int(cloud.metadata["valid_pairs"]),
                     "Z_J": float(s["Z_J_state"]), "Z_0": float(s["Z_0"]),
                     "f_acc": float(s["f_acc"]),
                     "top_pair_share": float(flat[0] / max(s["Z_J_state"], 1e-300)),
                     "pairs_for_half": int(np.searchsorted(cum, 0.5)) + 1,
                     "pairs_for_99pc": int(np.searchsorted(cum, 0.99)) + 1})
    return rows


def reproduce_frozen_4a(frozen_csv_rows, tolerance: float = 1e-9,
                        u_grid: np.ndarray | None = None,
                        k_points: int = 6001) -> list[dict]:
    """Check this module against the frozen 4A table, not against itself."""
    if u_grid is None:
        u_grid = np.arange(0.01, 40.0, 0.01)
    rows = []
    for row in frozen_csv_rows:
        w = build_wapsi(float(row["T_nK"]), float(row["N_1D_mean"]),
                        u_grid=u_grid, k_points=k_points)
        rows.append({
            "T_nK": float(row["T_nK"]),
            "f_acc_frozen": float(row["f_acc"]),
            "f_acc_rebuilt_cloud": w.f_acc_cloud,
            "f_acc_energy_space": w.f_acc,
            "f_acc_abs_error": abs(w.f_acc_cloud - float(row["f_acc"])),
            "Z_J_frozen": float(row["Z_J_state"]),
            "Z_J_rebuilt": w.Z_J_phase_space,
            "Z_J_rel_error": abs(w.Z_J_phase_space - float(row["Z_J_state"]))
                             / max(abs(float(row["Z_J_state"])), 1e-300),
            "within_tolerance": abs(w.f_acc_cloud - float(row["f_acc"])) <= tolerance,
        })
    return rows


# ===========================================================================
# 2 - the three representations, and the saddle that is not there
# ===========================================================================

def representations(w: WAPSI, n_levels: int = 400) -> dict:
    """Phase-space, energy-space, spectral and saddle forms of the SAME Z_J.

    The energy-space and spectral forms are exact rearrangements of one another:
    A_g depends on Gamma only through Delta E, so the accessibility folds into
    the density of states and the spectral sum is just the energy integral on a
    coarser mesh. Their residual is binning error.

    The phase-space form is compared as a RATIO (f_acc), because the cloud sum
    and the quadrature carry different measure normalisations. That residual is
    not binning error -- it is the cloud sum's lack of convergence, and
    `cloud_convergence()` quantifies it.
    """
    boltz = np.exp(-w.u)
    Z_energy = float(np.trapezoid(w.Omega_J * boltz, w.u))

    # spectral sum: discrete levels E_n with accessibility weights a_n(g)
    edges = np.linspace(w.u[0], w.u[-1], n_levels + 1)
    centres = 0.5 * (edges[1:] + edges[:-1])
    widths = np.diff(edges)
    # a_n = INT_bin Omega_J du, by mass-conserving accumulation. Integrating each
    # bin with trapezoid over the points strictly inside it silently DROPS mass
    # once a bin holds fewer than two grid points, which made the spectral
    # residual grow with level count instead of shrinking.
    du_grid = np.gradient(w.u)
    a_n, _ = np.histogram(w.u, bins=edges, weights=w.Omega_J * du_grid)
    Z_spectral = float(np.sum(a_n * np.exp(-centres)))

    # level-count convergence: the spectral form is a midpoint rule, so its
    # residual against the energy integral must fall as the level spacing does.
    level_scan = []
    for n in (n_levels // 4, n_levels, n_levels * 4, n_levels * 16):
        e = np.linspace(w.u[0], w.u[-1], int(n) + 1)
        c = 0.5 * (e[1:] + e[:-1])
        a, _ = np.histogram(w.u, bins=e, weights=w.Omega_J * du_grid)
        z = float(np.sum(a * np.exp(-c)))
        level_scan.append({"n_levels": int(n), "Z_spectral": z,
                           "residual_vs_energy": abs(z - Z_energy) / max(Z_energy, 1e-300)})

    phi = phi_J(w)
    saddle = phi["stationary"]
    if saddle["exists"]:
        u_s = saddle["u_s"]
        ln_omega = np.log(np.where(w.Omega_J > 0, w.Omega_J, np.nan))
        d2 = np.gradient(np.gradient(ln_omega, w.u), w.u)
        curvature = -float(np.interp(u_s, w.u, d2))
        Z_saddle = (math.exp(-saddle["Phi_at_stationary"])
                    * math.sqrt(2.0 * math.pi / curvature)) if curvature > 0 else float("nan")
    else:
        Z_saddle = float("nan")

    def rel(a, b):
        return abs(a - b) / max(abs(b), 1e-300)

    return {
        "Z_J_phase_space": w.Z_J_phase_space,
        "Z_J_energy_space": Z_energy,
        "Z_J_spectral": Z_spectral,
        "Z_J_saddle": Z_saddle,
        "f_acc_phase_space": w.f_acc_cloud,
        "f_acc_energy_space": w.f_acc,
        "a_n": a_n, "E_n": centres, "level_widths": widths,
        "residual_spectral_vs_energy": rel(Z_spectral, Z_energy),
        "residual_f_acc_cloud_vs_energy": rel(w.f_acc_cloud, w.f_acc),
        "saddle_available": bool(saddle["exists"]),
        "saddle_note": saddle["note"],
        "n_levels": int(n_levels), "level_scan": level_scan,
        "normalisation_note": (
            "Z_J_phase_space uses the cloud measure (dk^2); the energy and "
            "spectral forms use the quadrature measure (T dk_h). Absolute values "
            "are therefore not comparable; f_acc is."),
    }


# ===========================================================================
# 3 - the left-hand side of the chain:  Omega_J -> S_acc -> Phi_J -> E_s -> P_J
# ===========================================================================

def s_acc(w: WAPSI, shell_width: float = 1.0) -> np.ndarray:
    """S_acc(u)/k_B = ln[Omega_J(u) * shell_width], the accessible entropy."""
    scaled = w.Omega_J * shell_width
    return np.log(np.where(scaled > 0, scaled, np.nan))


def phi_J(w: WAPSI, shell_width: float = 1.0) -> dict:
    """Phi_J(u) = u - S_acc(u)/k_B, and its stationary point E_s.

    A stationary point needs Phi_J' = 1 - dlnOmega_J/du = 0, i.e. the state count
    must grow at rate 1. Rev 8 sections 5b/5c prove dlnOmega/du <= 1/2 for any
    spectrum, so Phi_J' >= 1/2 > 0 and the minimum sits on the u -> 0 BOUNDARY.
    That is reported here as a boundary stationary point, and the Gaussian
    saddle approximation is correspondingly unavailable -- not as a failure, but
    as the structural result the whole exclusion layer rests on.
    """
    S = s_acc(w, shell_width)
    phi = w.u - S
    good = np.isfinite(phi)
    uu, pp = w.u[good], phi[good]
    d1 = np.gradient(pp, uu)
    interior = slice(3, -3)
    sign_changes = int(np.sum(np.diff(np.sign(d1[interior])) != 0))
    idx = int(np.argmin(pp[interior])) + 3

    exists = sign_changes > 0
    return {
        "u": uu, "Phi_J": pp, "dPhi_du": d1, "S_acc": S[good],
        "min_dPhi_du": float(np.nanmin(d1[interior])),
        "max_dlnOmega_du": float(1.0 - np.nanmin(d1[interior])),
        "sign_changes": sign_changes,
        "stationary": {
            "exists": exists,
            "u_s": float(uu[idx]),
            "Phi_at_stationary": float(pp[idx]),
            "on_boundary": bool(idx <= 5),
            "note": ("interior stationary point found" if exists else
                     "Phi_J is monotone increasing: dPhi/du >= "
                     f"{float(np.nanmin(d1[interior])):.4f} > 0, so E_s is the u -> 0 "
                     "BOUNDARY minimum and the Gaussian saddle form does not apply. "
                     "This is rev 8 sections 5b/5c, not a solver failure."),
        },
    }


def P_J(w: WAPSI) -> dict:
    """P_J(E) = Omega_J(E) e^{-beta E} / Z_J, the canonical Jewel energy distribution.

    This is the required diagnostic: its temperature evolution is what
    distinguishes a moving single saddle, two competing saddles, and a
    redistribution of accessible density of states.
    """
    weight = w.Omega_J * np.exp(-w.u)
    Z = float(np.trapezoid(weight, w.u))
    p = weight / Z if Z > 0 else np.zeros_like(weight)
    mean = float(np.trapezoid(w.u * p, w.u))
    mean2 = float(np.trapezoid(w.u ** 2 * p, w.u))
    mode = float(w.u[int(np.nanargmax(p))])
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (p[1:] + p[:-1]) * np.diff(w.u))])
    cdf = cdf / cdf[-1] if cdf[-1] > 0 else cdf
    return {"u": w.u, "P_J": p, "cdf": cdf, "Z_energy_space": Z,
            "mean_u": mean, "var_u": mean2 - mean ** 2, "mode_u": mode,
            "median_u": float(np.interp(0.5, cdf, w.u)),
            "modes": _count_modes(p)}


def _count_modes(p: np.ndarray, rel_floor: float = 1e-3) -> dict:
    """Where the Jewel distribution piles up: one saddle, two competing, or a wall?

    A BOUNDARY maximum counts. P_J(E) peaking at the first grid point is not
    "no mode" -- it is the statement that the distribution is dominated by the
    smallest excitations, which is the same fact as Phi_J being monotone with its
    minimum on the u -> 0 boundary. Missing it was why an earlier version of this
    function reported zero modes for a perfectly well-defined distribution.
    """
    q = np.where(np.isfinite(p) & (p > rel_floor * np.nanmax(p)), p, 0.0)
    interior = int(np.sum((q[1:-1] > q[:-2]) & (q[1:-1] >= q[2:])))
    boundary_low = bool(q[0] >= q[1])
    boundary_high = bool(q[-1] >= q[-2])
    return {"interior": interior, "boundary_low": boundary_low,
            "boundary_high": boundary_high,
            "total": interior + int(boundary_low) + int(boundary_high)}


# ===========================================================================
# 4 - the accessibility-energy correction, exactly
# ===========================================================================

def _correction_on_grid(u: np.ndarray, omega_0: np.ndarray, T: float) -> dict:
    """The closed-form correction on an explicit (u, Omega_0) pair."""
    D = 1.0 / u
    A = 1.0 - np.exp(-np.clip(D, 0.0, 700.0))
    weight = omega_0 * A * np.exp(-np.clip(u, 0.0, 700.0))
    Z = float(np.trapezoid(weight, u))
    U_H = float(np.trapezoid(u * weight, u)) / Z * T
    with np.errstate(over="ignore", invalid="ignore"):
        ratio = D * np.exp(-np.clip(D, 0.0, 700.0)) / np.clip(A, 1e-300, 1.0)
    U_acc = float(np.trapezoid(np.nan_to_num(ratio) * weight, u)) / Z * T
    return {"U_H_nK": U_H, "U_accessibility_nK": U_acc,
            "U_predicted_nK": U_H + U_acc,
            "mean_D": float(np.trapezoid(D * weight, u)) / Z, "Z_check": Z}


def accessibility_energy_correction(w: WAPSI, T_nK: float | None = None) -> dict:
    """-<d ln A_g / d beta>_J, in closed form, on the converged energy grid.

    With A_g = 1 - e^{-D} and D = k_B T/Delta E = 1/(beta Delta E),

        dD/dbeta       = -D/beta
        dln A_g/dbeta  = -(D/beta) e^{-D} / (1 - e^{-D})

    so from Z_J = INT dGamma A_g(beta) e^{-beta H},

        U_derivative = -dlnZ_J/dbeta = <H>_J - <dln A_g/dbeta>_J

    and the correction is strictly POSITIVE. Returned in nK alongside <H>_J, so
    the canonical identity is TESTED rather than assumed.
    """
    T = float(w.T_nK if T_nK is None else T_nK)
    u = w.u
    D = 1.0 / u
    A = 1.0 - np.exp(-np.clip(D, 0.0, 700.0))
    weight = w.Omega_0 * A * np.exp(-u)          # Omega_0 * A = Omega_J
    Z = float(np.trapezoid(weight, u))
    U_H = float(np.trapezoid(u * weight, u)) / Z * T
    with np.errstate(over="ignore", invalid="ignore"):
        ratio = D * np.exp(-np.clip(D, 0.0, 700.0)) / np.clip(A, 1e-300, 1.0)
    U_acc = float(np.trapezoid(np.nan_to_num(ratio) * weight, u)) / Z * T
    return {"U_H_nK": U_H, "U_accessibility_nK": U_acc,
            "U_predicted_nK": U_H + U_acc,
            "mean_D": float(np.trapezoid(D * weight, u)) / Z, "Z_check": Z}


# ===========================================================================
# 5 - thermodynamic closure
# ===========================================================================

def thermodynamics(temperatures_nK, n_1d, u_grid: np.ndarray | None = None,
                   points: int = CLOUD_POINTS_4A,
                   freeze_measure_at: float | None = None,
                   k_points: int = 12001) -> list[dict]:
    """F_J, F_0, Delta F_J, D_eff, U_derivative, U_H, S_J (two ways), C_J.

    freeze_measure_at: if given, Omega_0(u) is built ONCE at that temperature and
    reused, so the only beta-dependence left is the explicit one in A_g and
    e^{-beta H}. That isolates promotion-gate item 2: U_derivative must then
    equal U_H + U_accessibility. With the measure free (the default), whatever is
    left over is Omega_0's own T-dependence, and it is reported as such rather
    than folded into the accessibility term.
    """
    temperatures_nK = sorted(float(t) for t in temperatures_nK)
    frozen = (build_wapsi(freeze_measure_at, n_1d, u_grid=u_grid, points=points,
                          k_points=k_points) if freeze_measure_at else None)

    rows = []
    for T in temperatures_nK:
        if frozen is None:
            w = build_wapsi(T, n_1d, u_grid=u_grid, points=points, k_points=k_points)
            u = w.u
            omega = w.Omega_0
        else:
            # Gamma and H are FIXED; only beta moves. The frozen object is a
            # density in u at its own reference temperature, so the physical
            # excitation energy is E = u * T_ref (nK) and the reduced variable at
            # the new temperature is u_new = E / T. Leaving u unrescaled -- which
            # an earlier version did -- makes Z_J identical at every T and the
            # numerical derivative identically zero.
            w = frozen
            E_nK = frozen.u * float(freeze_measure_at)
            u = E_nK / T
            omega = frozen.Omega_0 * (T / float(freeze_measure_at))
        A = 1.0 - np.exp(-np.clip(1.0 / u, 0.0, 700.0))
        boltz = np.exp(-np.clip(u, 0.0, 700.0))
        Z_J = float(np.trapezoid(omega * A * boltz, u))
        Z_0 = float(np.trapezoid(omega * boltz, u))
        corr = _correction_on_grid(u, omega, T)
        f_acc = Z_J / Z_0 if Z_0 > 0 else float("nan")
        rows.append({
            "T_nK": T, "n_1d": float(n_1d),
            "Z_J": Z_J, "Z_0": Z_0, "f_acc": f_acc,
            "lnZ_J": math.log(Z_J) if Z_J > 0 else float("nan"),
            "lnZ_0": math.log(Z_0) if Z_0 > 0 else float("nan"),
            "F_J_nK": -T * math.log(Z_J) if Z_J > 0 else float("nan"),
            "F_0_nK": -T * math.log(Z_0) if Z_0 > 0 else float("nan"),
            "D_eff": -math.log(f_acc) if f_acc > 0 else float("nan"),
            "delta_F_J_nK": -T * math.log(f_acc) if f_acc > 0 else float("nan"),
            "U_H_nK": corr["U_H_nK"],
            "U_accessibility_nK": corr["U_accessibility_nK"],
            "U_predicted_nK": corr["U_predicted_nK"],
            "mean_D": corr["mean_D"],
            "measure_frozen_at": freeze_measure_at,
        })

    T = np.array([r["T_nK"] for r in rows])
    lnZ = np.array([r["lnZ_J"] for r in rows])
    F = np.array([r["F_J_nK"] for r in rows])
    U_derivative = T ** 2 * np.gradient(lnZ, T, edge_order=2)
    S_from_F = -np.gradient(F, T, edge_order=2)
    C_J = np.gradient(U_derivative, T, edge_order=2)

    for i, r in enumerate(rows):
        r["U_derivative_nK"] = float(U_derivative[i])
        r["U_correction_measured_nK"] = float(U_derivative[i] - r["U_H_nK"])
        r["U_correction_predicted_nK"] = r["U_accessibility_nK"]
        denom = max(abs(r["U_accessibility_nK"]), 1e-300)
        r["U_correction_residual"] = float(
            abs(r["U_correction_measured_nK"] - r["U_accessibility_nK"]) / denom)
        r["S_J_from_F_over_kB"] = float(S_from_F[i])
        r["S_J_from_U_over_kB"] = float(lnZ[i] + U_derivative[i] / T[i])
        r["S_J_residual"] = float(abs(S_from_F[i] - r["S_J_from_U_over_kB"])
                                  / max(abs(S_from_F[i]), 1e-300))
        r["C_J_over_kB"] = float(C_J[i])
    return rows


