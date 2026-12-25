"""JWL_04B -- the statistical-mechanics chain, in the current architecture.

    microscopic dispersion -> FES state counting -> weighted accessible phase
    space -> product kernels -> Z -> (F, U, S, C_V) -> Jewel channels

This module supplies the links 4B was missing. It does NOT restore the
pre-correction implementations in review/pre_correction_backup_20260906/; it
calls the corrected ones in src/ and states the statistical mechanics they
realise, which is the part that was absent.

WHERE EACH LINK LIVES

    dispersion / filling      dressed_accessibility.build_yang_yang_state
                              (TBA eps(k), theta(k), rho_t(k); FFT kernel)
    orbital inventory         multipair_counting.orbital_spectrum
    FES per-bin kernel        multipair_counting._bin_weight  == W_g(N, m) here
    product-kernel sum        multipair_counting._choose_n_spectrum
    pair state count          multipair_counting.constrained_omega
    saddle / exponents        spectral_saddle.saddle_exponent
    sector split              multipair_counting.sector_partition
    accessibility A_g         dressed_accessibility.bounded_accessibility

    NEW HERE: the statistical statements that tie them together -- the Haldane
    relation the DP realises, the product-kernel identity checked against a
    brute-force sum, the weighted accessible phase space as a measure rather
    than a cutoff count, the accessible partition function and its
    thermodynamics, the E_acc fixed point for g, and the Jewel channel split.

REDUCED VARIABLE. Throughout, u = Delta E / (k_B T) is the excitation energy in
units of the temperature. The 4A accessibility field is

    A_g = 1 - exp(-D),      D = k_B T / Delta E = 1/u

so D and u are reciprocal and A_g(u) = 1 - e^{-1/u}. That identity is what makes
the E_acc fixed point below a zero-parameter statement rather than a fit: E_acc
is diagonal in u with spectrum e^{-1/u}, which lies in (0, 1) by construction,
so the FES admissibility range g in [0,1] follows with no clipping (spec rev 8
section 5i.2, consequence 1).

SCOPE BOUNDARY, declared. Dataset 001 is a 1D Lieb-Liniger gas of 6Li2 dimers.
There is no phonon-roton branch in this model -- dressed_accessibility states
this explicitly -- and no Shear Compression Integral is defined anywhere in this
repository. Those belong to the He-II / JEWEL program and are NOT approximated
here. The physical sector decomposition this system does have is the pair-number
decomposition Z = Z_0 + SUM_n Z_n and the g-endpoint (Bose / Jewel / Fermi)
split, both implemented below. See `OPEN_GATES`.
"""

from __future__ import annotations

import itertools
import math
from dataclasses import dataclass, field

import numpy as np

from dressed_accessibility import (
    bounded_accessibility,
    build_yang_yang_state,
    construct_particle_hole_cloud,
    solve_dressed_spectrum,
)
from multipair_counting import (
    _bin_weight,
    _choose_n_spectrum,
    constrained_omega,
    orbital_spectrum,
)
from spectral_saddle import saddle_exponent


OPEN_GATES = {
    "phonon_roton_populations": (
        "NOT COMPUTED. Requires a dispersion with a roton minimum. "
        "src/dressed_accessibility.py states that this is a 6Li2 Lieb-Liniger "
        "continuum and no roton minimum exists in the model; JWL_M04B section 1 "
        "forbids introducing one. Dependency: a He-II dispersion (S(q,w) or QMC "
        "branch) which this repository does not contain."
    ),
    "shear_compression_integral": (
        "NOT COMPUTED. 'SCI' has zero word-boundary occurrences in this "
        "repository. It has no definition, no inputs and no reference "
        "implementation here. Dependency: the He-II / JEWEL program. Manufacturing "
        "a 1D surrogate would be a fabricated result, so none is produced."
    ),
}


# ===========================================================================
# 1 - Generalized exclusion statistics: the counting the DP realises
# ===========================================================================

def exclusion_shift(g_matrix: np.ndarray, delta_N: np.ndarray) -> np.ndarray:
    """Haldane's defining relation,  Delta d_i = - SUM_j g_ij Delta N_j.

    d_i is the number of states still available in species/bin i. This is the
    statement the per-bin weight W_g below is the combinatorial solution of, and
    it is written here so the DP is not an isolated numerical routine.
    """
    g_matrix = np.atleast_2d(np.asarray(g_matrix, dtype=float))
    delta_N = np.asarray(delta_N, dtype=float)
    if g_matrix.shape[1] != delta_N.size:
        raise ValueError("g_matrix columns must match delta_N")
    return -(g_matrix @ delta_N)


def available_states(d0: np.ndarray, g_matrix: np.ndarray, N: np.ndarray) -> np.ndarray:
    """d_i(N) = d_i(0) - SUM_j g_ij N_j, the FES state budget at occupation N."""
    return np.asarray(d0, dtype=float) + exclusion_shift(g_matrix, N)


def per_bin_kernel(N: float, m: int, g: float) -> float:
    """K_j(m) = W_g(N_j, m), the number of ways to put m excitations in bin j.

        W_g(N, m) = Gamma[N + (m-1)(1-g) + 1] / ( m! Gamma[N - g(m-1)] )

        g = 1 -> C(N, m)        Fermi
        g = 0 -> C(N+m-1, m)    Bose

    This is the Haldane count for a box of N states, i.e. the solution of the
    relation in `exclusion_shift` restricted to one bin (diagonal g). Its domain
    N - g(m-1) > 0 is the FES saturation ceiling m < 1 + N/g, which for N = 1 is
    the n < 1/g that appears in acceptance criterion J3, in the degree of the
    generating polynomial, and in the domain of a_g. Delegates to the corrected
    implementation so there is exactly one definition in the tree.
    """
    return _bin_weight(float(N), int(m), float(g))


def occupation_ceiling(g: float) -> float:
    """n < 1/g, the FES saturation ceiling. Infinite at the Bose endpoint."""
    g = float(g)
    return math.inf if g <= 0.0 else 1.0 / g


# ===========================================================================
# 2 - The product-kernel sum, and the identity the DP computes
# ===========================================================================

def product_kernel_coefficients(orbitals: np.ndarray, g, n_max: int,
                                n_energy: int) -> np.ndarray:
    """A_n(E) = SUM over {m_j} with SUM m_j = n and SUM m_j e_j = E of PROD_j K_j(m_j).

    This is the product-kernel construction

        Z_N = SUM_{{alpha}_N} W_N({alpha}) PROD_{j=1}^{N} K_{alpha_j}

    resolved simultaneously in particle number and energy. The dynamic program
    in `_choose_n_spectrum` evaluates it exactly -- each bin contributes one
    factor and the convolution carries the two constraints -- which is why the
    energy-local structure is the correct place for g to enter and the global
    Haldane count W_g(G, N) is not (it is u-independent and therefore inert).

    g is a scalar or a per-bin array g_j = g(eps_j).
    """
    return _choose_n_spectrum(np.asarray(orbitals, dtype=float), int(n_max),
                              int(n_energy), g=g)


def brute_force_product_kernel(orbitals: np.ndarray, g, n_max: int,
                               n_energy: int) -> np.ndarray:
    """The same sum written out over occupation vectors. Small systems only.

    Exists so that the DP is checked against the statistical-mechanical
    definition it claims to implement, rather than only against itself.
    Complexity is (m_cap+1)^len(orbitals); keep len(orbitals) <= 8.
    """
    orbitals = np.asarray(orbitals, dtype=float)
    n_bins = orbitals.size
    if n_bins > 8:
        raise ValueError("brute force is exponential; use at most 8 bins")
    g_arr = np.broadcast_to(np.asarray(g, dtype=float), (n_bins,))

    caps = []
    for j, N in enumerate(orbitals):
        gj = float(g_arr[j])
        cap = n_max if gj <= 0.0 else min(n_max, max(0, int(math.ceil(1.0 + N / gj)) - 1))
        caps.append(range(cap + 1))

    A = np.zeros((n_max + 1, n_energy))
    for occupation in itertools.product(*caps):
        n = sum(occupation)
        if n > n_max:
            continue
        energy = sum(m * j for j, m in enumerate(occupation))
        if energy >= n_energy:
            continue
        weight = 1.0
        for j, m in enumerate(occupation):
            if m:
                weight *= per_bin_kernel(float(orbitals[j]), m, float(g_arr[j]))
            if weight == 0.0:
                break
        A[n, energy] += weight
    return A


def validate_product_kernel(g_values=(0.0, 0.5, 1.0), seed: int = 7) -> list[dict]:
    """DP vs explicit product-kernel sum on random small inventories."""
    rng = np.random.default_rng(seed)
    rows = []
    for g in g_values:
        orbitals = 0.2 + 2.5 * rng.random(6)
        n_max, n_energy = 4, 18
        dp = product_kernel_coefficients(orbitals, g, n_max, n_energy)
        bf = brute_force_product_kernel(orbitals, g, n_max, n_energy)
        scale = max(float(np.max(np.abs(bf))), 1e-300)
        rows.append({
            "g": float(g),
            "bins": int(orbitals.size),
            "max_abs_error": float(np.max(np.abs(dp - bf))),
            "max_rel_error": float(np.max(np.abs(dp - bf)) / scale),
            "dp_total": float(dp.sum()),
            "brute_force_total": float(bf.sum()),
        })
    return rows


def one_particle_sum_rule(spec: dict, g: float = 1.0) -> dict:
    """SUM_E A_1(E) must equal SUM_j occ_j exactly -- it is a plain linear sum.

    This is the invariant that caught the legacy floor(N) bin cap (spec rev 8
    correction C1), which had been discarding 62-85% of the occupied inventory.
    """
    n_energy = spec["centres"].size
    A = product_kernel_coefficients(spec["orbitals_occupied"], g, 1, n_energy)
    counted = float(A[1].sum())
    inventory = float(spec["n_occupied_total"])
    return {"counted": counted, "inventory": inventory,
            "relative_error": abs(counted - inventory) / max(inventory, 1e-300)}


# ===========================================================================
# 3 - Weighted accessible phase space
# ===========================================================================

@dataclass
class AccessiblePhaseSpace:
    """Accessibility as a weighted measure, not a count below a cutoff."""
    T_nK: float
    u: np.ndarray                 # Delta E / k_B T
    delta_E_nK: np.ndarray
    weight: np.ndarray            # dGamma  = theta_h (1-theta_p) rho_t rho_t dk dk
    accessibility: np.ndarray     # A(Gamma) = A_g = 1 - e^{-1/u}
    weighted: np.ndarray          # w(Gamma) A(Gamma)
    discrete_sum: float           # SUM_alpha w_alpha chi_acc(alpha)
    discrete_total: float
    continuum_integral: float     # INT dGamma w(Gamma) A(Gamma)
    continuum_total: float
    metadata: dict = field(default_factory=dict)


def accessibility_from_u(u: np.ndarray) -> np.ndarray:
    """A_g(u) = 1 - exp(-1/u), the 4A accessibility field in reduced form.

    Identical to dressed_accessibility.bounded_accessibility, which writes it as
    1 - exp(-k_B T / Delta E); D = 1/u.
    """
    u = np.asarray(u, dtype=float)
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        D = np.where(u > 0, 1.0 / np.where(u > 0, u, 1.0), np.inf)
        return 1.0 - np.exp(-np.clip(D, 0.0, 700.0))


def weighted_accessible_phase_space(T_nK: float, n_1d: float,
                                    u_grid: np.ndarray | None = None,
                                    points: int = 220,
                                    momentum_points: int = 2001) -> AccessiblePhaseSpace:
    """Build both forms of SUM_alpha w_alpha chi_acc(alpha) on the real cloud.

    The discrete form sums the pair measure times A over every admissible
    (k_h, k_p). The continuum form bins the same measure into u and integrates
    INT du W(u) A(u). Both are returned so the reader can see that accessibility
    is statistically weighted, and that the two agree.
    """
    state = build_yang_yang_state(T_nK, n_1d, momentum_points=momentum_points)
    spectrum = solve_dressed_spectrum(state)
    cloud = construct_particle_hole_cloud(spectrum, points=points)

    measure = np.nan_to_num(cloud.measure)
    A_pair = np.nan_to_num(bounded_accessibility(cloud))
    valid = np.isfinite(cloud.delta_E_nK) & (cloud.delta_E_nK > 0.0)

    u_pair = np.where(valid, cloud.delta_E_nK / float(T_nK), np.nan)

    if u_grid is None:
        u_grid = np.linspace(0.02, 26.0, 1300)

    # The discrete sum and the continuum integral must run over the SAME window,
    # or they are not two forms of one quantity. The pair cloud reaches u ~ 10^4
    # at the band edge, so an unrestricted discrete sum is dominated by pairs the
    # u grid never sees, and the two "accessible fractions" then differ by factors
    # of 2.5 to 8.8 -- a windowing artefact, not physics.
    in_window = valid & (u_pair >= u_grid[0]) & (u_pair <= u_grid[-1])
    discrete_sum = float(np.sum(np.where(in_window, measure * A_pair, 0.0)))
    discrete_total = float(np.sum(np.where(in_window, measure, 0.0)))
    window_fraction = discrete_total / max(float(np.sum(measure)), 1e-300)
    edges = np.concatenate(([u_grid[0] - 0.5 * (u_grid[1] - u_grid[0])],
                            0.5 * (u_grid[1:] + u_grid[:-1]),
                            [u_grid[-1] + 0.5 * (u_grid[-1] - u_grid[-2])]))
    flat_u = u_pair[in_window]
    flat_w = measure[in_window]
    density, _ = np.histogram(flat_u, bins=edges, weights=flat_w)
    widths = np.diff(edges)
    W_of_u = density / widths

    A_u = accessibility_from_u(u_grid)
    continuum_integral = float(np.trapezoid(W_of_u * A_u, u_grid))
    continuum_total = float(np.trapezoid(W_of_u, u_grid))

    return AccessiblePhaseSpace(
        T_nK=float(T_nK), u=u_grid, delta_E_nK=u_grid * float(T_nK),
        weight=W_of_u, accessibility=A_u, weighted=W_of_u * A_u,
        discrete_sum=discrete_sum, discrete_total=discrete_total,
        continuum_integral=continuum_integral, continuum_total=continuum_total,
        metadata={
            "pairs_valid": int(valid.sum()),
            "pairs_in_window": int(in_window.sum()),
            "pairs_total": int(valid.size),
            "u_window": [float(u_grid[0]), float(u_grid[-1])],
            "window_measure_fraction": float(window_fraction),
            "discrete_accessible_fraction":
                discrete_sum / discrete_total if discrete_total > 0 else float("nan"),
            "continuum_accessible_fraction":
                continuum_integral / continuum_total if continuum_total > 0 else float("nan"),
            "momentum_points": int(momentum_points),
            "cloud_points": int(points),
        })


# ===========================================================================
# 4 - Physical sector decomposition and the accessible partition function
# ===========================================================================

@dataclass
class PartitionBuild:
    """Z and its sectors at one temperature, one exclusion parameter."""
    T_nK: float
    n_1d: float
    g_h: float
    g_p: float
    u: np.ndarray
    omega_n: np.ndarray           # (n_max+1, len(u)), density per unit u
    omega_total: np.ndarray
    accessibility: np.ndarray     # A_g(u)
    Z_0: float                    # SUM_n INT Omega_n e^{-u} du      (kinematic)
    Z_acc: float                  # SUM_n INT Omega_n A_g e^{-u} du  (accessible)
    sectors: list                 # per-n rows
    spec: dict = field(default_factory=dict)
    metadata: dict = field(default_factory=dict)

    @property
    def f_acc(self) -> float:
        return self.Z_acc / self.Z_0 if self.Z_0 > 0 else float("nan")


def build_partition(T_nK: float, n_1d: float, g_h: float = 1.0, g_p: float = 1.0,
                    n_max: int = 6, u_grid: np.ndarray | None = None,
                    n_bins: int = 1040, momentum_points: int = 2001,
                    spec: dict | None = None) -> PartitionBuild:
    """Z = Z_0 + SUM_n Z_n, from the microscopic spectrum through the FES count.

    THE SECTORS ARE PHYSICAL, and they are the ones this system has: the
    pair-number sectors n = 1, 2, ... of the particle-hole decomposition. Z_0 is
    the no-excitation term. There is no phonon/roton split to make here -- see
    OPEN_GATES -- and inventing one would not be a decomposition of this Z.

    Omega_n is returned as a DENSITY PER UNIT u: constrained_omega returns a
    per-bin count, so it is divided by the bin width in u, du_bin = de/T_reduced.
    Z is then dimensionless and the sector sum is a genuine partition of it.
    """
    if spec is None:
        spec = orbital_spectrum(T_nK, n_1d, n_bins=n_bins)
    if u_grid is None:
        u_grid = np.arange(0.025, 26.0, 0.0125)

    u, raw = constrained_omega(spec, n_max=n_max, u_grid=u_grid,
                               g_h=g_h, g_p=g_p)
    du_bin = spec["de"] / spec["T_reduced"]
    omega_n = raw / du_bin

    boltzmann = np.exp(-u)
    A = accessibility_from_u(u)

    sectors = []
    Z_0 = 0.0
    Z_acc = 0.0
    for n in range(1, omega_n.shape[0]):
        om = omega_n[n]
        z_n = float(np.trapezoid(om * boltzmann, u))
        z_acc_n = float(np.trapezoid(om * A * boltzmann, u))
        Z_0 += z_n
        Z_acc += z_acc_n
        saddle = saddle_exponent(u, om, u_min=float(u[0]))
        sectors.append({
            "n": n,
            "Z_n": z_n,
            "Z_acc_n": z_acc_n,
            "f_acc_n": z_acc_n / z_n if z_n > 0 else float("nan"),
            "mean_u": (float(np.trapezoid(u * om * boltzmann, u)) / z_n
                       if z_n > 0 else float("nan")),
            "has_saddle": saddle["has_saddle"],
            "max_dlnOmega_du": saddle["max_dlnOmega_du"],
            "u_star": saddle["u_star"],
            "support_points": saddle["support_points"],
        })

    omega_total = omega_n[1:].sum(axis=0)
    return PartitionBuild(
        T_nK=float(T_nK), n_1d=float(n_1d), g_h=float(g_h), g_p=float(g_p),
        u=u, omega_n=omega_n, omega_total=omega_total, accessibility=A,
        Z_0=Z_0, Z_acc=Z_acc, sectors=sectors, spec=spec,
        metadata={"n_max": int(n_max), "n_bins": int(spec["n_bins"]),
                  "momentum_points": int(momentum_points),
                  "du_bin": float(du_bin),
                  "T_reduced": float(spec["T_reduced"]),
                  "occupied_inventory": float(spec["n_occupied_total"]),
                  "empty_inventory": float(spec["n_empty_total"])})


# ===========================================================================
# 5 - Thermodynamics from the accessible partition function
# ===========================================================================

def thermodynamic_curve(temperatures_nK, n_1d_of_T, g: float = 1.0,
                        n_max: int = 6, n_bins: int = 1040,
                        momentum_points: int = 2001,
                        u_grid: np.ndarray | None = None,
                        accessible: bool = True) -> list[dict]:
    """F, U, S, C_V over a temperature grid, from Z built at each T.

    THE PATH MATTERS. C_V = (dU/dT) at FIXED N. If n_1d_of_T is a callable that
    varies with temperature -- and the Gate-4 temperatures do, they are eight
    different experimental realisations with different particle numbers -- then
    d/dT along that list also differentiates N and the result is not a heat
    capacity. Pass a CONSTANT n_1d for a thermodynamic path; pass the callable
    only to trace the experimental sequence, and read C_V there as a path
    derivative and nothing more. The "path" field records which was used.

    A SECOND DECLARED SUBTLETY, not an approximation. Omega_J(u; T) is itself
    T-dependent: the availability factor theta_h(1 - theta_p) is built from the
    TBA filling at that temperature. So this is NOT the partition function of a
    fixed Hamiltonian spectrum, and

        U_thermo = -d lnZ/d beta      and      U_direct = <E>

    are not required to agree; their difference measures exactly the implicit
    T-dependence of the state count. BOTH are returned, together with their gap,
    rather than one being quietly chosen. A large gap is a physical statement
    about the construction, and it is a gate in validation_4b.

    Energies are reported in nK (E = u * T_nK). S and C_V are per k_B.
    """
    temperatures_nK = [float(t) for t in temperatures_nK]
    temperatures_nK = sorted(temperatures_nK)
    path = "variable_N" if callable(n_1d_of_T) else "fixed_N"
    rows = []
    for T in temperatures_nK:
        n_1d = float(n_1d_of_T(T)) if callable(n_1d_of_T) else float(n_1d_of_T)
        build = build_partition(T, n_1d, g_h=g, g_p=g, n_max=n_max,
                                u_grid=u_grid, n_bins=n_bins,
                                momentum_points=momentum_points)
        weight = build.omega_total * np.exp(-build.u)
        if accessible:
            weight = weight * build.accessibility
        Z = float(np.trapezoid(weight, build.u))
        mean_u = float(np.trapezoid(build.u * weight, build.u)) / Z
        mean_u2 = float(np.trapezoid(build.u ** 2 * weight, build.u)) / Z
        rows.append({
            "T_nK": T, "n_1d": n_1d, "g": float(g), "path": path,
            "Z": Z, "lnZ": math.log(Z) if Z > 0 else float("nan"),
            "mean_u": mean_u, "var_u": mean_u2 - mean_u ** 2,
            "U_direct_nK": mean_u * T,
            "F_nK": -T * math.log(Z) if Z > 0 else float("nan"),
            "Z_0": build.Z_0, "Z_acc": build.Z_acc, "f_acc": build.f_acc,
        })

    T = np.array([r["T_nK"] for r in rows])
    lnZ = np.array([r["lnZ"] for r in rows])
    U = np.array([r["U_direct_nK"] for r in rows])
    F = np.array([r["F_nK"] for r in rows])

    # U_thermo = -d lnZ/d(1/T) = T^2 d lnZ/dT     (energies in nK)
    dlnZ_dT = np.gradient(lnZ, T, edge_order=2)
    U_thermo = T ** 2 * dlnZ_dT
    C_V = np.gradient(U, T, edge_order=2)

    for i, r in enumerate(rows):
        r["U_thermo_nK"] = float(U_thermo[i])
        r["U_gap_nK"] = float(U_thermo[i] - U[i])
        r["U_gap_relative"] = float(abs(U_thermo[i] - U[i]) / max(abs(U[i]), 1e-300))
        r["S_over_kB"] = float(lnZ[i] + U[i] / T[i])
        r["S_thermo_over_kB"] = float(lnZ[i] + U_thermo[i] / T[i])
        r["C_V_over_kB"] = float(C_V[i])
        r["F_check_nK"] = float(F[i])
    return rows


# ===========================================================================
# 6 - E_acc, the fixed point for g, and the Jewel channels
# ===========================================================================

def accessibility_operator(u: np.ndarray) -> np.ndarray:
    """E_acc, diagonal in the excitation energy:  E_acc(u) = exp(-1/u).

    NOT INVENTED. The corpus chain is

        E_acc -> f = Tr(rho E_acc) -> D_I = -ln f -> g_I = 1 - e^{-D_I}

    with axiom (1) requiring 0 <= E_acc <= 1. The 4A accessibility field is
    A_g = 1 - exp(-k_B T/Delta E) = 1 - exp(-1/u), and A_g = 1 - E_acc, so

        E_acc(u) = exp(-1/u),

    which lies in (0, 1) on u > 0 for free -- no clipping, no imposed bound.
    That is the automatic range constraint of spec rev 8 section 5i.2.
    """
    u = np.asarray(u, dtype=float)
    with np.errstate(divide="ignore", over="ignore"):
        D = np.where(u > 0, 1.0 / np.where(u > 0, u, 1.0), np.inf)
        return np.exp(-np.clip(D, 0.0, 700.0))


def equilibrium_trace(build: PartitionBuild) -> dict:
    """f = Tr[rho_eq E_acc] with rho_eq(u) proportional to Omega_J(u; g) e^{-u}.

    rho_eq is the equilibrium distribution over excitation energy at exclusion
    parameter g, so its only g-dependence is through the state count -- which is
    what makes the fixed point below closed.
    """
    weight = build.omega_total * np.exp(-build.u)
    Z = float(np.trapezoid(weight, build.u))
    if not (Z > 0):
        return {"f": float("nan"), "D_I": float("nan"), "g_I": float("nan"), "Z": Z}
    E_acc = accessibility_operator(build.u)
    f = float(np.trapezoid(weight * E_acc, build.u)) / Z
    return {"f": f, "D_I": -math.log(f) if f > 0 else float("inf"),
            "g_I": 1.0 - f, "Z": Z}


def g_fixed_point_map(T_nK: float, n_1d: float, g_values: np.ndarray,
                      n_max: int = 6, n_bins: int = 1040,
                      u_grid: np.ndarray | None = None,
                      spec: dict | None = None) -> list[dict]:
    """F(g) = 1 - Tr[rho_eq(g) E_acc], evaluated on a grid of g.

    The orbital inventory does not depend on g, so it is built once and reused;
    only the DP is repeated.
    """
    if spec is None:
        spec = orbital_spectrum(T_nK, n_1d, n_bins=n_bins)
    rows = []
    for g in np.atleast_1d(np.asarray(g_values, dtype=float)):
        build = build_partition(T_nK, n_1d, g_h=float(g), g_p=float(g),
                                n_max=n_max, u_grid=u_grid, spec=spec)
        tr = equilibrium_trace(build)
        rows.append({"g": float(g), "f": tr["f"], "D_I": tr["D_I"],
                     "F_g": tr["g_I"], "residual": tr["g_I"] - float(g),
                     "Z": tr["Z"], "f_acc": build.f_acc})
    return rows


def solve_g_fixed_point(T_nK: float, n_1d: float, n_max: int = 6,
                        n_bins: int = 1040, tolerance: float = 1e-6,
                        max_iterations: int = 60,
                        u_grid: np.ndarray | None = None,
                        spec: dict | None = None) -> dict:
    """Solve g = 1 - Tr[rho_eq(g) E_acc] by bisection on the residual.

    ZERO FREE PARAMETERS. E_acc is fixed by the corpus definition and the 4A
    accessibility field; nothing here is fitted, and no slope, width or shape is
    chosen. The returned residual is what spec rev 8 rule S19 asks to be
    reported alongside the solved value.
    """
    if spec is None:
        spec = orbital_spectrum(T_nK, n_1d, n_bins=n_bins)

    def residual(g: float) -> float:
        build = build_partition(T_nK, n_1d, g_h=g, g_p=g, n_max=n_max,
                                u_grid=u_grid, spec=spec)
        return equilibrium_trace(build)["g_I"] - g

    lo, hi = 1e-4, 1.0 - 1e-6
    r_lo, r_hi = residual(lo), residual(hi)
    bracketed = r_lo * r_hi < 0.0
    if not bracketed:
        grid = g_fixed_point_map(T_nK, n_1d, np.linspace(lo, hi, 40),
                                 n_max=n_max, u_grid=u_grid, spec=spec)
        best = min(grid, key=lambda r: abs(r["residual"]))
        return {"g_star": best["g"], "residual": best["residual"],
                "bracketed": False, "iterations": 0,
                "note": "no sign change on [0,1]; reporting the minimum |residual| "
                        "on a 40-point scan. A fixed point is NOT established."}
    iterations = 0
    for iterations in range(1, max_iterations + 1):
        mid = 0.5 * (lo + hi)
        r_mid = residual(mid)
        if abs(r_mid) < tolerance or (hi - lo) < tolerance:
            break
        if r_lo * r_mid < 0.0:
            hi, r_hi = mid, r_mid
        else:
            lo, r_lo = mid, r_mid
    g_star = 0.5 * (lo + hi)
    final = residual(g_star)
    build = build_partition(T_nK, n_1d, g_h=g_star, g_p=g_star, n_max=n_max,
                            u_grid=u_grid, spec=spec)
    trace = equilibrium_trace(build)
    return {"g_star": float(g_star), "residual": float(final), "bracketed": True,
            "iterations": int(iterations), "f": trace["f"], "D_I": trace["D_I"],
            "T_nK": float(T_nK), "n_1d": float(n_1d)}


def jewel_channels(build: PartitionBuild) -> dict:
    """The state/effect split the corpus axiomatises: E_acc and 1 - E_acc.

    Axiom (3) is an EXACT state/effect split, so what is defined here is a
    two-way partition of the thermal weight:

        accessible    INT Omega e^{-u} [1 - E_acc(u)] du  / Z
        inaccessible  INT Omega e^{-u}      E_acc(u)      du / Z

    A further coherent/decohered subdivision of the accessible channel is NOT
    defined in the material in this repository, so none is manufactured; see
    OPEN_GATES['coherent_decohered_split'].
    """
    weight = build.omega_total * np.exp(-build.u)
    Z = float(np.trapezoid(weight, build.u))
    E_acc = accessibility_operator(build.u)
    accessible = float(np.trapezoid(weight * (1.0 - E_acc), build.u))
    inaccessible = float(np.trapezoid(weight * E_acc, build.u))
    return {
        "Z": Z,
        "accessible": accessible, "inaccessible": inaccessible,
        "accessible_fraction": accessible / Z if Z > 0 else float("nan"),
        "inaccessible_fraction": inaccessible / Z if Z > 0 else float("nan"),
        "closure_residual": abs(accessible + inaccessible - Z) / max(Z, 1e-300),
        "f": inaccessible / Z if Z > 0 else float("nan"),
        "g_I": accessible / Z if Z > 0 else float("nan"),
    }


OPEN_GATES["coherent_decohered_split"] = (
    "NOT COMPUTED. The corpus axiomatises an exact state/effect split "
    "(E_acc, 1 - E_acc), which gives accessible vs inaccessible. A third "
    "'decohered' channel requires a decoherence map that no document in this "
    "repository defines. jewel_channels() returns the two-way split only."
)
