"""JWL_04A -- dressed particle-hole layer for the finite-T Lieb-Liniger gas.

Fills the four contract stubs in notebooks/JWL_04A_Dressed_Accessibility_Action.ipynb
without touching the equilibrium layer: everything here sits DOWNSTREAM of
src/lieb_liniger.py and recalibrates nothing.

Units are the reduced Lieb-Liniger units already used by lieb_liniger.py:
lengths in 1/c, energies in hbar^2 c^2 / 2m, so hbar = 1 and 2m = 1 (m = 1/2).
Velocities therefore carry dE/dk = 2k. ENERGY_SCALE_NK converts to nK.

Equations implemented (finite-T TBA, diagonal channel only):

    dressed energy      eps(k)   -- solved by lieb_liniger.dressed_energy
    filling             theta(k) = 1/(1 + e^{eps(k)/T})
    total state density R(k) = 2 pi rho_t(k),
                        R = 1 + (1/2pi) INT K(k-k') theta(k') R(k') dk'
    dressed momentum    p_dr(k) = INT_0^k R(q) dq
    particle-hole pair  dE = eps(k_p) - eps(k_h),  dP = p_dr(k_p) - p_dr(k_h)
    dressed velocity    v(k) = eps'(k) / R(k)

NOT implemented here, by contract: matrix elements, Fermi-golden-rule rates,
density-response weights, and any phonon-roton branch. This is a 6Li2
Lieb-Liniger gas; its finite-T excitations are a dressed particle-hole
continuum, and no roton minimum exists in the model.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from toeplitz_kernel import solve_state_density_fft

from lieb_liniger import (ENERGY_SCALE_NK, UniformThermodynamics, dressed_energy,
                          reduced_temperature_ll, trap_at_number, trap_curvature)

AXIAL_FREQUENCY_HZ = 213.0


# ------------------------------------------------------------------ equilibrium
def solve_state_density(k: np.ndarray, theta: np.ndarray,
                        method: str = "fft") -> np.ndarray:
    """R(k) = 2 pi rho_t(k), from R = 1 + (1/2pi) INT K(k-k') theta(k') R(k') dk'.

    method="dense" is the original direct solve, kept as the reference. It forms
    an M x M matrix and factorises it, which is O(M^2) memory and O(M^3) time --
    workable at M = 1201, 13 s at M = 4001, and an OOM kill at M = 16001. That
    ceiling is why refining the energy bins alone could not converge eps_D: the
    momentum grid could not be refined with them.

    method="fft" (default) applies the same kernel matrix-free by its Toeplitz
    structure and solves the fixed point instead. It reproduces the dense result
    to ~1e-13 and is flat in memory, so momentum and bin resolution can now be
    refined jointly. See src/toeplitz_kernel.py for the measurements.
    """
    if method == "dense":
        dk = k[1] - k[0]
        kernel = 2.0 / (1.0 + (k[:, None] - k[None, :]) ** 2)
        A = np.eye(k.size) - (dk / (2.0 * math.pi)) * kernel * theta[None, :]
        return np.linalg.solve(A, np.ones_like(k))
    if method != "fft":
        raise ValueError(f"unknown method {method!r}; use 'fft' or 'dense'")
    R, _report = solve_state_density_fft(k, theta)
    return R


def dressed_momentum(k: np.ndarray, state_density: np.ndarray) -> np.ndarray:
    """p_dr(k) = INT_0^k R(q) dq, cumulative-trapezoid, anchored at p_dr(0) = 0."""
    dk = k[1] - k[0]
    cumulative = np.concatenate(([0.0], np.cumsum(0.5 * (state_density[1:] + state_density[:-1])) * dk))
    return cumulative - np.interp(0.0, k, cumulative)


@dataclass
class YangYangState:
    T_nK: float
    T_reduced: float
    mu: float
    c: float
    k: np.ndarray
    epsilon: np.ndarray
    theta: np.ndarray
    rho_t: np.ndarray | None = None
    rho: np.ndarray | None = None
    metadata: dict = field(default_factory=dict)


def build_yang_yang_state(T_nK: float, n_1d: float,
                          frequency_hz: float = AXIAL_FREQUENCY_HZ,
                          momentum_points: int = 1201,
                          mu_max: float = 3.0, mu_points: int = 110) -> YangYangState:
    """Existing LDA equilibrium at one temperature, at fixed particle number.

    mu is the TRAP-CENTRE chemical potential from the existing LDA solve, not a
    new fit. Nothing here is tuned against K_secant.
    """
    T = reduced_temperature_ll(T_nK)
    table = UniformThermodynamics(T, mu_max=mu_max, mu_points=mu_points)
    n_solved, eps_per_particle, mu_0 = trap_at_number(n_1d, table, trap_curvature(frequency_hz))

    reach = math.sqrt(max(mu_0, 0.0) + 40.0 * T + 10.0) + 12.0
    grid = np.linspace(-reach, reach, momentum_points)
    k, epsilon = dressed_energy(mu_0, T, grid=grid)

    theta = 1.0 / (1.0 + np.exp(np.clip(epsilon / T, -700, 700)))
    R = solve_state_density(k, theta)
    rho_t = R / (2.0 * math.pi)
    rho = theta * rho_t

    density_from_rho = float(np.trapezoid(rho, k))
    density_from_table = float(table.density(np.array([mu_0]))[0])
    return YangYangState(
        T_nK=float(T_nK), T_reduced=float(T), mu=float(mu_0), c=1.0,
        k=k, epsilon=epsilon, theta=theta, rho_t=rho_t, rho=rho,
        metadata={
            "n_1d_target": float(n_1d),
            "n_1d_solved": float(n_solved),
            "eps_internal_over_kBT": float(eps_per_particle),
            "frequency_hz": float(frequency_hz),
            "momentum_points": int(momentum_points),
            "energy_scale_nK": ENERGY_SCALE_NK,
            # validation: rho = theta * rho_t must reproduce the tabulated density
            "density_from_rho": density_from_rho,
            "density_from_table": density_from_table,
            "density_rel_error": abs(density_from_rho - density_from_table)
                                 / max(density_from_table, 1e-30),
        })


# ------------------------------------------------------------------- spectrum
@dataclass
class DressedSpectrum:
    state: YangYangState
    p_dr: np.ndarray
    epsilon_dr: np.ndarray
    sound_speed_spectrum: float | None
    sound_speed_thermo: float | None
    validation: dict


def solve_dressed_spectrum(state: YangYangState, table: UniformThermodynamics | None = None
                           ) -> DressedSpectrum:
    """Dressed momentum and the two independent sound speeds.

    eps from the Yang-Yang equation IS the dressed energy, so epsilon_dr is that
    array; the new object is p_dr. The low-q velocity is computed two ways --
    from the spectrum, v = eps'/R at the rapidity where eps changes sign, and
    from thermodynamics, v^2 = (n/m) dmu/dn with m = 1/2 -- and the two are
    expected to agree only for T << mu, so the ratio is reported rather than
    asserted.
    """
    k, eps, R = state.k, state.epsilon, state.rho_t * 2.0 * math.pi
    p_dr = dressed_momentum(k, R)

    v_spec = None
    no_fermi_point = bool(eps.min() > 0.0)     # mu below the band: no filled sea
    sign = np.sign(eps)
    crossings = np.where(np.diff(sign) != 0)[0]
    k_fermi = None
    if crossings.size:
        i = crossings[-1]                      # the k > 0 crossing
        w = eps[i] / (eps[i] - eps[i + 1])
        k_fermi = float(k[i] + w * (k[i + 1] - k[i]))
        deps = float(np.interp(k_fermi, k[:-1] + 0.5 * (k[1] - k[0]), np.diff(eps) / (k[1] - k[0])))
        v_spec = float(deps / np.interp(k_fermi, k, R))

    v_thermo = None
    if table is not None:
        mu = state.mu
        h = 1e-3 * max(1.0, abs(mu))
        n0 = float(table.density(np.array([mu]))[0])
        dn_dmu = float((table.density(np.array([mu + h]))[0]
                        - table.density(np.array([mu - h]))[0]) / (2 * h))
        if dn_dmu > 0 and n0 > 0:
            v_thermo = float(math.sqrt(2.0 * n0 / dn_dmu))   # m = 1/2

    return DressedSpectrum(
        state=state, p_dr=p_dr, epsilon_dr=eps,
        sound_speed_spectrum=v_spec, sound_speed_thermo=v_thermo,
        validation={
            "k_fermi": k_fermi,
            "no_fermi_point": no_fermi_point,
            "epsilon_min": float(eps.min()),
            "mu": float(state.mu),
            "sound_speed_spectrum_undefined_reason": (
                "eps(k) > 0 for all k: mu lies below the band bottom, so there is no "
                "rapidity where eps changes sign and no Fermi point at which to "
                "evaluate v = eps'/R. This is a property of the state, not a solver "
                "failure." if no_fermi_point else None),
            "T_over_mu": float(state.T_reduced / state.mu) if state.mu > 0 else None,
            "sound_speed_ratio": (v_spec / v_thermo) if (v_spec and v_thermo) else None,
            "p_dr_monotone": bool(np.all(np.diff(p_dr) > 0)),
            "R_positive": bool(np.all(R > 0)),
            "density_rel_error": state.metadata["density_rel_error"],
        })


# -------------------------------------------------------- particle-hole cloud
@dataclass
class ParticleHoleCloud:
    T_nK: float
    k_h: np.ndarray
    k_p: np.ndarray
    delta_E: np.ndarray          # reduced units
    delta_E_nK: np.ndarray
    delta_P: np.ndarray
    q: np.ndarray
    eta_hp: np.ndarray           # log10(kB T / delta_E)
    W_occ: np.ndarray
    rho_hp_dr: np.ndarray
    measure: np.ndarray          # W_occ * rho_hp_dr * dk_h * dk_p
    metadata: dict = field(default_factory=dict)


def construct_particle_hole_cloud(spectrum: DressedSpectrum, points: int = 220,
                                  reach_factor: float = 1.0) -> ParticleHoleCloud:
    """k_h -> k_p excitation cloud with dressed phase-space weights.

    Pairs with delta_E <= 0 or non-finite are masked out, per the positive-gaps
    validation gate. The measure is theta(k_h) (1 - theta(k_p)) rho_t(k_h) rho_t(k_p),
    i.e. occupied hole, empty particle, dressed state density on both legs.
    """
    st = spectrum.state
    reach = reach_factor * st.k.max()
    grid = np.linspace(-reach, reach, points)

    eps = np.interp(grid, st.k, st.epsilon)
    the = np.interp(grid, st.k, st.theta)
    rho_t = np.interp(grid, st.k, st.rho_t)
    p_dr = np.interp(grid, st.k, spectrum.p_dr)
    dk = grid[1] - grid[0]

    KH, KP = np.meshgrid(grid, grid, indexing="ij")
    dE = eps[None, :] - eps[:, None]                 # eps(k_p) - eps(k_h)
    dP = p_dr[None, :] - p_dr[:, None]
    W = the[:, None] * (1.0 - the[None, :])
    rho_hp = rho_t[:, None] * rho_t[None, :]

    valid = np.isfinite(dE) & (dE > 0.0)
    dE = np.where(valid, dE, np.nan)
    measure = np.where(valid, W * rho_hp * dk * dk, 0.0)

    dE_nK = dE * ENERGY_SCALE_NK
    with np.errstate(divide="ignore", invalid="ignore"):
        eta = np.log10(st.T_nK / dE_nK)

    return ParticleHoleCloud(
        T_nK=st.T_nK, k_h=KH, k_p=KP, delta_E=dE, delta_E_nK=dE_nK,
        delta_P=dP, q=dP, eta_hp=eta, W_occ=W, rho_hp_dr=rho_hp, measure=measure,
        metadata={"grid_points": int(points), "dk": float(dk),
                  "valid_pairs": int(valid.sum()), "total_pairs": int(valid.size),
                  "delta_E_nK_range": [float(np.nanmin(dE_nK)), float(np.nanmax(dE_nK))],
                  "eta_range": [float(np.nanmin(eta)), float(np.nanmax(eta))]})


# ------------------------------------------------------- accessibility & action
def bounded_accessibility(cloud: ParticleHoleCloud) -> np.ndarray:
    """A_g = 1 - exp(-kB T / delta_E), the Jewel form g = 1 - e^{-D} with D = kB T/delta_E.

    Bounded in (0, 1] by construction, and the smooth counterpart of the hard
    step used in the notebook: A_g -> 1 when delta_E << kB T (eta >> 0) and
    A_g -> 0 when delta_E >> kB T (eta << 0). A_g(eta = 0) = 1 - 1/e = 0.632.
    """
    with np.errstate(over="ignore", invalid="ignore"):
        D = cloud.T_nK / cloud.delta_E_nK
        return 1.0 - np.exp(-np.clip(D, 0.0, 700.0))


def accessibility_summary(cloud: ParticleHoleCloud, A_g: np.ndarray) -> dict:
    """P_J_kin, the WAPSI candidate Z_J_state, Z_0 and f_acc -- kept separate."""
    beta_dE = cloud.delta_E_nK / cloud.T_nK
    boltz = np.exp(-np.clip(beta_dE, 0.0, 700.0))
    m = np.nan_to_num(cloud.measure)
    Ag = np.nan_to_num(A_g)

    P_J_kin = float(np.sum(m * Ag))
    P_0_kin = float(np.sum(m))
    Z_J = float(np.sum(m * Ag * np.nan_to_num(boltz)))
    Z_0 = float(np.sum(m * np.nan_to_num(boltz)))
    return {
        "P_J_kin": P_J_kin,
        "P_0_kin": P_0_kin,
        "P_fraction": P_J_kin / P_0_kin if P_0_kin > 0 else float("nan"),
        "Z_J_state": Z_J,
        "Z_0": Z_0,
        "f_acc": Z_J / Z_0 if Z_0 > 0 else float("nan"),
        "note": "Z_J_state is a candidate object, NOT a partition function. Promotion is a 4B gate.",
    }


def action_curve(u: np.ndarray) -> np.ndarray:
    """S(u) = u - ln(1 - e^{-1/u}) with u = beta*delta_E.

    S_J depends on (k_h, k_p) only through delta_E, so the whole action landscape
    collapses to this one function of u. Its derivative is

        dS/du = 1 - (1/u^2)/(e^{1/u} - 1),

    which is what locate_stationary_points tests for a root.
    """
    u = np.asarray(u, float)
    return u - np.log1p(-np.exp(-np.clip(1.0 / u, 0.0, 700.0)))


def action_derivative(u: np.ndarray) -> np.ndarray:
    u = np.asarray(u, float)
    x = 1.0 / u
    return 1.0 - (x * x) / np.expm1(np.clip(x, 0.0, 700.0))


def locate_stationary_points(u_min: float = 1e-3, u_max: float = 50.0,
                             starts: int = 400) -> list[dict]:
    """Multi-start search for dS/du = 0 on the reduced action.

    Reports whatever it finds, including nothing. A sign change in
    action_derivative over the scanned range is the only admissible evidence of
    an interior stationary point; endpoints are reported as boundary, not saddle.
    """
    u = np.geomspace(u_min, u_max, starts)
    d = action_derivative(u)
    sign_changes = np.where(np.diff(np.sign(d)) != 0)[0]

    found = []
    for i in sign_changes:
        lo, hi = u[i], u[i + 1]
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if np.sign(action_derivative(mid)) == np.sign(action_derivative(lo)):
                lo = mid
            else:
                hi = mid
        root = 0.5 * (lo + hi)
        h = 1e-5 * root
        curvature = float((action_derivative(root + h) - action_derivative(root - h)) / (2 * h))
        found.append({
            "branch_id": f"u={root:.6g}",
            "u_star": float(root),
            "S_value": float(action_curve(root)),
            "gradient": float(action_derivative(root)),
            "curvature": curvature,
            "status": "minimum" if curvature > 0 else ("maximum" if curvature < 0 else "degenerate"),
        })

    return found


def action_landscape_report(u_min: float = 1e-3, u_max: float = 50.0, points: int = 600) -> dict:
    u = np.geomspace(u_min, u_max, points)
    d = action_derivative(u)
    return {
        "u_range": [u_min, u_max],
        "dS_du_min": float(d.min()),
        "dS_du_max": float(d.max()),
        "dS_du_min_at_u": float(u[int(np.argmin(d))]),
        "sign_changes": int(np.sum(np.diff(np.sign(d)) != 0)),
        "monotone_increasing": bool(np.all(d > 0)),
        "interior_stationary_points": locate_stationary_points(u_min, u_max),
    }


def validate_against_equilibrium(state: YangYangState, h: float = 1e-5) -> dict:
    """Independent check: INT theta*rho_t dk must equal dP/dmu exactly.

    This is a genuine cross-validation of the dressed layer against the
    equilibrium layer -- two different routes to the same number, sharing only
    the dressed-energy solve.
    """
    from lieb_liniger import pressure
    n_dressed = float(np.trapezoid(state.rho, state.k))
    n_thermo = float((pressure(state.mu + h, state.T_reduced)
                      - pressure(state.mu - h, state.T_reduced)) / (2 * h))
    return {
        "n_from_theta_rho_t": n_dressed,
        "n_from_dP_dmu": n_thermo,
        "rel_error": abs(n_dressed - n_thermo) / max(abs(n_thermo), 1e-30),
        "passes": bool(abs(n_dressed - n_thermo) / max(abs(n_thermo), 1e-30) < 1e-6),
    }
