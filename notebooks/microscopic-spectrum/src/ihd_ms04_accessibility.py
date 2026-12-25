"""MS04 accessibility-map scenarios for IHD microscopic spectrum work.

The functions in this module are deliberately dimensionless and scenario
oriented. They test whether an accessibility construct can generate the state
source, kinetic operators, and admissible k-domain checks without promoting the
scenario into canonical IHD physics.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import atanh, exp, floor, log, sqrt

import numpy as np


I2 = np.eye(2, dtype=np.complex128)
SIGMA_X = np.array([[0, 1], [1, 0]], dtype=np.complex128)
SIGMA_Y = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
SIGMA_Z = np.array([[1, 0], [0, -1]], dtype=np.complex128)
PAULI = (SIGMA_X, SIGMA_Y, SIGMA_Z)


@dataclass(frozen=True)
class BranchSetup:
    """Dimensionless two-branch closure setup."""

    e_star: float = 1.0
    e_minus: float = 1.0
    e_plus: float = 4.0

    @property
    def delta_e(self) -> float:
        return self.e_plus - self.e_minus

    @property
    def delta_ratio(self) -> float:
        return self.delta_e / self.e_star


@dataclass(frozen=True)
class KScenario:
    """Dimensionless kinetic/mass operator scenario."""

    name: str
    k_t: np.ndarray
    k_x: np.ndarray
    m2: np.ndarray
    note: str


def pauli_operator(d0: float, dvec: tuple[float, float, float]) -> np.ndarray:
    """Return d0*I + dvec.sigma as a numeric Hermitian matrix."""

    return d0 * I2 + dvec[0] * SIGMA_X + dvec[1] * SIGMA_Y + dvec[2] * SIGMA_Z


def unit_vector(theta: float, phi: float = 0.0) -> tuple[float, float, float]:
    """Return a real unit vector on the Bloch sphere."""

    return (
        float(np.sin(theta) * np.cos(phi)),
        float(np.sin(theta) * np.sin(phi)),
        float(np.cos(theta)),
    )


def required_alignment(delta_ratio: float) -> float:
    """Return |a| required by E_star^2=(1-a^2)*Delta_E^2/4."""

    if delta_ratio < 2:
        return float("nan")
    return sqrt(1.0 - 4.0 / (delta_ratio * delta_ratio))


def weights_from_alignment(alignment: float) -> tuple[float, float]:
    """Return branch weights from a Bloch alignment."""

    return (1.0 + alignment) / 2.0, (1.0 - alignment) / 2.0


def normalized_variance(delta_ratio: float, alignment: float) -> float:
    """Return Var(E)/E_star^2 for a dimensionless branch gap."""

    return (1.0 - alignment * alignment) * delta_ratio * delta_ratio / 4.0


def entropy_nats_from_alignment(alignment: float) -> float:
    """Return two-branch Shannon/von Neumann entropy in nats."""

    weights = weights_from_alignment(alignment)
    return -sum(weight * log(weight) for weight in weights if weight > 0)


def entropy_split_from_alignment(alignment: float) -> float:
    """Return Delta S = ln(g_plus/g_minus) implied by alignment."""

    return log((1.0 + alignment) / (1.0 - alignment))


def accessibility_singular_ratio(alignment: float) -> float:
    """Return s_plus/s_minus for A A^dagger eigenvalue alignment."""

    return sqrt((1.0 + alignment) / (1.0 - alignment))


def integer_holographic_projection(total_count: int, target_alignment: float, delta_ratio: float) -> dict:
    """Return the nearest integer two-sector projection for a finite shell."""

    g_plus = int(round(total_count * (1.0 + target_alignment) / 2.0))
    g_plus = max(0, min(total_count, g_plus))
    g_minus = total_count - g_plus
    observed_alignment = (g_plus - g_minus) / total_count
    variance_ratio = normalized_variance(delta_ratio, observed_alignment)
    return {
        "total_count": total_count,
        "g_plus": g_plus,
        "g_minus": g_minus,
        "target_alignment": target_alignment,
        "observed_alignment": observed_alignment,
        "alignment_error": observed_alignment - target_alignment,
        "variance_over_target": variance_ratio,
        "closure_residual": variance_ratio - 1.0,
    }


def state_source_scenarios(setup: BranchSetup, shell_count: int = 64) -> list[dict]:
    """Return candidate state-source scenarios for G14."""

    a_req = required_alignment(setup.delta_ratio)
    eta = atanh(a_req)
    ratio = (1.0 + a_req) / (1.0 - a_req)
    integer_projection = integer_holographic_projection(shell_count, a_req, setup.delta_ratio)
    rows = [
        {
            "scenario": "microcanonical_equal_shell",
            "alignment": 0.0,
            "variance_over_target": normalized_variance(setup.delta_ratio, 0.0),
            "closure_residual": normalized_variance(setup.delta_ratio, 0.0) - 1.0,
            "state_source": "uniform two-branch shell",
            "status": "FAIL_FOR_THIS_DELTA",
            "note": "Passes only at Delta_E/E_star=2.",
        },
        {
            "scenario": "max_entropy_second_law_conditional",
            "alignment": a_req,
            "variance_over_target": normalized_variance(setup.delta_ratio, a_req),
            "closure_residual": normalized_variance(setup.delta_ratio, a_req) - 1.0,
            "state_source": "rho=exp(eta n.sigma)/Z",
            "status": "CONDITIONAL_PASS",
            "note": f"eta={eta:.9f}; physical only if second-law/MaxEnt principle is accepted.",
        },
        {
            "scenario": "continuous_holographic_projection",
            "alignment": a_req,
            "variance_over_target": normalized_variance(setup.delta_ratio, a_req),
            "closure_residual": normalized_variance(setup.delta_ratio, a_req) - 1.0,
            "state_source": "g_plus/g_minus=exp(Delta_S)",
            "status": "CONDITIONAL_PASS",
            "note": f"Delta_S={2*eta:.9f}; degeneracy ratio={ratio:.9f}.",
        },
        {
            "scenario": f"integer_holographic_projection_N{shell_count}",
            "alignment": integer_projection["observed_alignment"],
            "variance_over_target": integer_projection["variance_over_target"],
            "closure_residual": integer_projection["closure_residual"],
            "state_source": "integer branch counts in finite shell",
            "status": "APPROX_PASS" if abs(integer_projection["closure_residual"]) < 0.05 else "APPROX_ONLY",
            "note": f"g_plus={integer_projection['g_plus']}, g_minus={integer_projection['g_minus']}.",
        },
        {
            "scenario": "accessibility_gram_channel",
            "alignment": a_req,
            "variance_over_target": normalized_variance(setup.delta_ratio, a_req),
            "closure_residual": normalized_variance(setup.delta_ratio, a_req) - 1.0,
            "state_source": "rho_A=A A^dagger/Tr(A A^dagger)",
            "status": "BEST_CONDITIONAL_PASS",
            "note": f"singular ratio s_plus/s_minus={accessibility_singular_ratio(a_req):.9f}.",
        },
        {
            "scenario": "thermal_kms_conditional",
            "alignment": a_req,
            "variance_over_target": normalized_variance(setup.delta_ratio, a_req),
            "closure_residual": normalized_variance(setup.delta_ratio, a_req) - 1.0,
            "state_source": "rho proportional to exp(-beta H_branch)",
            "status": "CONDITIONAL_PASS",
            "note": f"requires beta*Delta_E=-2*atanh(a)={-2*eta:.9f}; beta source not derived.",
        },
    ]
    return rows


def k_domain(name: str, ell_max: int, radius: float = 1.0) -> list[dict]:
    """Return horizon angular modes k_l=sqrt(l(l+1))/R."""

    rows = []
    for ell in range(ell_max + 1):
        rows.append(
            {
                "domain": name,
                "ell": ell,
                "k": sqrt(ell * (ell + 1.0)) / radius,
                "degeneracy": 2 * ell + 1,
                "radius": radius,
            }
        )
    return rows


def information_cutoff_ell_max(information_capacity: int) -> int:
    """Return ell_max=floor(sqrt(I_eff)) for an information cutoff scenario."""

    return floor(sqrt(information_capacity))


def is_positive_definite(matrix: np.ndarray, tol: float = 1e-10) -> bool:
    """Return True when a Hermitian matrix is positive definite."""

    values = np.linalg.eigvalsh(matrix)
    return bool(np.min(values) > tol)


def generalized_omega_squared(k: float, scenario: KScenario) -> np.ndarray:
    """Return generalized roots of (M2+k^2 Kx)v=x Kt v."""

    a_of_k = scenario.m2 + (k * k) * scenario.k_x
    roots = np.linalg.eigvals(np.linalg.solve(scenario.k_t, a_of_k))
    roots = np.real_if_close(roots, tol=1000)
    return np.sort(np.real(roots))


def branch_spectrum_for_domain(scenario: KScenario, domain_rows: list[dict]) -> list[dict]:
    """Return branch spectrum samples for a K scenario over k-domain rows."""

    rows = []
    kt_positive = is_positive_definite(scenario.k_t)
    for domain_row in domain_rows:
        roots = generalized_omega_squared(domain_row["k"], scenario)
        for branch_index, omega_squared in enumerate(roots):
            rows.append(
                {
                    **domain_row,
                    "scenario": scenario.name,
                    "branch": branch_index,
                    "omega_squared": float(omega_squared),
                    "energy": sqrt(float(omega_squared)) if omega_squared >= 0 else float("nan"),
                    "kt_positive": kt_positive,
                    "root_nonnegative": bool(omega_squared >= -1e-10),
                    "note": scenario.note,
                }
            )
    return rows


def make_k_scenarios(setup: BranchSetup, alignment: float) -> list[KScenario]:
    """Return candidate K_t, K_x, M^2 operator scenarios."""

    kt_axis = unit_vector(0.0)
    kx_tilt_axis = unit_vector(np.pi / 5.0)

    kt_best = pauli_operator(1.0, (0.0, 0.0, 0.22))
    kx_best = pauli_operator(0.70, (0.0, 0.0, -0.10))
    kt_diag = np.diag(np.real(np.diag(kt_best)))
    m2_best = np.diag(
        [
            kt_diag[0, 0] * setup.e_plus**2,
            kt_diag[1, 1] * setup.e_minus**2,
        ]
    ).astype(np.complex128)

    kt_access = pauli_operator(1.0, tuple(0.18 * item for item in kt_axis))
    kx_access = pauli_operator(0.72, tuple(0.12 * item for item in kx_tilt_axis))
    m2_access = m2_best.copy()

    kt_overpolarized = pauli_operator(1.0, (0.0, 0.0, 1.05))
    kx_overpolarized = kx_best.copy()

    kt_identity = I2.copy()
    kx_identity = pauli_operator(0.75, (0.0, 0.0, 0.0))
    m2_identity = np.diag([setup.e_plus**2, setup.e_minus**2]).astype(np.complex128)

    return [
        KScenario(
            name="best_accessibility_aligned",
            k_t=kt_best,
            k_x=kx_best,
            m2=m2_best,
            note="co-aligned accessibility Gram operators; k=0 roots preserve the selected branch energies",
        ),
        KScenario(
            name="accessibility_tilted_spatial",
            k_t=kt_access,
            k_x=kx_access,
            m2=m2_access,
            note="positive K_t with a tilted K_x axis; tests noncommuting spatial accessibility",
        ),
        KScenario(
            name="identity_baseline",
            k_t=kt_identity,
            k_x=kx_identity,
            m2=m2_identity,
            note="minimal baseline, useful as a null comparison but not a physical closure",
        ),
        KScenario(
            name="failed_overpolarized_Kt",
            k_t=kt_overpolarized,
            k_x=kx_overpolarized,
            m2=m2_best,
            note="negative kinetic eigenvalue; included as a falsification check",
        ),
    ]
