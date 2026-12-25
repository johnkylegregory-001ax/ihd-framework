"""Symbolic and numeric helpers for the IHD microscopic fluctuation operator.

The module deliberately keeps the Pauli coefficients symbolic at the derivation
layer. Numeric helpers are for labeled illustrative sweeps and validation
checks, not for fitting a microscopic dispersion.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

import numpy as np
import sympy as sp


I2 = sp.eye(2)
SIGMA_X = sp.Matrix([[0, 1], [1, 0]])
SIGMA_Y = sp.Matrix([[0, -sp.I], [sp.I, 0]])
SIGMA_Z = sp.Matrix([[1, 0], [0, -1]])
PAULI = (SIGMA_X, SIGMA_Y, SIGMA_Z)


def pauli_operator(d0, d1, d2, d3) -> sp.Matrix:
    """Return d0 I + d1 sigma_x + d2 sigma_y + d3 sigma_z."""

    return sp.Matrix(
        [
            [d0 + d3, d1 - sp.I * d2],
            [d1 + sp.I * d2, d0 - d3],
        ]
    )


def dot_pauli(vector: Iterable[sp.Expr]) -> sp.Matrix:
    """Return vector dot sigma for a length-three symbolic vector."""

    values = list(vector)
    if len(values) != 3:
        raise ValueError("dot_pauli expects exactly three components")
    return values[0] * SIGMA_X + values[1] * SIGMA_Y + values[2] * SIGMA_Z


def pauli_coefficients(matrix: sp.Matrix) -> tuple[sp.Expr, sp.Expr, sp.Expr, sp.Expr]:
    """Project a 2x2 matrix onto the Pauli basis."""

    d0 = sp.simplify(sp.trace(matrix) / 2)
    d1 = sp.simplify(sp.trace(matrix * SIGMA_X) / 2)
    d2 = sp.simplify(sp.trace(matrix * SIGMA_Y) / 2)
    d3 = sp.simplify(sp.trace(matrix * SIGMA_Z) / 2)
    return d0, d1, d2, d3


def hermitian_residual(matrix: sp.Matrix) -> sp.Matrix:
    r"""Return O^\dagger - O."""

    return sp.simplify(matrix.conjugate().T - matrix)


def characteristic_polynomial(matrix: sp.Matrix, lam: sp.Symbol) -> sp.Expr:
    """Return det(O - lambda I)."""

    return sp.factor((matrix - lam * I2).det())


def spectral_radius_component(d1, d2, d3) -> sp.Expr:
    """Return sqrt(d1^2 + d2^2 + d3^2)."""

    return sp.sqrt(d1**2 + d2**2 + d3**2)


def spectrum_closed_form(d0, d1, d2, d3) -> tuple[sp.Expr, sp.Expr]:
    """Return lambda_minus, lambda_plus."""

    rd = spectral_radius_component(d1, d2, d3)
    return sp.simplify(d0 - rd), sp.simplify(d0 + rd)


def determinant_invariant(d0, d1, d2, d3) -> sp.Expr:
    """Return the operator determinant in Pauli coefficient space."""

    return sp.simplify(d0**2 - d1**2 - d2**2 - d3**2)


def trace_invariant(d0) -> sp.Expr:
    """Return tr(O)."""

    return sp.simplify(2 * d0)


def singular_values_for_hermitian(d0, d1, d2, d3) -> tuple[sp.Expr, sp.Expr]:
    """Return singular values implied by a Hermitian two-level operator."""

    lam_minus, lam_plus = spectrum_closed_form(d0, d1, d2, d3)
    return sp.Abs(lam_minus), sp.Abs(lam_plus)


def commutator_cross_product_residual(
    d_vec: tuple[sp.Expr, sp.Expr, sp.Expr],
    s_vec: tuple[sp.Expr, sp.Expr, sp.Expr],
) -> sp.Matrix:
    """Return [d.sigma, s.sigma] - 2 i (d cross s).sigma."""

    d_mat = dot_pauli(d_vec)
    s_mat = dot_pauli(s_vec)
    cross = sp.Matrix(d_vec).cross(sp.Matrix(s_vec))
    expected = 2 * sp.I * dot_pauli(cross)
    return sp.simplify(d_mat * s_mat - s_mat * d_mat - expected)


def fourier_operator(K_t: sp.Matrix, K_x: sp.Matrix, M2: sp.Matrix, omega, k) -> sp.Matrix:
    """Return -omega^2 K_t + k^2 K_x + M^2."""

    return sp.simplify(-(omega**2) * K_t + (k**2) * K_x + M2)


@dataclass(frozen=True)
class NumericSpectrum:
    lambda_minus: float
    lambda_plus: float
    r_d: float
    determinant: float
    trace: float
    singular_minus: float
    singular_plus: float
    psd_class: str


def numeric_operator(d0: float, d1: float, d2: float, d3: float) -> np.ndarray:
    """Return the numeric 2x2 Hermitian operator."""

    return np.array(
        [
            [d0 + d3, d1 - 1j * d2],
            [d1 + 1j * d2, d0 - d3],
        ],
        dtype=np.complex128,
    )


def classify_psd(lambda_minus: float, lambda_plus: float, tol: float = 1e-10) -> str:
    """Classify the two-level stability gate."""

    if lambda_minus > tol:
        return "positive_definite"
    if abs(lambda_minus) <= tol and lambda_plus >= -tol:
        return "positive_semidefinite_zero_mode"
    if lambda_plus < -tol:
        return "negative_definite_unstable"
    return "negative_mode_unstable"


def numeric_spectrum(d0: float, d1: float, d2: float, d3: float) -> NumericSpectrum:
    """Return closed-form numeric spectrum and stability metadata."""

    r_d = float(np.sqrt(d1 * d1 + d2 * d2 + d3 * d3))
    lambda_minus = float(d0 - r_d)
    lambda_plus = float(d0 + r_d)
    return NumericSpectrum(
        lambda_minus=lambda_minus,
        lambda_plus=lambda_plus,
        r_d=r_d,
        determinant=float(d0 * d0 - r_d * r_d),
        trace=float(2 * d0),
        singular_minus=abs(lambda_minus),
        singular_plus=abs(lambda_plus),
        psd_class=classify_psd(lambda_minus, lambda_plus),
    )


def numeric_mixing_probabilities(d0: float, d1: float, d2: float, d3: float) -> dict[str, float]:
    """Return u/g basis probabilities in the operator eigenbasis."""

    operator = numeric_operator(d0, d1, d2, d3)
    values, vectors = np.linalg.eigh(operator)
    order = np.argsort(values)
    vectors = vectors[:, order]
    return {
        "P_u_to_minus": float(abs(vectors[0, 0]) ** 2),
        "P_g_to_minus": float(abs(vectors[1, 0]) ** 2),
        "P_u_to_plus": float(abs(vectors[0, 1]) ** 2),
        "P_g_to_plus": float(abs(vectors[1, 1]) ** 2),
        "eigenvector_overlap_abs": float(abs(np.vdot(vectors[:, 0], vectors[:, 1]))),
    }


def numeric_basis_overlap(
    d_vec: tuple[float, float, float],
    s_vec: tuple[float, float, float],
) -> tuple[np.ndarray, float]:
    r"""Return U = V_O^\dagger V_S and the unitarity residual."""

    O = numeric_operator(0.0, *d_vec)
    S = numeric_operator(0.0, *s_vec)
    _, V_O = np.linalg.eigh(O)
    _, V_S = np.linalg.eigh(S)
    U = V_O.conj().T @ V_S
    residual = float(np.max(np.abs(U.conj().T @ U - np.eye(2))))
    return U, residual
