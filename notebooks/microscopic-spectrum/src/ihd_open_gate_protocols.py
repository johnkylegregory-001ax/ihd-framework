"""Symbolic protocols for the MS01 open gates.

These helpers do not close the scientific gates by themselves. They derive the
algebraic protocols needed to close the gates only after an independent state
rule, kinetic operator, mass operator, and momentum domain are supplied.
"""

from __future__ import annotations

import sympy as sp

from ihd_fluctuation_operator import I2, dot_pauli, pauli_operator


def density_matrix_from_bloch(p1, p2, p3) -> sp.Matrix:
    """Return rho = (I + p.sigma)/2."""

    return sp.simplify((I2 + dot_pauli((p1, p2, p3))) / 2)


def spectral_projector_from_unit_vector(n1, n2, n3, sign: int) -> sp.Matrix:
    """Return P_+ or P_- for a Pauli direction n, assuming n.n = 1."""

    if sign not in (-1, 1):
        raise ValueError("sign must be +1 or -1")
    return sp.simplify((I2 + sign * dot_pauli((n1, n2, n3))) / 2)


def branch_weights_from_density(
    rho: sp.Matrix,
    p_plus: sp.Matrix,
    p_minus: sp.Matrix,
) -> tuple[sp.Expr, sp.Expr]:
    """Return w_plus=Tr(rho P_plus), w_minus=Tr(rho P_minus)."""

    return sp.simplify(sp.trace(rho * p_plus)), sp.simplify(sp.trace(rho * p_minus))


def two_branch_moments(E_plus, E_minus, w_plus) -> tuple[sp.Expr, sp.Expr, sp.Expr]:
    """Return mean, second moment, and variance for a two-branch spectrum."""

    w_minus = 1 - w_plus
    mean = sp.simplify(w_plus * E_plus + w_minus * E_minus)
    second = sp.simplify(w_plus * E_plus**2 + w_minus * E_minus**2)
    variance = sp.factor(sp.simplify(second - mean**2))
    return mean, second, variance


def variance_closure_weight_solutions(E_plus, E_minus, E_star) -> list[sp.Expr]:
    """Solve E_star^2 = w(1-w)(E_plus-E_minus)^2 for w."""

    w = sp.symbols("w", real=True)
    equation = sp.Eq(E_star**2, w * (1 - w) * (E_plus - E_minus) ** 2)
    return [sp.simplify(item) for item in sp.solve(equation, w)]


def generalized_dispersion_polynomial(
    kt0,
    kt1,
    kt2,
    kt3,
    a0,
    a1,
    a2,
    a3,
    x,
) -> sp.Expr:
    """Return det(A - x K_t) in Pauli-coefficient form for x=omega^2."""

    return sp.expand((a0 - x * kt0) ** 2 - (a1 - x * kt1) ** 2 - (a2 - x * kt2) ** 2 - (a3 - x * kt3) ** 2)


def generalized_dispersion_invariants(
    kt0,
    kt1,
    kt2,
    kt3,
    a0,
    a1,
    a2,
    a3,
) -> tuple[sp.Expr, sp.Expr, sp.Expr]:
    """Return Delta_t, C, Delta_A for det(A-xK_t)=Delta_t*x^2-2C*x+Delta_A."""

    delta_t = sp.expand(kt0**2 - kt1**2 - kt2**2 - kt3**2)
    cross = sp.expand(a0 * kt0 - a1 * kt1 - a2 * kt2 - a3 * kt3)
    delta_a = sp.expand(a0**2 - a1**2 - a2**2 - a3**2)
    return delta_t, cross, delta_a


def generalized_dispersion_roots(
    kt0,
    kt1,
    kt2,
    kt3,
    a0,
    a1,
    a2,
    a3,
) -> tuple[sp.Expr, sp.Expr]:
    """Return the two symbolic omega^2 roots when Delta_t is nonzero."""

    delta_t, cross, delta_a = generalized_dispersion_invariants(kt0, kt1, kt2, kt3, a0, a1, a2, a3)
    discriminant = sp.expand(cross**2 - delta_t * delta_a)
    root_minus = (cross - sp.sqrt(discriminant)) / delta_t
    root_plus = (cross + sp.sqrt(discriminant)) / delta_t
    return root_minus, root_plus


def generalized_operator_from_pauli_coefficients(
    kt_coeffs: tuple[sp.Expr, sp.Expr, sp.Expr, sp.Expr],
    a_coeffs: tuple[sp.Expr, sp.Expr, sp.Expr, sp.Expr],
    x,
) -> sp.Matrix:
    """Return A - x K_t from coefficient tuples."""

    K_t = pauli_operator(*kt_coeffs)
    A = pauli_operator(*a_coeffs)
    return sp.simplify(A - x * K_t)
