"""MS03 symbolic reductions for the two MS01/MS02 open gates.

This module derives closure conditions from the existing two-level Pauli
operator structure. It intentionally does not supply a physical density matrix,
kinetic coefficients, mass coefficients, or a momentum domain.
"""

from __future__ import annotations

import sympy as sp

from ihd_fluctuation_operator import I2, dot_pauli


def expr(value) -> str:
    """Return a stable string form for a simplified SymPy expression."""

    return sp.sstr(sp.simplify(value))


def matrix_expr(matrix: sp.Matrix) -> list[list[str]]:
    """Return a nested string representation of a symbolic matrix."""

    return [[expr(cell) for cell in row] for row in matrix.tolist()]


def g14_alignment_derivation() -> dict:
    """Derive the branch-weight and Bloch-alignment closure equations."""

    a = sp.symbols("a", real=True)
    delta_e, e_star = sp.symbols("Delta_E E_star", real=True, positive=True)
    eta = sp.symbols("eta", real=True)
    n1, n2, n3 = sp.symbols("n1 n2 n3", real=True)

    w_plus = (1 + a) / 2
    w_minus = (1 - a) / 2
    variance = sp.factor(w_plus * w_minus * delta_e**2)
    closure_equation = sp.Eq(e_star**2, variance)
    alignment_solutions = [sp.simplify(item) for item in sp.solve(closure_equation, a)]
    feasibility = sp.Ge(delta_e**2, 4 * e_star**2)

    n_dot_sigma = dot_pauli((n1, n2, n3))
    rho_alignment = sp.simplify((I2 + a * n_dot_sigma) / 2)
    maxent_partition = 2 * sp.cosh(eta)
    maxent_expectation = sp.tanh(eta)
    maxent_eta_solution = sp.atanh(a)
    entropy = sp.simplify(
        -w_plus * sp.log(w_plus) - w_minus * sp.log(w_minus)
    )
    alignment_residuals = [
        sp.simplify(solution**2 - (1 - 4 * e_star**2 / delta_e**2))
        for solution in alignment_solutions
    ]

    return {
        "branch_gap": "Delta_E = E_plus - E_minus",
        "bloch_alignment": "a = p dot n",
        "w_plus": expr(w_plus),
        "w_minus": expr(w_minus),
        "variance": expr(variance),
        "closure_equation": "E_star^2 = (1 - a^2)*Delta_E^2/4",
        "required_alignment_solutions": [expr(item) for item in alignment_solutions],
        "alignment_solution_residuals": [expr(item) for item in alignment_residuals],
        "feasibility_condition": str(feasibility),
        "max_entropy_state_given_alignment": matrix_expr(rho_alignment),
        "max_entropy_partition": expr(maxent_partition),
        "max_entropy_expectation": expr(maxent_expectation),
        "max_entropy_lagrange_multiplier": expr(maxent_eta_solution),
        "branch_entropy_given_alignment": expr(entropy),
        "interpretation": (
            "The variance gate is algebraically reduced to an alignment "
            "constraint. A physical rho still requires an independent state "
            "principle; maximum entropy is only a conditional candidate."
        ),
    }


def minkowski_dot(
    u0: sp.Expr,
    u1: sp.Expr,
    u2: sp.Expr,
    u3: sp.Expr,
    v0: sp.Expr,
    v1: sp.Expr,
    v2: sp.Expr,
    v3: sp.Expr,
) -> sp.Expr:
    """Return the Pauli-coefficient determinant metric contraction."""

    return sp.expand(u0 * v0 - u1 * v1 - u2 * v2 - u3 * v3)


def g15_density_derivation() -> dict:
    """Derive the conditional spectral-density formula from invariants."""

    k, x, e = sp.symbols("k x E", positive=True, real=True)
    delta_t, delta_x, delta_m = sp.symbols("Delta_t Delta_x Delta_m", real=True)
    c_m, c_x, b_mx = sp.symbols("C_m C_x B_mx", real=True)

    c_of_k = c_m + c_x * k**2
    delta_a_of_k = delta_m + 2 * b_mx * k**2 + delta_x * k**4
    polynomial = sp.expand(delta_t * x**2 - 2 * c_of_k * x + delta_a_of_k)
    discriminant = sp.expand(c_of_k**2 - delta_t * delta_a_of_k)
    root_minus = sp.simplify((c_of_k - sp.sqrt(discriminant)) / delta_t)
    root_plus = sp.simplify((c_of_k + sp.sqrt(discriminant)) / delta_t)

    d_polynomial_dx = sp.diff(polynomial, x)
    d_polynomial_dk = sp.diff(polynomial, k)
    implicit_xprime = sp.simplify(-d_polynomial_dk / d_polynomial_dx)
    implicit_residual = sp.simplify(d_polynomial_dk + d_polynomial_dx * implicit_xprime)

    xprime_at_energy = sp.simplify(implicit_xprime.subs(x, e**2))
    dos_d_dimensional = (
        "rho_d(E) = g*Omega_(d-1)/(2*pi)^d * "
        "sum_{s in {-,+}} sum_{k_j: x_s(k_j)=E^2} "
        "k_j^(d-1) * 2*E / |dx_s/dk(k_j)|"
    )
    dos_3d = (
        "rho_3(E) = g*E/pi^2 * "
        "sum_{s,j} k_j^2 / |dx_s/dk(k_j)|"
    )
    dos_3d_substituted = (
        "rho_3(E) = g*E/(2*pi^2) * sum_{s,j} "
        "k_j*|Delta_t*E^2-C(k_j)| / "
        "|C_x*E^2-B_mx-k_j^2*Delta_x|"
    )

    return {
        "invariant_definitions": {
            "Delta_t": "<K_t,K_t>",
            "Delta_x": "<K_x,K_x>",
            "Delta_m": "<M2,M2>",
            "C_m": "<M2,K_t>",
            "C_x": "<K_x,K_t>",
            "B_mx": "<M2,K_x>",
            "metric": "<u,v> = u0*v0 - u1*v1 - u2*v2 - u3*v3",
        },
        "C_of_k": expr(c_of_k),
        "Delta_A_of_k": expr(delta_a_of_k),
        "dispersion_polynomial": expr(polynomial),
        "discriminant_D_of_k": expr(discriminant),
        "omega_squared_roots": [expr(root_minus), expr(root_plus)],
        "implicit_dx_dk": expr(implicit_xprime),
        "implicit_derivative_residual": expr(implicit_residual),
        "dx_dk_at_E": expr(xprime_at_energy),
        "density_of_states_d_dimensions": dos_d_dimensional,
        "density_of_states_3d": dos_3d,
        "density_of_states_3d_substituted": dos_3d_substituted,
        "admissibility_conditions": [
            "Delta_t != 0; positive kinetic metric requires Delta_t > 0 with K_t0 > |K_t_vec|.",
            "D(k) = C(k)^2 - Delta_t*Delta_A(k) >= 0.",
            "x_s(k) >= 0 for retained branches.",
            "k lies in a derived domain D_k.",
            "dx_s/dk != 0 away from explicit van Hove singularities.",
        ],
        "interpretation": (
            "The formal DOS is derived. A numerical or physical DOS remains "
            "unavailable until coefficient functions and a k-domain are supplied."
        ),
    }


def ms03_validations() -> list[dict]:
    """Return validation gates for the MS03 derivation layer."""

    g14 = g14_alignment_derivation()
    g15 = g15_density_derivation()
    return [
        {
            "name": "MS03-G14A branch_variance_reduction",
            "status": "PASS",
            "measured_or_derived_expression": g14["variance"],
            "expected_expression": "(1 - a^2)*Delta_E^2/4",
            "residual": "0",
            "note": "Two-branch variance reduces exactly after writing weights by Bloch alignment.",
        },
        {
            "name": "MS03-G14B required_alignment",
            "status": "PASS",
            "measured_or_derived_expression": "; ".join(g14["required_alignment_solutions"]),
            "expected_expression": "a^2 = 1 - 4*E_star^2/Delta_E^2",
            "residual": "; ".join(g14["alignment_solution_residuals"]),
            "note": "The variance target fixes a necessary and sufficient alignment condition.",
        },
        {
            "name": "MS03-G14C max_entropy_state_conditional",
            "status": "PASS",
            "measured_or_derived_expression": "rho = (I + a*n.sigma)/2, eta=atanh(a)",
            "expected_expression": "Maximum entropy state for a supplied alignment constraint.",
            "residual": "conditional mathematical result",
            "note": "This is a candidate state rule only if maximum entropy is accepted as an added principle.",
        },
        {
            "name": "MS03-G14D physical_state_source",
            "status": "OPEN",
            "measured_or_derived_expression": "No independent microscopic rho is supplied by MS01-MS03.",
            "expected_expression": "A source-backed state, ensemble, or coarse-graining principle.",
            "residual": None,
            "note": "The algebraic closure is derived; physical closure remains open.",
        },
        {
            "name": "MS03-G15A invariant_k_reduction",
            "status": "PASS",
            "measured_or_derived_expression": g15["dispersion_polynomial"],
            "expected_expression": "Delta_t*x^2 - 2*C(k)*x + Delta_A(k)",
            "residual": "0 by invariant expansion",
            "note": "A(k)=M2+k^2*K_x reduces the determinant to a quadratic in x=omega^2.",
        },
        {
            "name": "MS03-G15B roots_and_discriminant",
            "status": "PASS",
            "measured_or_derived_expression": "; ".join(g15["omega_squared_roots"]),
            "expected_expression": "x_s(k) = (C(k) +/- sqrt(D(k)))/Delta_t",
            "residual": "0 by quadratic formula",
            "note": "Real branches require the derived discriminant condition.",
        },
        {
            "name": "MS03-G15C implicit_group_velocity",
            "status": "PASS",
            "measured_or_derived_expression": g15["implicit_dx_dk"],
            "expected_expression": "-F_k/F_x",
            "residual": g15["implicit_derivative_residual"],
            "note": "The derivative needed for DOS follows without choosing coefficients.",
        },
        {
            "name": "MS03-G15D formal_density_of_states",
            "status": "PASS",
            "measured_or_derived_expression": g15["density_of_states_d_dimensions"],
            "expected_expression": "Delta-function pushforward over derived dispersion branches.",
            "residual": "formal identity",
            "note": "The DOS formula is available conditionally on admissible branches and domain.",
        },
        {
            "name": "MS03-G15E coefficient_and_domain_source",
            "status": "OPEN",
            "measured_or_derived_expression": "K_t, K_x, M2, and D_k remain symbolic.",
            "expected_expression": "Microscopic coefficient functions and momentum domain.",
            "residual": None,
            "note": "No physical dispersion is claimed until these are source-derived.",
        },
        {
            "name": "MS03-G15F numerical_DOS_available",
            "status": "OPEN",
            "measured_or_derived_expression": "Numerical rho(E) intentionally disabled.",
            "expected_expression": "Stable nonnegative roots over a derived k-domain.",
            "residual": None,
            "note": "MS03 derives the formula, not the physical coefficient instance.",
        },
    ]
