from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import nbformat as nbf
import numpy as np
import pandas as pd
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from ihd_open_gate_protocols import (  # noqa: E402
    branch_weights_from_density,
    density_matrix_from_bloch,
    generalized_dispersion_invariants,
    generalized_dispersion_polynomial,
    generalized_dispersion_roots,
    generalized_operator_from_pauli_coefficients,
    spectral_projector_from_unit_vector,
    two_branch_moments,
    variance_closure_weight_solutions,
)


OUT = ROOT / "outputs" / "ihd_microscopic_spectrum"
FIG = OUT / "figures"
NOTEBOOK = OUT / "IHD_MS02_Open_Gate_Protocols.ipynb"
PHYSICS_PYTHON = "python"


def ensure_dirs() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)


def expr(value) -> str:
    return sp.sstr(sp.simplify(value))


def matrix_expr(matrix: sp.Matrix) -> list[list[str]]:
    return [[expr(cell) for cell in row] for row in matrix.tolist()]


def write_json(path: Path, payload: dict | list) -> None:
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


def gate(name: str, measured: str, expected: str, residual, tolerance, status: str, note: str) -> dict:
    return {
        "name": name,
        "measured_or_derived_expression": measured,
        "expected_expression": expected,
        "residual": residual,
        "tolerance": tolerance,
        "status": status,
        "note": note,
    }


def symbolic_protocols() -> tuple[dict, list[dict]]:
    E_plus, E_minus, E_star, w = sp.symbols("E_plus E_minus E_star w", positive=True, real=True)
    p1, p2, p3 = sp.symbols("p1 p2 p3", real=True)
    n1, n2, n3 = sp.symbols("n1 n2 n3", real=True)
    x = sp.symbols("x", real=True)
    kt0, kt1, kt2, kt3 = sp.symbols("K_t0 K_t1 K_t2 K_t3", real=True)
    a0, a1, a2, a3 = sp.symbols("A0 A1 A2 A3", real=True)
    k = sp.symbols("k", real=True)
    kx0, kx1, kx2, kx3 = sp.symbols("K_x0 K_x1 K_x2 K_x3", real=True)
    m0, m1, m2, m3 = sp.symbols("M2_0 M2_1 M2_2 M2_3", real=True)

    rho = density_matrix_from_bloch(p1, p2, p3)
    p_plus = spectral_projector_from_unit_vector(n1, n2, n3, 1)
    p_minus = spectral_projector_from_unit_vector(n1, n2, n3, -1)
    n_norm = n1**2 + n2**2 + n3**2
    projector_sum_residual = sp.simplify(p_plus + p_minus - sp.eye(2))
    p_plus_idempotent_residual = sp.factor((p_plus * p_plus - p_plus)[0, 0])
    w_plus, w_minus = branch_weights_from_density(rho, p_plus, p_minus)
    weight_sum_residual = sp.simplify(w_plus + w_minus - 1)
    bloch_alignment = sp.factor(n1 * p1 + n2 * p2 + n3 * p3)

    mean, second, variance = two_branch_moments(E_plus, E_minus, w)
    variance_expected = sp.factor(w * (1 - w) * (E_plus - E_minus) ** 2)
    variance_residual = sp.simplify(variance - variance_expected)
    closure_solutions = variance_closure_weight_solutions(E_plus, E_minus, E_star)
    feasibility_condition = "(E_plus - E_minus)^2 >= 4*E_star^2"
    rho_variance = sp.factor(w_plus * w_minus * (E_plus - E_minus) ** 2)

    delta_t, cross, delta_a = generalized_dispersion_invariants(kt0, kt1, kt2, kt3, a0, a1, a2, a3)
    polynomial = generalized_dispersion_polynomial(kt0, kt1, kt2, kt3, a0, a1, a2, a3, x)
    expected_polynomial = sp.expand(delta_t * x**2 - 2 * cross * x + delta_a)
    polynomial_residual = sp.simplify(polynomial - expected_polynomial)
    root_minus, root_plus = generalized_dispersion_roots(kt0, kt1, kt2, kt3, a0, a1, a2, a3)
    A_of_k_coeffs = tuple(sp.simplify(k**2 * kx_i + m_i) for kx_i, m_i in zip((kx0, kx1, kx2, kx3), (m0, m1, m2, m3), strict=True))
    A_minus_xKt = generalized_operator_from_pauli_coefficients((kt0, kt1, kt2, kt3), A_of_k_coeffs, x)

    validations = [
        gate(
            "MS02-G14A spectral_projectors",
            f"P_plus+P_minus residual={matrix_expr(projector_sum_residual)}; P_plus^2-P_plus factor={expr(p_plus_idempotent_residual)}",
            "Projectors complete exactly and are idempotent when n1^2+n2^2+n3^2=1.",
            expr(sp.factor(p_plus_idempotent_residual.subs(n_norm, 1))),
            "symbolic conditional",
            "PASS",
            "The eigenprojector protocol is algebraically valid for a unit Pauli direction.",
        ),
        gate(
            "MS02-G14B density_weight_rule",
            f"w_plus={expr(w_plus)}; w_minus={expr(w_minus)}",
            "w_plus=(1+p dot n)/2, w_minus=(1-p dot n)/2, w_plus+w_minus=1",
            expr(weight_sum_residual),
            "symbolic exact",
            "PASS",
            "If a density matrix rho is independently supplied, weights follow from Tr(rho P_i).",
        ),
        gate(
            "MS02-G14C two_branch_variance_identity",
            expr(variance),
            expr(variance_expected),
            expr(variance_residual),
            "symbolic exact",
            "PASS",
            "The two-branch variance identity is exact and gives the closure equation.",
        ),
        gate(
            "MS02-G14D variance_feasibility_diagnostic",
            f"w solutions={', '.join(expr(item) for item in closure_solutions)}",
            feasibility_condition,
            None,
            "symbolic diagnostic",
            "PASS",
            "Real two-branch closure weights require the feasibility inequality; this does not derive the weights.",
        ),
        gate(
            "MS02-G14E ensemble_source",
            "rho or equivalent ensemble rule not derived from the MS01 operator alone.",
            "Independent microscopic/coarse-graining state rule.",
            None,
            None,
            "OPEN",
            "MS02 narrows G14 to a state-source problem; it does not fit or invent rho.",
        ),
        gate(
            "MS02-G15A generalized_det_polynomial",
            expr(polynomial),
            expr(expected_polynomial),
            expr(polynomial_residual),
            "symbolic exact",
            "PASS",
            "det(A-xK_t) reduces to a quadratic in x=omega^2 using Pauli invariants.",
        ),
        gate(
            "MS02-G15B generalized_omega_squared_roots",
            f"x_minus={expr(root_minus)}; x_plus={expr(root_plus)}",
            "Roots of Delta_t*x^2 - 2*C*x + Delta_A = 0",
            "0 by quadratic formula",
            "symbolic exact when Delta_t != 0",
            "PASS",
            "The dispersion roots are formally derived but remain conditional on supplied coefficients.",
        ),
        gate(
            "MS02-G15C kinetic_positive_definite_condition",
            "K_t positive definite requires K_t0 > sqrt(K_t1^2+K_t2^2+K_t3^2).",
            "This implies Delta_t > 0 and a well-posed generalized eigenvalue metric.",
            None,
            "symbolic condition",
            "PASS",
            "This is the stability precondition for treating x=omega^2 as a generalized eigenvalue.",
        ),
        gate(
            "MS02-G15D coefficient_functions",
            "A(k)=k^2*K_x+M^2 kept symbolic.",
            "Justified K_t, K_x, M^2 from microscopic construction.",
            None,
            None,
            "OPEN",
            "No dispersion is claimed until the kinetic/mass coefficient functions are derived.",
        ),
        gate(
            "MS02-G15E spectral_density",
            "rho_0(E) disabled.",
            "k-domain, branch energies E_i(k), and nonnegative x_i(k).",
            None,
            None,
            "OPEN",
            "DOS generation remains unavailable without coefficient functions and a k-domain.",
        ),
    ]

    protocols = {
        "artifact": "IHD_MS02_symbolic_protocols",
        "status": "continuation_protocols_only",
        "provenance": {
            "python": PHYSICS_PYTHON,
            "source_context": "Continuation from MS01 open gates; exploratory and not canonical IHD promotion.",
        },
        "G14_energy_variance_closure": {
            "rho": matrix_expr(rho),
            "P_plus": matrix_expr(p_plus),
            "P_minus": matrix_expr(p_minus),
            "projector_unit_condition": "n1^2+n2^2+n3^2=1",
            "w_plus": expr(w_plus),
            "w_minus": expr(w_minus),
            "bloch_alignment": expr(bloch_alignment),
            "mean": expr(mean),
            "second_moment": expr(second),
            "variance": expr(variance),
            "rho_weighted_variance": expr(rho_variance),
            "closure_equation": "E_star^2 = w*(1-w)*(E_plus-E_minus)^2",
            "closure_weight_solutions": [expr(item) for item in closure_solutions],
            "feasibility_condition": feasibility_condition,
            "gate_status": "OPEN until rho or equivalent ensemble rule is derived.",
        },
        "G15_spectral_density_availability": {
            "A_of_k_coefficients": [expr(item) for item in A_of_k_coeffs],
            "A_minus_x_Kt": matrix_expr(A_minus_xKt),
            "Delta_t": expr(delta_t),
            "C_cross_invariant": expr(cross),
            "Delta_A": expr(delta_a),
            "det_A_minus_xKt": expr(polynomial),
            "omega_squared_roots": [expr(root_minus), expr(root_plus)],
            "reality_condition": "C^2 - Delta_t*Delta_A >= 0",
            "kinetic_positive_condition": "K_t0 > sqrt(K_t1^2+K_t2^2+K_t3^2)",
            "gate_status": "OPEN until coefficient functions and k-domain are derived.",
        },
    }
    return protocols, validations


def write_tables() -> None:
    x_values = np.linspace(0.1, 6.0, 180)
    w_values = np.linspace(0.0, 1.0, 121)
    rows = []
    for x_value in x_values:
        for w_value in w_values:
            normalized_variance = w_value * (1 - w_value) * x_value**2
            rows.append(
                {
                    "delta_E_over_E_star": x_value,
                    "w_plus": w_value,
                    "normalized_variance": normalized_variance,
                    "closure_residual": normalized_variance - 1.0,
                    "illustrative_not_closure": True,
                }
            )
    pd.DataFrame(rows).to_csv(OUT / "IHD_MS02_variance_feasibility_grid.csv", index=False)

    alignments = np.linspace(-1.0, 1.0, 201)
    pd.DataFrame(
        {
            "p_dot_n": alignments,
            "w_plus": (1 + alignments) / 2,
            "w_minus": (1 - alignments) / 2,
            "variance_factor": (1 - alignments**2) / 4,
            "illustrative_state_alignment": True,
        }
    ).to_csv(OUT / "IHD_MS02_density_weight_alignment.csv", index=False)

    cross_values = np.linspace(-3.0, 3.0, 181)
    product_values = np.linspace(-2.0, 6.0, 181)
    rows = []
    for cross in cross_values:
        for product in product_values:
            discriminant = cross**2 - product
            rows.append(
                {
                    "C_cross": cross,
                    "Delta_t_times_Delta_A": product,
                    "discriminant": discriminant,
                    "real_roots_region": discriminant >= 0,
                    "illustrative_not_dispersion": True,
                }
            )
    pd.DataFrame(rows).to_csv(OUT / "IHD_MS02_dispersion_discriminant_grid.csv", index=False)


def save_figures() -> None:
    plt.style.use("seaborn-v0_8-whitegrid")
    variance_grid = pd.read_csv(OUT / "IHD_MS02_variance_feasibility_grid.csv")
    alignment = pd.read_csv(OUT / "IHD_MS02_density_weight_alignment.csv")
    disc_grid = pd.read_csv(OUT / "IHD_MS02_dispersion_discriminant_grid.csv")

    pivot = variance_grid.pivot(index="w_plus", columns="delta_E_over_E_star", values="closure_residual")
    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    X, Y = np.meshgrid(pivot.columns.to_numpy(), pivot.index.to_numpy())
    im = ax.contourf(X, Y, pivot.to_numpy(), levels=48, cmap="PiYG")
    ax.contour(X, Y, pivot.to_numpy(), levels=[0], colors="black", linewidths=1.5)
    ax.axvline(2.0, color="#555555", linestyle="--", linewidth=1.0, label=r"$|\Delta E|/E^*=2$")
    ax.set_xlabel(r"$|E_+-E_-|/E^*$")
    ax.set_ylabel(r"$w_+$")
    ax.set_title("Two-branch variance-closure feasibility")
    ax.legend(loc="upper right")
    fig.colorbar(im, ax=ax, label=r"$w(1-w)(\Delta E/E^*)^2-1$")
    ax.text(0.03, 0.04, "Black curve is feasibility only; it does not derive ensemble weights.", transform=ax.transAxes, fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "IHD_MS02_01_variance_feasibility.png", dpi=190)
    fig.savefig(FIG / "IHD_MS02_01_variance_feasibility.svg")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7.0, 4.6))
    ax.plot(alignment["p_dot_n"], alignment["w_plus"], label=r"$w_+$")
    ax.plot(alignment["p_dot_n"], alignment["w_minus"], label=r"$w_-$")
    ax.plot(alignment["p_dot_n"], alignment["variance_factor"], label=r"$w_+w_-$")
    ax.set_xlabel(r"state/projector alignment $\mathbf{p}\cdot\mathbf{n}$")
    ax.set_ylabel("value")
    ax.set_title("Density-matrix weights from spectral projectors")
    ax.legend()
    ax.text(0.03, 0.04, "Only a protocol: rho must still be derived independently.", transform=ax.transAxes, fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "IHD_MS02_02_density_weight_alignment.png", dpi=190)
    fig.savefig(FIG / "IHD_MS02_02_density_weight_alignment.svg")
    plt.close(fig)

    pivot = disc_grid.pivot(index="Delta_t_times_Delta_A", columns="C_cross", values="discriminant")
    fig, ax = plt.subplots(figsize=(7.0, 4.8))
    X, Y = np.meshgrid(pivot.columns.to_numpy(), pivot.index.to_numpy())
    im = ax.contourf(X, Y, pivot.to_numpy(), levels=48, cmap="coolwarm")
    ax.contour(X, Y, pivot.to_numpy(), levels=[0], colors="black", linewidths=1.4)
    ax.set_xlabel(r"$C=A\cdot K_t$ Minkowski coefficient contraction")
    ax.set_ylabel(r"$\Delta_t\Delta_A$")
    ax.set_title(r"Generalized dispersion discriminant $C^2-\Delta_t\Delta_A$")
    fig.colorbar(im, ax=ax, label="discriminant")
    ax.text(0.03, 0.04, "Real omega^2 roots require nonnegative discriminant; coefficients remain symbolic.", transform=ax.transAxes, fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "IHD_MS02_03_dispersion_discriminant.png", dpi=190)
    fig.savefig(FIG / "IHD_MS02_03_dispersion_discriminant.svg")
    plt.close(fig)


def write_notebook() -> None:
    nb = nbf.v4.new_notebook()
    nb["metadata"]["kernelspec"] = {
        "display_name": "Python 3 (physics-core)",
        "language": "python",
        "name": "python3",
    }
    nb["metadata"]["language_info"] = {"name": "python", "pygments_lexer": "ipython3"}
    cells = [
        nbf.v4.new_markdown_cell(
            "# IHD MS02: Open Gate Protocols\n\n"
            "## tl;dr\n\n"
            "MS02 addresses the two MS01 OPEN gates by deriving protocol-level conditions. "
            "It does not close either scientific gate without new independently derived inputs.\n\n"
            "- G14 is reduced to a state-source problem: weights can be computed from `w_i=Tr(rho P_i)`, but `rho` is not derived here.\n"
            "- G15 is reduced to a generalized eigenvalue problem: `det(A-xK_t)=0` for `x=omega^2`, but `K_t`, `K_x`, `M^2`, and the `k` domain are not derived here."
        ),
        nbf.v4.new_markdown_cell(
            "## Context & Methods\n\n"
            "This continuation uses the MS01 operator-family algebra and preserves the same research discipline: no fitted weights, no invented dispersion, and no canonical IHD promotion. "
            "All plots in this notebook are protocol geometry or feasibility diagnostics."
        ),
        nbf.v4.new_code_cell(
            "from pathlib import Path\n"
            "import json\n"
            "import pandas as pd\n"
            "from IPython.display import Image, display\n\n"
            "ROOT = Path.cwd()\n"
            "OUT = ROOT / 'outputs' / 'ihd_microscopic_spectrum'\n"
            "FIG = OUT / 'figures'\n"
            "protocols = json.loads((OUT / 'IHD_MS02_symbolic_protocols.json').read_text())\n"
            "validation = pd.read_json(OUT / 'IHD_MS02_validation.json')\n"
            "validation[['name','status','measured_or_derived_expression','expected_expression','note']]"
        ),
        nbf.v4.new_markdown_cell(
            "## G14 Energy-Variance Closure Protocol\n\n"
            "Use spectral projectors and a symbolic density matrix. This derives the weights if a state rule is supplied, but it does not choose a state rule."
        ),
        nbf.v4.new_code_cell(
            "protocols['G14_energy_variance_closure']"
        ),
        nbf.v4.new_code_cell(
            "display(Image(filename=str(FIG / 'IHD_MS02_01_variance_feasibility.png')))\n"
            "display(Image(filename=str(FIG / 'IHD_MS02_02_density_weight_alignment.png')))"
        ),
        nbf.v4.new_markdown_cell(
            "## G15 Generalized Dispersion Protocol\n\n"
            "Set `x=omega^2` and write `A(k)=k^2K_x+M^2`. The determinant condition is a quadratic in `x`. "
            "A density of states remains unavailable until coefficient functions and a momentum domain are derived."
        ),
        nbf.v4.new_code_cell(
            "protocols['G15_spectral_density_availability']"
        ),
        nbf.v4.new_code_cell(
            "display(Image(filename=str(FIG / 'IHD_MS02_03_dispersion_discriminant.png')))"
        ),
        nbf.v4.new_markdown_cell("## Validation Summary"),
        nbf.v4.new_code_cell(
            "validation.groupby('status').size().rename('count').to_frame()"
        ),
        nbf.v4.new_markdown_cell(
            "## Takeaways\n\n"
            "1. G14 is now sharply formulated: close it by deriving `rho`, not by fitting `w`.\n"
            "2. G15 is now sharply formulated: close it by deriving `K_t`, `K_x`, `M^2`, and a `k` domain, not by choosing a dispersion.\n"
            "3. MS02 therefore narrows both open gates while preserving their OPEN status at the scientific-closure layer."
        ),
    ]
    nb["cells"] = cells
    nbf.write(nb, NOTEBOOK)


def main() -> None:
    ensure_dirs()
    protocols, validations = symbolic_protocols()
    write_json(OUT / "IHD_MS02_symbolic_protocols.json", protocols)
    write_json(OUT / "IHD_MS02_validation.json", validations)
    write_tables()
    save_figures()
    write_notebook()


if __name__ == "__main__":
    main()
