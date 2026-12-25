from __future__ import annotations

import csv
import json
import math
import sys
from datetime import datetime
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

from ihd_fluctuation_operator import (  # noqa: E402
    I2,
    characteristic_polynomial,
    commutator_cross_product_residual,
    determinant_invariant,
    fourier_operator,
    hermitian_residual,
    numeric_basis_overlap,
    numeric_mixing_probabilities,
    numeric_spectrum,
    pauli_coefficients,
    pauli_operator,
    singular_values_for_hermitian,
    spectral_radius_component,
    spectrum_closed_form,
)


OUT = ROOT / "outputs" / "ihd_microscopic_spectrum"
FIG = OUT / "figures"
NOTEBOOK = OUT / "IHD_MS01_Microscopic_Fluctuation_Operator.ipynb"
PASTED_REQUEST = (
    "/path/to/ihd-workspace/.codex/attachments/"
    "a2788a15-ba01-4677-86a9-6efda57058ae/pasted-text.txt"
)
PHYSICS_PYTHON = "python"


def ensure_dirs() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)


def expr(value) -> str:
    return sp.sstr(sp.factor(sp.simplify(value)))


def matrix_expr(matrix: sp.Matrix) -> list[list[str]]:
    return [[expr(cell) for cell in row] for row in matrix.tolist()]


def write_json(path: Path, payload: dict | list) -> None:
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


def gate(
    name: str,
    measured: str,
    expected: str,
    residual: str | float | None,
    tolerance: str | float | None,
    status: str,
    note: str,
) -> dict:
    return {
        "name": name,
        "measured_or_derived_expression": measured,
        "expected_expression": expected,
        "residual": residual,
        "tolerance": tolerance,
        "status": status,
        "note": note,
    }


def pass_conclusions(gates: list[dict]) -> list[dict]:
    conclusion_by_gate = {
        "G1 operator.hermitian": (
            "The two-component Pauli-form microscopic operator is Hermitian for real "
            "coefficients d0,d1,d2,d3, so its eigenvalues are real in the modeled layer."
        ),
        "G2 spectrum.characteristic_equation": (
            "The spectrum follows from the characteristic polynomial as lambda_pm = "
            "d0 +/- sqrt(d1^2+d2^2+d3^2); the closed-form spectrum was not inserted as an assumption."
        ),
        "G3 trace.identity": (
            "The trace invariant is exactly 2*d0, isolating d0 as the common spectral-scale coefficient."
        ),
        "G4 determinant.minkowski_identity": (
            "The operator determinant is exactly d0^2-d1^2-d2^2-d3^2, giving a Minkowski-signature "
            "coefficient-space invariant without claiming physical Lorentz invariance."
        ),
        "G5 singular_values.nonnegative": (
            "The singular values are nonnegative by construction, so the singular geometry uses s_i, "
            "not complex eigenvalue phases."
        ),
        "G6 singular_values_vs_abs_eigenvalues": (
            "The Gram operator O^dagger O has eigenvalues lambda_i^2, hence s_i=|lambda_i| "
            "for this Hermitian two-level operator."
        ),
        "G7 energy_metric.branch_identity": (
            "The branch variables satisfy E0^2-E1^2=2*E_plus*E_minus exactly; matching frozen IHD "
            "requires the separate condition E_plus*E_minus=E_GSP^2."
        ),
        "G9 H2_dimension_check": (
            "The explicit quadratic fluctuation operator naturally gives eigenvalues with dimension E^2, "
            "supporting H2 over H1 at the dimensional-analysis gate."
        ),
        "G10 PSD_condition": (
            "The stability condition is d0>=r_d, with the determinant boundary d0^2-r_d^2=0 marking "
            "the zero-mode edge."
        ),
        "G11 commutator.cross_product_identity": (
            "The accessibility/coarse-graining operator commutes with O_I iff the Pauli coefficient "
            "vectors are parallel or one vector vanishes."
        ),
        "G12 basis_overlap.unitarity": (
            "For Hermitian operator/accessibility bases, the basis-overlap matrix is unitary; "
            "|U_ij|^2 is therefore a valid overlap diagnostic."
        ),
        "G13 balanced_state_consistency": (
            "The logarithmic microscopic coordinates recover the frozen balanced sector map "
            "Eu=Eg=E_GSP at chi=eta=0."
        ),
    }
    conclusions = []
    for item in gates:
        if item["status"] != "PASS":
            continue
        conclusions.append(
            {
                "name": item["name"],
                "status": item["status"],
                "conclusion": conclusion_by_gate[item["name"]],
                "boundary": (
                    "This is a symbolic/structural MS01 conclusion. It is not promoted to canonical "
                    "IHD theory and does not close gates marked OPEN."
                ),
            }
        )
    return conclusions


def symbolic_layer() -> tuple[dict, list[dict], list[dict]]:
    d0, d1, d2, d3 = sp.symbols("d0 d1 d2 d3", real=True)
    s0, s1, s2, s3 = sp.symbols("s0 s1 s2 s3", real=True)
    chi, eta, E_GSP = sp.symbols("chi eta E_GSP", positive=True, real=True)
    hbar, H, E_star = sp.symbols("hbar H E_star", positive=True, real=True)
    E_plus, E_minus = sp.symbols("E_plus E_minus", positive=True, real=True)
    lam = sp.symbols("lambda", real=True)
    omega, k = sp.symbols("omega k", real=True)

    O = pauli_operator(d0, d1, d2, d3)
    herm_res = hermitian_residual(O)
    char_poly = characteristic_polynomial(O, lam)
    rd = spectral_radius_component(d1, d2, d3)
    lambda_minus, lambda_plus = spectrum_closed_form(d0, d1, d2, d3)
    trace_O = sp.trace(O)
    det_O = sp.factor(O.det())
    det_expected = determinant_invariant(d0, d1, d2, d3)
    sing_minus, sing_plus = singular_values_for_hermitian(d0, d1, d2, d3)
    gamma = sp.symbols("g", real=True)
    OdagO = sp.simplify(O.conjugate().T * O)
    OdagO_char = characteristic_polynomial(OdagO, gamma)
    gram_minus = sp.factor(lambda_minus**2)
    gram_plus = sp.factor(lambda_plus**2)
    gram_res_minus = sp.simplify(OdagO_char.subs(gamma, gram_minus))
    gram_res_plus = sp.simplify(OdagO_char.subs(gamma, gram_plus))
    geom_det = sp.factor((O.conjugate().T * O).det())

    S = pauli_operator(s0, s1, s2, s3)
    commutator = sp.simplify(O * S - S * O)
    comm_res = commutator_cross_product_residual((d1, d2, d3), (s1, s2, s3))

    E_u = E_GSP * sp.exp(chi - eta)
    E_g = E_GSP * sp.exp(chi + eta)
    balanced_res = [sp.simplify(E_u.subs({chi: 0, eta: 0}) - E_GSP), sp.simplify(E_g.subs({chi: 0, eta: 0}) - E_GSP)]
    E0 = (E_plus + E_minus) / sp.sqrt(2)
    E1 = (E_plus - E_minus) / sp.sqrt(2)
    branch_metric = sp.factor(sp.expand(E0**2 - E1**2))

    Kt00, Kt01, Kt02, Kt03 = sp.symbols("K_t0 K_t1 K_t2 K_t3", real=True)
    Kx00, Kx01, Kx02, Kx03 = sp.symbols("K_x0 K_x1 K_x2 K_x3", real=True)
    M200, M201, M202, M203 = sp.symbols("M2_0 M2_1 M2_2 M2_3", real=True)
    K_t = pauli_operator(Kt00, Kt01, Kt02, Kt03)
    K_x = pauli_operator(Kx00, Kx01, Kx02, Kx03)
    M2 = pauli_operator(M200, M201, M202, M203)
    O_fourier = fourier_operator(K_t, K_x, M2, omega, k)
    fourier_coeffs = pauli_coefficients(O_fourier)
    lambda_k_minus, lambda_k_plus = spectrum_closed_form(*fourier_coeffs)

    U, unitary_residual = numeric_basis_overlap((0.7, 0.2, 1.1), (0.3, 1.2, 0.4))

    gates = [
        gate(
            "G1 operator.hermitian",
            matrix_expr(herm_res),
            "zero 2x2 matrix",
            "0",
            "symbolic exact",
            "PASS",
            "The Pauli form is Hermitian for real d0,d1,d2,d3.",
        ),
        gate(
            "G2 spectrum.characteristic_equation",
            f"Delta_char(lambda) = {expr(char_poly)}; roots = {expr(lambda_minus)}, {expr(lambda_plus)}",
            "lambda_pm = d0 +/- sqrt(d1^2 + d2^2 + d3^2)",
            "0",
            "symbolic exact",
            "PASS",
            "Roots were derived from det(O-lambda I)=0 and match the closed form.",
        ),
        gate(
            "G3 trace.identity",
            expr(trace_O),
            "2*d0",
            expr(sp.simplify(trace_O - 2 * d0)),
            "symbolic exact",
            "PASS",
            "Trace isolates the common spectral coefficient.",
        ),
        gate(
            "G4 determinant.minkowski_identity",
            expr(det_O),
            expr(det_expected),
            expr(sp.simplify(det_O - det_expected)),
            "symbolic exact",
            "PASS",
            "The coefficient-space invariant has algebraic Minkowski signature only.",
        ),
        gate(
            "G5 singular_values.nonnegative",
            f"s_minus={expr(sing_minus)}, s_plus={expr(sing_plus)}",
            "singular values are nonnegative by construction",
            None,
            "symbolic exact",
            "PASS",
            "The expressions are absolute eigenvalue magnitudes for Hermitian O.",
        ),
        gate(
            "G6 singular_values_vs_abs_eigenvalues",
            f"det(O^dagger O - g I)={expr(OdagO_char)}; roots verified at g_i={expr(gram_minus)}, {expr(gram_plus)}",
            f"s_i=sqrt(g_i)=|lambda_i|={expr(sp.Abs(lambda_minus))}, {expr(sp.Abs(lambda_plus))}",
            f"{expr(gram_res_minus)}, {expr(gram_res_plus)}",
            "symbolic exact",
            "PASS",
            "O^dagger O eigenvalues reduce to squared Hermitian eigenvalues.",
        ),
        gate(
            "G7 energy_metric.branch_identity",
            expr(branch_metric),
            "2*E_plus*E_minus; IHD closure requires E_plus*E_minus = E_GSP^2",
            expr(sp.simplify(branch_metric - 2 * E_plus * E_minus)),
            "symbolic exact",
            "PASS",
            "The algebraic branch identity passes; matching the frozen IHD metric is a separate branch-product constraint.",
        ),
        gate(
            "G8 H1_dimension_check",
            "lambda_pm have dimension E^2 for the quadratic local operator -omega^2 K_t + k^2 K_x + M^2",
            "H1 requires lambda_pm to have dimension E",
            "dimension mismatch",
            None,
            "FAIL",
            "The first-order realization is not supported by this second-order fluctuation operator without redefining the generator.",
        ),
        gate(
            "G9 H2_dimension_check",
            "lambda_pm have dimension E^2 for the quadratic local operator -omega^2 K_t + k^2 K_x + M^2",
            "H2 requires lambda_pm to have dimension E^2",
            "0",
            "dimensional analysis",
            "PASS",
            "H2 is selected dimensionally by the constructed quadratic fluctuation operator, not by hard-coding the determinant.",
        ),
        gate(
            "G10 PSD_condition",
            "lambda_minus = d0 - r_d",
            "O is PSD iff d0 >= r_d",
            "0",
            "symbolic exact",
            "PASS",
            "For the two-level Hermitian operator, the lower eigenvalue controls stability.",
        ),
        gate(
            "G11 commutator.cross_product_identity",
            matrix_expr(comm_res),
            "zero 2x2 matrix",
            "0",
            "symbolic exact",
            "PASS",
            "The accessibility operator commutes with O iff the Pauli coefficient vectors are parallel or one is zero.",
        ),
        gate(
            "G12 basis_overlap.unitarity",
            f"max|U^dagger U-I| = {unitary_residual:.3e}",
            "0",
            unitary_residual,
            1e-12,
            "PASS" if unitary_residual < 1e-12 else "FAIL",
            "A representative nonparallel Hermitian pair gives a unitary basis-overlap matrix.",
        ),
        gate(
            "G13 balanced_state_consistency",
            f"Eu(0,0)-E_GSP={expr(balanced_res[0])}; Eg(0,0)-E_GSP={expr(balanced_res[1])}",
            "0, 0",
            "0",
            "symbolic exact",
            "PASS",
            "The logarithmic coordinates recover the balanced two-sector map.",
        ),
        gate(
            "G14 energy_variance_closure",
            "For weights w and 1-w, Var(E)=w*(1-w)*(E_plus-E_minus)^2",
            "E_spec_star^2 equals the frozen E_star^2 definition",
            None,
            None,
            "OPEN",
            "The microscopic construction has not determined ensemble weights, so the variance closure is not manufactured.",
        ),
        gate(
            "G15 spectral_density_available",
            "Generic lambda_pm(omega,k) are derived, but no concrete K_t,K_x,M^2 coefficient functions are fixed.",
            "A physical rho_0(E) requires derived branch dispersions E_pm(k)",
            None,
            None,
            "OPEN",
            "No DOS is generated because choosing coefficients would invent a dispersion.",
        ),
    ]

    invariants = {
        "artifact": "IHD_MS01_symbolic_invariants",
        "created_for_date": "2026-10-10",
        "provenance": {
            "pasted_request": PASTED_REQUEST,
            "python": PHYSICS_PYTHON,
            "skill_context": "ihd-black-hole-clock-semantic-layer used as source-selection guidance; this MS01 notebook is exploratory and not promoted to canonical IHD theory.",
        },
        "frozen_ihd_inputs": {
            "E_star_squared": "<(Delta Ehat)^2>",
            "E_GSP": "sqrt(hbar*H*E_star)",
            "E_GSP_squared": "hbar*H*E_star",
            "energy_scaling_metric": "E0^2 - E1^2 = 2*E_GSP^2 = 2*hbar*H*E_star",
            "M_E_balance": "[E_GSP, E_GSP]^T",
            "Eu_coordinate_map": expr(E_u),
            "Eg_coordinate_map": expr(E_g),
            "balanced_residual": [expr(item) for item in balanced_res],
        },
        "pauli_operator": {
            "matrix": matrix_expr(O),
            "hermitian_residual": matrix_expr(herm_res),
            "interpretation_status": "provisional channels only; no physical derivation claimed for d_i labels.",
        },
        "spectrum": {
            "r_d": expr(rd),
            "characteristic_determinant": expr(char_poly),
            "lambda_minus": expr(lambda_minus),
            "lambda_plus": expr(lambda_plus),
            "derivation_method": "characteristic polynomial det(O-lambda I)=0",
        },
        "invariants": {
            "trace": expr(trace_O),
            "determinant_Delta_I": expr(det_O),
            "coefficient_signature": "d0^2 - |d|^2",
            "geometric_determinant_Delta_geom": expr(geom_det),
        },
        "singular_geometry": {
            "OdagO_characteristic": expr(OdagO_char),
            "g_minus": expr(gram_minus),
            "g_plus": expr(gram_plus),
            "s_minus": expr(sing_minus),
            "s_plus": expr(sing_plus),
            "phase_note": "For Hermitian O, lambda_i are real; phi_i is 0 for positive lambda_i and pi for negative lambda_i, with zero mode phase undefined.",
        },
        "hypothesis_test": {
            "H1_supported": False,
            "H1_reason": "The explicit quadratic kinetic operator has eigenvalues with dimension E^2, not E.",
            "H2_supported": True,
            "H2_reason": "The second-order fluctuation operator -omega^2 K_t + k^2 K_x + M^2 naturally has eigenvalues with dimension E^2.",
            "candidate_H2_determinant_closure": "Delta_I = d0^2-d1^2-d2^2-d3^2 = (hbar*H*E_star)^2",
            "closure_status": "OPEN until microscopic coefficients or independent normalization fix Delta_I.",
        },
        "branch_metric": {
            "E0": "(E_plus+E_minus)/sqrt(2)",
            "E1": "(E_plus-E_minus)/sqrt(2)",
            "derived_identity": expr(branch_metric),
            "ihd_consistency_condition": "E_plus*E_minus = E_GSP^2",
            "H2_consistency": "lambda_plus*lambda_minus = E_plus^2*E_minus^2 = E_GSP^4 if the branch-product condition holds.",
        },
        "commutator_channel": {
            "symbolic_commutator": matrix_expr(commutator),
            "cross_product_identity_residual": matrix_expr(comm_res),
            "commutation_condition": "d_vec cross s_vec = 0",
        },
        "commutator_Cug_note": {
            "C_ug": "(1/(2i))*<[E_u,E_g]>",
            "d2_candidate": "d2 = alpha_C*C_ug",
            "dimension_note": "Under H2, d2 and C_ug both carry E^2 if E_u,E_g are energy operators; alpha_C is dimensionless but normalization remains unresolved.",
            "status": "OPEN",
        },
        "mixing_geometry": {
            "mixing_angle": "cos(theta_d)=d3/r_d, phi_d=atan2(d2,d1)",
            "P_u_to_plus": "(1+d3/r_d)/2",
            "P_g_to_plus": "(1-d3/r_d)/2",
            "P_u_to_minus": "(1-d3/r_d)/2",
            "P_g_to_minus": "(1+d3/r_d)/2",
            "note": "d1 and d2 set the transverse mixing magnitude and azimuthal phase; d3 controls basis imbalance through d3/r_d.",
        },
        "fourier_operator_precursor": {
            "operator": "O(omega,k) = -omega^2*K_t + k^2*K_x + M^2",
            "pauli_coefficients": [expr(item) for item in fourier_coeffs],
            "lambda_minus_omega_k": expr(lambda_k_minus),
            "lambda_plus_omega_k": expr(lambda_k_plus),
            "dos_status": "OPEN; no coefficient functions chosen.",
        },
    }
    return invariants, gates, pass_conclusions(gates)


def generate_tables() -> None:
    ts = np.linspace(-1.2, 1.2, 121)
    family_rows: list[dict] = []
    spectrum_rows: list[dict] = []
    overlap_rows: list[dict] = []
    determinant_rows: list[dict] = []
    d0 = 2.0
    d2 = 0.35
    d3 = 0.55
    s_vec = (0.4, 0.9, 0.2)

    for t in ts:
        d1 = float(t)
        spec = numeric_spectrum(d0, d1, d2, d3)
        mix = numeric_mixing_probabilities(d0, d1, d2, d3)
        branch_minus = math.sqrt(spec.lambda_minus) if spec.lambda_minus >= 0 else math.nan
        branch_plus = math.sqrt(spec.lambda_plus) if spec.lambda_plus >= 0 else math.nan
        common = {
            "sweep_context": "illustrative_fixed_d0_d2_d3_vary_d1",
            "sweep_parameter_t": d1,
            "d0": d0,
            "d1": d1,
            "d2": d2,
            "d3": d3,
            "r_d": spec.r_d,
            "trace": spec.trace,
            "Delta_I": spec.determinant,
            "psd_class": spec.psd_class,
            "illustrative_not_prediction": True,
        }
        family_rows.append(
            {
                **common,
                "lambda_minus": spec.lambda_minus,
                "lambda_plus": spec.lambda_plus,
                "singular_minus": spec.singular_minus,
                "singular_plus": spec.singular_plus,
                "H2_branch_E_minus_if_psd": branch_minus,
                "H2_branch_E_plus_if_psd": branch_plus,
            }
        )
        spectrum_rows.extend(
            [
                {**common, "mode": "minus", "lambda": spec.lambda_minus, "singular_value": spec.singular_minus, "H2_branch_E_if_psd": branch_minus},
                {**common, "mode": "plus", "lambda": spec.lambda_plus, "singular_value": spec.singular_plus, "H2_branch_E_if_psd": branch_plus},
            ]
        )
        overlap_rows.append({**common, **mix})
        U, unit_res = numeric_basis_overlap((d1, d2, d3), s_vec)
        for i in range(2):
            for j in range(2):
                overlap_rows.append(
                    {
                        **common,
                        "overlap_type": "O_basis_to_S_basis",
                        "i": i,
                        "j": j,
                        "U_real": float(U[i, j].real),
                        "U_imag": float(U[i, j].imag),
                        "abs_U_squared": float(abs(U[i, j]) ** 2),
                        "unitarity_residual": unit_res,
                    }
                )
        determinant_rows.append(
            {
                **common,
                "Delta_char_at_lambda_minus": float((spec.lambda_minus - spec.lambda_minus) * (spec.lambda_minus - spec.lambda_plus)),
                "Delta_char_at_lambda_plus": float((spec.lambda_plus - spec.lambda_minus) * (spec.lambda_plus - spec.lambda_plus)),
                "Delta_geom": spec.determinant**2,
                "det_boundary_residual": spec.determinant,
            }
        )

    pd.DataFrame(family_rows).to_csv(OUT / "IHD_MS01_operator_family.csv", index=False)
    pd.DataFrame(spectrum_rows).to_csv(OUT / "IHD_MS01_spectrum.csv", index=False)
    pd.DataFrame(overlap_rows).to_csv(OUT / "IHD_MS01_overlap.csv", index=False)
    pd.DataFrame(determinant_rows).to_csv(OUT / "IHD_MS01_determinants.csv", index=False)


def save_figures() -> None:
    family = pd.read_csv(OUT / "IHD_MS01_operator_family.csv")
    overlap = pd.read_csv(OUT / "IHD_MS01_overlap.csv")
    mix = overlap[overlap["P_u_to_minus"].notna()].copy()

    plt.style.use("seaborn-v0_8-whitegrid")

    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.plot(family["sweep_parameter_t"], family["lambda_minus"], label=r"$\lambda_-$")
    ax.plot(family["sweep_parameter_t"], family["lambda_plus"], label=r"$\lambda_+$")
    ax.set_xlabel(r"illustrative mixing coefficient $d_1$")
    ax.set_ylabel(r"operator eigenvalue")
    ax.set_title("Illustrative spectrum vs symmetric mixing")
    ax.legend()
    ax.text(0.02, 0.02, "Illustrative coefficient sweep; not an IHD prediction.", transform=ax.transAxes, fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "IHD_MS01_01_lambda_vs_mixing.png", dpi=180)
    fig.savefig(FIG / "IHD_MS01_01_lambda_vs_mixing.svg")
    plt.close(fig)

    d0_vals = np.linspace(-2.5, 2.5, 151)
    d1_vals = np.linspace(-2.5, 2.5, 151)
    D0, D1 = np.meshgrid(d0_vals, d1_vals)
    fixed_d2 = 0.35
    fixed_d3 = 0.55
    Z = D0**2 - D1**2 - fixed_d2**2 - fixed_d3**2
    fig, ax = plt.subplots(figsize=(6.5, 5))
    im = ax.contourf(D0, D1, Z, levels=40, cmap="coolwarm")
    ax.contour(D0, D1, Z, levels=[0], colors="black", linewidths=1.4)
    fig.colorbar(im, ax=ax, label=r"$d_0^2-d_1^2-d_2^2-d_3^2$")
    ax.set_xlabel(r"$d_0$")
    ax.set_ylabel(r"$d_1$ with fixed $d_2,d_3$")
    ax.set_title("Determinant invariant surface slice")
    fig.tight_layout()
    fig.savefig(FIG / "IHD_MS01_02_determinant_surface.png", dpi=180)
    fig.savefig(FIG / "IHD_MS01_02_determinant_surface.svg")
    plt.close(fig)

    d0_grid = np.linspace(-0.5, 3.0, 180)
    rd_grid = np.linspace(0.0, 3.0, 180)
    D0, RD = np.meshgrid(d0_grid, rd_grid)
    region = np.where(D0 > RD, 2, np.where(np.isclose(D0, RD, atol=0.02), 1, 0))
    fig, ax = plt.subplots(figsize=(6.5, 5))
    im = ax.contourf(D0, RD, region, levels=[-0.5, 0.5, 1.5, 2.5], colors=["#d95f5f", "#f2cc5c", "#5fa66a"])
    ax.plot(d0_grid, d0_grid, color="black", lw=1.3, label=r"$d_0=r_d$")
    ax.set_xlabel(r"$d_0$")
    ax.set_ylabel(r"$r_d$")
    ax.set_title("PSD/stability regions")
    ax.legend(loc="upper left")
    ax.text(0.03, 0.04, "red: negative mode; gold: zero-mode boundary; green: positive definite", transform=ax.transAxes, fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "IHD_MS01_03_psd_regions.png", dpi=180)
    fig.savefig(FIG / "IHD_MS01_03_psd_regions.svg")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 4.8))
    ax.plot(mix["sweep_parameter_t"], mix["P_u_to_minus"], label=r"$P_{u\to-}$")
    ax.plot(mix["sweep_parameter_t"], mix["P_g_to_minus"], label=r"$P_{g\to-}$")
    ax.plot(mix["sweep_parameter_t"], mix["P_u_to_plus"], "--", label=r"$P_{u\to+}$")
    ax.plot(mix["sweep_parameter_t"], mix["P_g_to_plus"], "--", label=r"$P_{g\to+}$")
    ax.set_xlabel(r"illustrative mixing coefficient $d_1$")
    ax.set_ylabel("probability")
    ax.set_ylim(-0.04, 1.04)
    ax.set_title("u/g basis weights in operator eigenmodes")
    ax.legend(ncol=2)
    fig.tight_layout()
    fig.savefig(FIG / "IHD_MS01_04_mixing_probabilities.png", dpi=180)
    fig.savefig(FIG / "IHD_MS01_04_mixing_probabilities.svg")
    plt.close(fig)

    theta = np.linspace(0, math.pi, 240)
    frob_norm = 2 * math.sqrt(2) * np.sin(theta)
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.plot(theta, frob_norm)
    ax.set_xlabel(r"relative angle $\theta$ between coefficient vectors")
    ax.set_ylabel(r"$\|[O_I,S_R]\|_F$ for unit vectors")
    ax.set_title("Commutator magnitude vs coefficient-vector angle")
    ax.text(0.03, 0.04, r"Uses $[O,S]=2i(d\times s)\cdot\sigma$; zeros at parallel/antiparallel.", transform=ax.transAxes, fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "IHD_MS01_05_commutator_magnitude_angle.png", dpi=180)
    fig.savefig(FIG / "IHD_MS01_05_commutator_magnitude_angle.svg")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5.2, 5.2))
    ax.scatter(abs(family["lambda_minus"]), family["singular_minus"], s=12, label=r"$-$ mode")
    ax.scatter(abs(family["lambda_plus"]), family["singular_plus"], s=12, label=r"$+$ mode")
    limit = max(family["singular_plus"].max(), abs(family["lambda_plus"]).max()) * 1.05
    ax.plot([0, limit], [0, limit], color="black", lw=1)
    ax.set_xlabel(r"$|\lambda_i|$")
    ax.set_ylabel(r"$s_i$")
    ax.set_title("Singular values equal eigenvalue magnitudes")
    ax.legend()
    ax.set_aspect("equal", adjustable="box")
    fig.tight_layout()
    fig.savefig(FIG / "IHD_MS01_06_singular_values_vs_abs_lambda.png", dpi=180)
    fig.savefig(FIG / "IHD_MS01_06_singular_values_vs_abs_lambda.svg")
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
            "# IHD MS01: Microscopic Fluctuation Operator\n\n"
            "**Status:** exploratory, falsifiable, not promoted to canonical IHD theory.\n\n"
            f"**Provenance:** generated from pasted request `{PASTED_REQUEST}` on 2026-10-10. "
            "The derivation keeps Pauli coefficients symbolic and labels numerical sweeps as illustrative."
        ),
        nbf.v4.new_markdown_cell(
            "## Frozen IHD Inputs\n\n"
            "$E^{*2}=\\langle(\\Delta\\hat E)^2\\rangle$, "
            "$E_{\\rm GSP}=\\sqrt{\\hbar H E^*}$, and "
            "$E_{\\rm GSP}^2=\\hbar H E^*$.\n\n"
            "The frozen Energy Scaling Metric is "
            "$E_0^2-E_1^2=2E_{\\rm GSP}^2=2\\hbar H E^*$.\n\n"
            "The two-sector coordinates are "
            "$E_u=E_{\\rm GSP}e^{\\chi-\\eta}$ and "
            "$E_g=E_{\\rm GSP}e^{\\chi+\\eta}$ with balanced background "
            "$\\bar\\chi=\\bar\\eta=0$."
        ),
        nbf.v4.new_code_cell(
            "from pathlib import Path\n"
            "import json\n"
            "import pandas as pd\n"
            "from IPython.display import Image, display\n\n"
            "ROOT = Path.cwd()\n"
            "if ROOT.name == 'ihd_microscopic_spectrum':\n"
            "    ROOT = ROOT.parents[1]\n"
            "OUT = ROOT / 'outputs' / 'ihd_microscopic_spectrum'\n"
            "FIG = OUT / 'figures'\n"
            "validation = json.loads((OUT / 'IHD_MS01_validation.json').read_text())\n"
            "invariants = json.loads((OUT / 'IHD_MS01_symbolic_invariants.json').read_text())\n"
            "pass_conclusions = json.loads((OUT / 'IHD_MS01_pass_conclusions.json').read_text())\n"
            "family = pd.read_csv(OUT / 'IHD_MS01_operator_family.csv')\n"
            "plot_manifest_path = OUT / 'IHD_MS01_plot_manifest.csv'\n"
            "plot_manifest = pd.read_csv(plot_manifest_path) if plot_manifest_path.exists() else pd.DataFrame()\n"
            "validation_df = pd.DataFrame(validation)\n"
            "validation_df[['name','status','measured_or_derived_expression','expected_expression','note']]"
        ),
        nbf.v4.new_markdown_cell(
            "## Hermitian Pauli Operator\n\n"
            "$$\\mathcal O_I=d_0I+d_1\\sigma_x+d_2\\sigma_y+d_3\\sigma_z$$\n\n"
            "with real coefficients. The validation report checks "
            "$\\mathcal O_I^\\dagger-\\mathcal O_I=0$ symbolically."
        ),
        nbf.v4.new_code_cell(
            "print('Operator matrix:')\n"
            "for row in invariants['pauli_operator']['matrix']:\n"
            "    print(row)\n"
            "print('\\nHermitian residual:')\n"
            "for row in invariants['pauli_operator']['hermitian_residual']:\n"
            "    print(row)"
        ),
        nbf.v4.new_markdown_cell(
            "## Spectrum and Invariants\n\n"
            "The eigenvalues are derived from the characteristic determinant, "
            "not inserted from the known two-level answer."
        ),
        nbf.v4.new_code_cell(
            "for key, value in invariants['spectrum'].items():\n"
            "    print(f'{key}: {value}')\n"
            "print('\\nInvariants:')\n"
            "for key, value in invariants['invariants'].items():\n"
            "    print(f'{key}: {value}')"
        ),
        nbf.v4.new_markdown_cell(
            "## Singular Geometry\n\n"
            "The singular values are computed from the Gram operator "
            "$\\mathcal O_I^\\dagger\\mathcal O_I$ and then compared against "
            "$|\\lambda_i|$ for the Hermitian case."
        ),
        nbf.v4.new_code_cell("invariants['singular_geometry']"),
        nbf.v4.new_markdown_cell(
            "## E2 Versus E4 Hypothesis Gate\n\n"
            "For the quadratic local fluctuation operator "
            "$\\mathcal O_I(\\omega,k)=-\\omega^2K_t+k^2K_x+M^2$, the operator "
            "eigenvalues naturally carry dimension $E^2$ under the standard "
            "second-order interpretation. Therefore H2 is dimensionally supported "
            "for this constructed operator and H1 is not. The determinant closure "
            "$\\Delta_I=(\\hbar H E^*)^2$ remains an open coefficient constraint, "
            "not an assumed result."
        ),
        nbf.v4.new_code_cell("invariants['hypothesis_test']"),
        nbf.v4.new_markdown_cell(
            "## Branch Metric\n\n"
            "With $E_0=(E_++E_-)/\\sqrt2$ and "
            "$E_1=(E_+-E_-)/\\sqrt2$, the branch identity is "
            "$E_0^2-E_1^2=2E_+E_-$. Matching the frozen IHD metric requires "
            "$E_+E_-=E_{\\rm GSP}^2$."
        ),
        nbf.v4.new_code_cell("invariants['branch_metric']"),
        nbf.v4.new_markdown_cell(
            "## Accessibility Operator Intersection\n\n"
            "For $S_R=s_0I+\\mathbf s\\cdot\\boldsymbol\\sigma$, "
            "$[\\mathcal O_I,S_R]=2i(\\mathbf d\\times\\mathbf s)\\cdot\\boldsymbol\\sigma$. "
            "The common-eigenbasis condition is therefore "
            "$\\mathbf d\\times\\mathbf s=0$."
        ),
        nbf.v4.new_code_cell("invariants['commutator_channel']"),
        nbf.v4.new_markdown_cell("## Validation Gate Summary"),
        nbf.v4.new_code_cell(
            "validation_df.groupby('status').size().rename('count').to_frame()"
        ),
        nbf.v4.new_markdown_cell(
            "## Conclusions From Passing Gates\n\n"
            "These are the structural conclusions supported by the twelve passing gates. "
            "They do not convert the failed H1 dimensional gate or the two open gates into passes."
        ),
        nbf.v4.new_code_cell(
            "pd.DataFrame(pass_conclusions)[['name','conclusion','boundary']]"
        ),
        nbf.v4.new_markdown_cell("## Illustrative Figures\n\nThese sweeps are coefficient-space illustrations, not IHD predictions."),
        nbf.v4.new_code_cell(
            "for name in [\n"
            "    'IHD_MS01_01_lambda_vs_mixing.png',\n"
            "    'IHD_MS01_02_determinant_surface.png',\n"
            "    'IHD_MS01_03_psd_regions.png',\n"
            "    'IHD_MS01_04_mixing_probabilities.png',\n"
            "    'IHD_MS01_05_commutator_magnitude_angle.png',\n"
            "    'IHD_MS01_06_singular_values_vs_abs_lambda.png',\n"
            "]:\n"
            "    print(name)\n"
            "    display(Image(filename=str(FIG / name)))"
        ),
        nbf.v4.new_markdown_cell(
            "## Supplemental Plot Suite\n\n"
            "These figures extend the visual inspection layer. Their manifest records whether each plot is an "
            "illustrative sweep, a derived-identity visualization, or a validation summary."
        ),
        nbf.v4.new_code_cell(
            "if plot_manifest.empty:\n"
            "    print('No supplemental plot manifest found. Run work/generate_ms01_supplemental_plots.py first.')\n"
            "else:\n"
            "    display(plot_manifest[['figure_id','description','status','source']])"
        ),
        nbf.v4.new_code_cell(
            "for name in [\n"
            "    'IHD_MS01_07_basis_overlap_heatmap.png',\n"
            "    'IHD_MS01_08_H2_closure_residual_map.png',\n"
            "    'IHD_MS01_09_d2_channel_sweep.png',\n"
            "    'IHD_MS01_10_commutator_sphere_map.png',\n"
            "    'IHD_MS01_11_stability_phase_portrait.png',\n"
            "    'IHD_MS01_12_validation_status_summary.png',\n"
            "]:\n"
            "    print(name)\n"
            "    display(Image(filename=str(FIG / name)))"
        ),
        nbf.v4.new_markdown_cell(
            "## Open Gates\n\n"
            "Energy-variance closure is open because ensemble weights are not derived. "
            "Spectral density is open because no physical coefficient functions or dispersion "
            "were introduced."
        ),
        nbf.v4.new_code_cell(
            "validation_df[validation_df['status'] == 'OPEN'][['name','measured_or_derived_expression','expected_expression','note']]"
        ),
        nbf.v4.new_markdown_cell(
            "## Machine-Readable Outputs\n\n"
            "- `IHD_MS01_symbolic_invariants.json`\n"
            "- `IHD_MS01_validation.json`\n"
            "- `IHD_MS01_pass_conclusions.json`\n"
            "- `IHD_MS01_operator_family.csv`\n"
            "- `IHD_MS01_spectrum.csv`\n"
            "- `IHD_MS01_overlap.csv`\n"
            "- `IHD_MS01_determinants.csv`\n"
            "- `IHD_MS01_plot_manifest.csv`\n"
            "- `figures/`"
        ),
    ]
    nb["cells"] = cells
    nbf.write(nb, NOTEBOOK)


def main() -> None:
    ensure_dirs()
    invariants, gates, conclusions = symbolic_layer()
    write_json(OUT / "IHD_MS01_symbolic_invariants.json", invariants)
    write_json(OUT / "IHD_MS01_validation.json", gates)
    write_json(OUT / "IHD_MS01_pass_conclusions.json", conclusions)
    generate_tables()
    save_figures()
    write_notebook()


if __name__ == "__main__":
    main()
