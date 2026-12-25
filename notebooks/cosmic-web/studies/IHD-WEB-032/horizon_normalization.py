"""WEB-032: conditional horizon/oscillator normalization compatibility.

Analytic identities and synthetic finite-Hilbert-space controls only.
No measured abundance, fitted Hubble parameter, or observational dataset enters.
Run this file directly, or run build_notebook.py to capture actual cell output.
"""
from pathlib import Path
import csv
import json
import platform

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy
from scipy.optimize import minimize_scalar
from scipy.special import logsumexp, xlogy
import sympy as sp

HERE = Path(__file__).resolve().parent
X_CRIT = 2.0 * np.arcsinh(0.5)
NU_CRIT = np.sqrt(5.0) / 2.0
TOL = 5e-11


def oscillator_entropy(nu):
    """Dimensionless Gibbs entropy at action weight nu=n+1/2, in nats."""
    a = np.asarray(nu, dtype=float)
    n = a - 0.5
    if np.any(n < 0):
        raise ValueError("The retained-half-quantum convention requires nu >= 1/2")
    # log(1+n) + n*log(1+1/n), with the n=0 limit taken explicitly.
    result = np.log1p(n)
    result = result + np.multiply(n, np.log1p(np.divide(1., n, out=np.zeros_like(n), where=n > 0)))
    return float(result) if result.ndim == 0 else result


def symbolic_checks():
    H, c, G, hbar = sp.symbols("H c G hbar", positive=True)
    ell2 = hbar * G / c**3
    R = c / H
    area, volume = 4 * sp.pi * R**2, 4 * sp.pi * R**3 / 3
    info = area / (4 * ell2)
    eps = 3 * c**2 * H**2 / (8 * sp.pi * G)
    e0, kT = 2 * hbar * H, hbar * H / (2 * sp.pi)
    X = info / (4 * sp.pi * volume)
    n = sp.symbols("n", positive=True)
    nu = n + sp.Rational(1, 2)
    s = (n + 1) * sp.log(n + 1) - n * sp.log(n)
    residuals = {
        "E0_over_kT": e0 / kT - 4 * sp.pi,
        "horizon_energy_count": eps * volume / e0 - info / (4 * sp.pi),
        "X_area_to_volume": X - 3 * H / (16 * sp.pi * c * ell2),
        "X_equals_eps_over_E0": X - eps / e0,
        "branch_A_substitution_is_identity": 32 * sp.pi * G * hbar**2 * X**2 / (3 * c**2) - eps,
        "entropy_ratio_derivative": sp.diff(s / nu, n) + sp.log(n * (n + 1)) / (2 * nu**2),
        "critical_action_product": (sp.sqrt(5) / 2)**2 - sp.Rational(1, 4) - 1,
    }
    result = {}
    for key, value in residuals.items():
        reduced = sp.simplify(sp.expand_log(value, force=True))
        assert reduced == 0, (key, reduced)
        result[key] = str(reduced)
    return result


def fock_control(cutoff, gap_ratio=1.0):
    """Direct Fock sums at beta=xcrit/Egap; energy units are Egap."""
    levels = gap_ratio * (np.arange(cutoff, dtype=float) + .5)
    log_weights = -X_CRIT * levels
    log_z = float(logsumexp(log_weights))
    p = np.exp(log_weights - log_z)
    energy = float(p @ levels)
    entropy = float(-np.sum(xlogy(p, p)))
    analytic_log_z = float(-np.log(2 * np.sinh(X_CRIT * gap_ratio / 2)))
    return {
        "cutoff": cutoff, "mode_energy_over_gap": gap_ratio,
        "log_Z": log_z, "analytic_log_Z": analytic_log_z,
        "U_over_gap": energy, "entropy_nats": entropy,
        "entropy_over_U_in_gap_units": entropy / energy,
        "log_Z_error": abs(log_z - analytic_log_z),
        "gibbs_entropy_identity_error": abs(entropy - X_CRIT * energy - log_z),
    }


def density_matrix_controls():
    """Correlated/coherent finite states; this checks the theorem, not a fit.

    Two retained bosonic modes, truncated to 10 levels each. States supported
    here are also states on the full Fock space with zero weight above cutoff.
    The comparison Gibbs state is normalized within the same finite subspace.
    """
    rng = np.random.default_rng(32013)
    cutoff = 10
    levels = np.add.outer(np.arange(cutoff) + .5, 1.7 * (np.arange(cutoff) + .5)).ravel()
    dim = len(levels)
    log_z = float(logsumexp(-X_CRIT * levels))
    log_sigma = -X_CRIT * levels - log_z
    thermal = np.diag(np.exp(log_sigma)).astype(complex)
    assert log_z < 0
    rows = []
    for i in range(32):
        A = rng.normal(size=(dim, dim)) + 1j * rng.normal(size=(dim, dim))
        rho = A @ A.conj().T
        rho /= np.trace(rho)
        mix = (i + 1) / 32
        rho = (1 - mix) * thermal + mix * rho
        if i == 0:
            rho = thermal.copy()
        if i == 1:
            # Coherent entangled pure state, embedded in the two-mode basis.
            psi = np.zeros(dim, dtype=complex)
            psi[0], psi[cutoff + 1] = 1 / np.sqrt(2), 1j / np.sqrt(2)
            rho = np.outer(psi, psi.conj())
        eigenvalues = np.linalg.eigvalsh(rho)
        assert eigenvalues.min() > -TOL
        eigenvalues = np.clip(eigenvalues, 0, None)
        entropy = float(-np.sum(xlogy(eigenvalues, eigenvalues)))
        diagonal = np.diag(rho).real
        energy = float(diagonal @ levels)
        relative_entropy = float(-entropy - diagonal @ log_sigma)
        slack = X_CRIT * energy - entropy
        residual = abs(slack - (relative_entropy - log_z))
        assert relative_entropy > -TOL and slack > -TOL and residual < TOL
        rows.append({
            "state": i, "entropy_nats": entropy, "U_over_gap": energy,
            "relative_entropy_to_comparison_Gibbs": relative_entropy,
            "bound_slack": slack, "certificate_residual": residual,
            "off_diagonal_norm": float(np.linalg.norm(rho - np.diag(diagonal))),
        })
    return {
        "seed": 32013, "states": len(rows), "cutoff_per_mode": cutoff,
        "mode_energies_over_gap": [1., 1.7], "comparison_log_Z": log_z,
        "min_slack": min(r["bound_slack"] for r in rows),
        "min_relative_entropy": min(r["relative_entropy_to_comparison_Gibbs"] for r in rows),
        "max_certificate_residual": max(r["certificate_residual"] for r in rows),
        "rows": rows,
    }


def make_figure(rows):
    plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.4), constrained_layout=True)
    nu = np.geomspace(.500001, 30, 700)
    axes[0].plot(nu, oscillator_entropy(nu) / nu, color="#176b87", lw=2.4)
    axes[0].scatter([NU_CRIT], [X_CRIT], color="#c45532", zorder=4)
    axes[0].axhline(X_CRIT, color="#a8afb7", ls="--", lw=1)
    axes[0].annotate(f"maximum = {X_CRIT:.6f}\nν = √5/2", (NU_CRIT, X_CRIT),
                     xytext=(2.6, .81), arrowprops={"arrowstyle": "-", "color": "#56616d"})
    axes[0].set(xscale="log", ylim=(0, 1.06), xlabel="Action weight ν = ⟨n⟩ + ½",
                ylabel="Entropy per action weight  s(ν) / ν",
                title="Positive oscillator: sharp entropy bound")
    values = [1.] + [r["minimum_energy_over_floor_energy"] for r in rows]
    labels = ["Floor energy\navailable", "Bare gap\n" + r"$E_{\rm gap}=E_0$", "Running gap\n" + r"$E_{\rm gap}=2^{1/4}E_0$"]
    bars = axes[1].bar(labels, values, color=["#a8afb7", "#176b87", "#628b62"], width=.65)
    for bar, value in zip(bars, values):
        axes[1].text(bar.get_x()+bar.get_width()/2, value+.3, f"{value:.2f}×", ha="center")
    axes[1].axhline(1, color="#777f89", ls="--", lw=1)
    axes[1].set(ylim=(0, 18), ylabel="Energy / inherited floor energy",
                title="Full horizon entropy assigned to oscillators\nColored bars: lower bounds on required energy")
    fig.suptitle("WEB-032 · Conditional horizon–state compatibility test", fontsize=15)
    fig.savefig(HERE / "01_horizon_entropy_energy_bound.png", dpi=170,
                metadata={"Software": "IHD-WEB-032 / Matplotlib"})
    plt.close(fig)


def main():
    identities = symbolic_checks()
    optimum = minimize_scalar(lambda nu: -oscillator_entropy(nu) / nu,
                              bounds=(.500001, 5), method="bounded",
                              options={"xatol": 1e-13})
    assert optimum.success and abs(optimum.x - NU_CRIT) < 1e-6
    assert abs(-optimum.fun - X_CRIT) < TOL
    assert abs(1 / (2 * np.sinh(X_CRIT / 2)) - 1) < TOL
    controls = [fock_control(cutoff, ratio) for cutoff in (80, 100) for ratio in (1., 1.7)]
    for row in controls:
        assert row["log_Z"] <= TOL
        assert row["log_Z_error"] < TOL
        assert row["gibbs_entropy_identity_error"] < TOL
        assert row["entropy_over_U_in_gap_units"] <= X_CRIT + TOL
    convergence = max(abs(controls[j][key] - controls[j+2][key])
                      for j in range(2) for key in ("log_Z", "U_over_gap", "entropy_nats"))
    assert convergence < TOL
    matrix_checks = density_matrix_controls()
    gap_rows = []
    for name, ratio in (("bare_Estar_at_floor_reference", 1.),
                        ("running_Estar_at_floor_reference", 2**.25)):
        gap_rows.append({
            "branch": name, "gap_over_E0": ratio,
            "max_horizon_entropy_fraction_at_floor_energy": X_CRIT / (4 * np.pi * ratio),
            "minimum_energy_over_floor_energy": 4 * np.pi * ratio / X_CRIT,
            "direct_entropy_energy_identification_compatible": False,
        })
    # Changing the number of equal-gap oscillators scales U and S equally.
    multiplicity = [{"mode_count": m, "S_over_U_in_gap_units": m * oscillator_entropy(NU_CRIT) / (m * NU_CRIT)}
                    for m in (1, 2, 100, 1000000)]
    assert all(abs(row["S_over_U_in_gap_units"] - X_CRIT) < TOL for row in multiplicity)
    results = {
        "study": "IHD-WEB-032", "date_pacific": "2026-12-13",
        "scope": "Conditional analytic and synthetic controls, no cosmological fit",
        "assumptions": ["finite fixed set of positive independent bosonic normal modes",
                        "raw canonical energy retains +1/2 per oscillator",
                        "strictly positive one-quantum gap",
                        "horizon area law and zeta_I=1 as inherited from Revision 16.1",
                        "joint horizon/state identification tested, not adopted"],
        "symbolic_residuals": identities,
        "critical_values": {
            "xcrit": float(X_CRIT), "nucrit": float(NU_CRIT),
            "necessary_gap_over_E0_max": float(X_CRIT / (4 * np.pi)),
            "necessary_gap_frequency_over_H_epsilon_max": float(X_CRIT / (2 * np.pi)),
            "optimized_nu": float(optimum.x), "optimized_ratio": float(-optimum.fun),
            "Z_single_mode_at_critical_beta": float(1 / (2 * np.sinh(X_CRIT / 2))),
        },
        "fock_controls": controls, "fock_80_100_max_difference": convergence,
        "density_matrix_controls": matrix_checks, "multiplicity_controls": multiplicity,
        "floor_reference_gap_controls": gap_rows, "numerical_tolerance": TOL,
        "normalization_status": {
            "horizon_relation_fixes": "X = n_I M_(1/2) = epsilon_I/E0, conditional on H_epsilon",
            "physical_mode_density": "OPEN", "absolute_H_epsilon": "OPEN",
            "horizon_entropy_to_state_dictionary": "OPEN; simple joint oscillator identification excluded under stated assumptions",
            "metric_energy_prescription": "OPEN; canonical energy not promoted to complete metric stress",
            "continuum_PSD8": "OPEN; finite controls do not regularize a continuum",
        },
    }
    (HERE / "results.json").write_text(json.dumps(results, indent=2) + "\n")
    with (HERE / "gap_compatibility.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(gap_rows[0]))
        writer.writeheader()
        writer.writerows(gap_rows)
    make_figure(gap_rows)
    environment = {"python": platform.python_version(), "numpy": np.__version__,
                   "scipy": scipy.__version__, "sympy": sp.__version__,
                   "matplotlib": matplotlib.__version__, "execution": "local CPython"}
    (HERE / "environment.json").write_text(json.dumps(environment, indent=2) + "\n")
    print(json.dumps({"symbolic_identities_passed": len(identities),
                      "critical_values": results["critical_values"],
                      "Fock_80_100_max_difference": convergence,
                      "finite_density_matrix_controls_passed": matrix_checks["states"],
                      "gap_controls": gap_rows}, indent=2))
    return results


if __name__ == "__main__":
    main()
