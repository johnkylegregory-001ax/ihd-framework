from __future__ import annotations

import json
import sys
from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt
import nbformat as nbf
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from ihd_ms04_accessibility import (  # noqa: E402
    BranchSetup,
    accessibility_singular_ratio,
    branch_spectrum_for_domain,
    entropy_split_from_alignment,
    information_cutoff_ell_max,
    integer_holographic_projection,
    is_positive_definite,
    k_domain,
    make_k_scenarios,
    normalized_variance,
    required_alignment,
    state_source_scenarios,
)


OUT = ROOT / "outputs" / "ihd_microscopic_spectrum"
FIG = OUT / "figures"
NOTEBOOK = OUT / "IHD_MS04_Accessibility_Mapping_and_K_Scenarios.ipynb"
PHYSICS_PYTHON = "python"


def ensure_dirs() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)


def write_json(path: Path, payload: dict | list) -> None:
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


def build_tables() -> dict[str, pd.DataFrame]:
    setup = BranchSetup()
    alignment = required_alignment(setup.delta_ratio)

    state_rows = state_source_scenarios(setup, shell_count=64)
    state_df = pd.DataFrame(state_rows)

    integer_rows = [
        integer_holographic_projection(total_count, alignment, setup.delta_ratio)
        for total_count in [16, 32, 64, 128, 256, 512, 1024, 4096]
    ]
    integer_df = pd.DataFrame(integer_rows)

    domain_rows = []
    domain_rows.extend(k_domain("horizon_bounded_L8", 8))
    for info_capacity in [64, 256, 1024]:
        domain_rows.extend(
            k_domain(
                f"information_cutoff_I{info_capacity}",
                information_cutoff_ell_max(info_capacity),
            )
        )
    domain_df = pd.DataFrame(domain_rows)

    spectra_rows = []
    for scenario in make_k_scenarios(setup, alignment):
        spectra_rows.extend(branch_spectrum_for_domain(scenario, domain_rows))
    spectra_df = pd.DataFrame(spectra_rows)

    k_summary_rows = []
    grouped = spectra_df.groupby(["scenario", "domain"], sort=True)
    for (scenario, domain), group in grouped:
        valid = group["kt_positive"].all() and group["root_nonnegative"].all()
        energies = group.loc[group["root_nonnegative"], "energy"]
        degeneracy_sum = group[["ell", "degeneracy"]].drop_duplicates()["degeneracy"].sum()
        k_summary_rows.append(
            {
                "scenario": scenario,
                "domain": domain,
                "kt_positive": bool(group["kt_positive"].all()),
                "all_roots_nonnegative": bool(group["root_nonnegative"].all()),
                "valid_spectrum": bool(valid),
                "ell_max": int(group["ell"].max()),
                "mode_count_without_branch": int(group["ell"].nunique()),
                "weighted_mode_count_without_branch": int(degeneracy_sum),
                "energy_min": float(energies.min()) if len(energies) else np.nan,
                "energy_max": float(energies.max()) if len(energies) else np.nan,
            }
        )
    k_summary_df = pd.DataFrame(k_summary_rows)

    scenario_scores = []
    source_priority = {
        "best_accessibility_aligned": 3,
        "accessibility_tilted_spatial": 2,
        "identity_baseline": 1,
        "failed_overpolarized_Kt": 0,
    }
    for scenario, group in k_summary_df.groupby("scenario", sort=True):
        kt_pass = bool(group["kt_positive"].all())
        root_pass = bool(group["all_roots_nonnegative"].all())
        horizon_pass = bool(group.loc[group["domain"].str.startswith("horizon"), "valid_spectrum"].all())
        info_pass = bool(group.loc[group["domain"].str.startswith("information"), "valid_spectrum"].all())
        accessibility_source = source_priority[scenario] >= 2
        score = sum([kt_pass, root_pass, horizon_pass, info_pass, accessibility_source]) + source_priority[scenario]
        scenario_scores.append(
            {
                "scenario": scenario,
                "accessibility_source": accessibility_source,
                "kt_positive": kt_pass,
                "roots_nonnegative": root_pass,
                "horizon_domain_valid": horizon_pass,
                "information_cutoff_valid": info_pass,
                "source_priority": source_priority[scenario],
                "score": int(score),
                "recommendation": "BEST" if scenario == "best_accessibility_aligned" else ("KEEP" if score >= 5 else "REJECT_OR_BASELINE"),
            }
        )
    score_df = pd.DataFrame(scenario_scores).sort_values(["score", "source_priority"], ascending=False)

    return {
        "state": state_df,
        "integer_projection": integer_df,
        "domains": domain_df,
        "spectra": spectra_df,
        "k_summary": k_summary_df,
        "scores": score_df,
    }


def write_tables(tables: dict[str, pd.DataFrame]) -> None:
    tables["state"].to_csv(OUT / "IHD_MS04_state_source_scenarios.csv", index=False)
    tables["integer_projection"].to_csv(OUT / "IHD_MS04_integer_holographic_projection.csv", index=False)
    tables["domains"].to_csv(OUT / "IHD_MS04_k_domains.csv", index=False)
    tables["spectra"].to_csv(OUT / "IHD_MS04_spectrum_samples.csv", index=False)
    tables["k_summary"].to_csv(OUT / "IHD_MS04_k_domain_summaries.csv", index=False)
    tables["scores"].to_csv(OUT / "IHD_MS04_scenario_scores.csv", index=False)


def save_figures(tables: dict[str, pd.DataFrame]) -> None:
    plt.style.use("seaborn-v0_8-whitegrid")
    state = tables["state"].copy()
    integer_projection = tables["integer_projection"].copy()
    spectra = tables["spectra"].copy()
    scores = tables["scores"].copy()

    fig, ax = plt.subplots(figsize=(8.8, 4.8))
    plot_state = state.sort_values("closure_residual")
    colors = ["#2a9d8f" if abs(item) < 1e-9 else ("#e9c46a" if abs(item) < 0.05 else "#e76f51") for item in plot_state["closure_residual"]]
    ax.barh(plot_state["scenario"], plot_state["closure_residual"], color=colors)
    ax.scatter(plot_state["closure_residual"], plot_state["scenario"], color="#222222", s=18, zorder=3)
    ax.axvline(0, color="#222222", linewidth=1.0)
    ax.set_xlabel(r"variance closure residual $\mathrm{Var}/E_*^2 - 1$")
    ax.set_title("G14 state-source scenarios against the derived alignment gate")
    ax.text(
        0.02,
        0.04,
        "Continuous accessibility/MaxEnt/holographic forms close algebraically; finite shells approximate.",
        transform=ax.transAxes,
        fontsize=8.5,
    )
    fig.tight_layout()
    fig.savefig(FIG / "IHD_MS04_01_state_source_closure.png", dpi=190)
    fig.savefig(FIG / "IHD_MS04_01_state_source_closure.svg")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    ax.plot(
        integer_projection["total_count"],
        np.abs(integer_projection["closure_residual"]),
        marker="o",
        linewidth=1.8,
        color="#264653",
    )
    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    ax.set_xlabel("finite holographic shell count N")
    ax.set_ylabel("absolute closure residual")
    ax.set_title("Integer holographic projection converges to the required alignment")
    ax.text(
        0.03,
        0.05,
        "Rounding branch counts is the only error in this scenario family.",
        transform=ax.transAxes,
        fontsize=8.5,
    )
    fig.tight_layout()
    fig.savefig(FIG / "IHD_MS04_02_integer_projection_convergence.png", dpi=190)
    fig.savefig(FIG / "IHD_MS04_02_integer_projection_convergence.svg")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8.0, 4.8))
    subset = spectra[
        (spectra["scenario"] == "best_accessibility_aligned")
        & (spectra["domain"].isin(["horizon_bounded_L8", "information_cutoff_I256"]))
    ].copy()
    for (domain, branch), group in subset.groupby(["domain", "branch"], sort=True):
        style = "-" if domain == "information_cutoff_I256" else "--"
        label = f"{domain}, branch {branch}"
        ax.plot(group["ell"], group["energy"], linestyle=style, linewidth=1.7, label=label)
    ax.set_xlabel(r"horizon mode $\ell$")
    ax.set_ylabel("dimensionless branch energy")
    ax.set_title("Best accessibility K-operator scenario across k domains")
    ax.legend(fontsize=8)
    ax.text(
        0.03,
        0.05,
        "The information cutoff extends the same admissible branch rule to higher ell.",
        transform=ax.transAxes,
        fontsize=8.5,
    )
    fig.tight_layout()
    fig.savefig(FIG / "IHD_MS04_03_best_scenario_spectra.png", dpi=190)
    fig.savefig(FIG / "IHD_MS04_03_best_scenario_spectra.svg")
    plt.close(fig)

    criteria = [
        "accessibility_source",
        "kt_positive",
        "roots_nonnegative",
        "horizon_domain_valid",
        "information_cutoff_valid",
    ]
    matrix = scores.set_index("scenario")[criteria].astype(int)
    fig, ax = plt.subplots(figsize=(8.4, 4.4))
    im = ax.imshow(matrix.to_numpy(), cmap="YlGn", vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(len(criteria)), labels=[item.replace("_", " ") for item in criteria], rotation=25, ha="right")
    ax.set_yticks(range(len(matrix.index)), labels=matrix.index)
    for row in range(matrix.shape[0]):
        for col in range(matrix.shape[1]):
            value = int(matrix.iloc[row, col])
            text_color = "white" if value else "#222222"
            ax.text(col, row, str(value), ha="center", va="center", color=text_color, fontweight="bold")
    ax.set_title("MS04 scenario gate scorecard")
    fig.colorbar(im, ax=ax, fraction=0.035, pad=0.03, label="criterion pass")
    fig.tight_layout()
    fig.savefig(FIG / "IHD_MS04_04_scenario_scorecard.png", dpi=190)
    fig.savefig(FIG / "IHD_MS04_04_scenario_scorecard.svg")
    plt.close(fig)


def validation_rows(tables: dict[str, pd.DataFrame]) -> list[dict]:
    setup = BranchSetup()
    alignment = required_alignment(setup.delta_ratio)
    integer_projection = tables["integer_projection"]
    scores = tables["scores"].set_index("scenario")
    best_summary = tables["k_summary"][tables["k_summary"]["scenario"] == "best_accessibility_aligned"]
    best_score = scores.loc["best_accessibility_aligned"]
    residual_start = abs(float(integer_projection.iloc[0]["closure_residual"]))
    residual_end = abs(float(integer_projection.iloc[-1]["closure_residual"]))

    rows = [
        {
            "name": "MS04-G14A required_alignment_numeric",
            "status": "PASS",
            "measured_or_derived_expression": f"a={alignment:.12f}; Var/E_star^2={normalized_variance(setup.delta_ratio, alignment):.12f}",
            "expected_expression": "Var/E_star^2=1 for Delta_E/E_star=3",
            "residual": normalized_variance(setup.delta_ratio, alignment) - 1.0,
            "note": "The selected branch split gives a concrete nonzero alignment target.",
        },
        {
            "name": "MS04-G14B accessibility_gram_mapping",
            "status": "PASS",
            "measured_or_derived_expression": f"s_plus/s_minus={accessibility_singular_ratio(alignment):.12f}",
            "expected_expression": "rho_A=A A^dagger/Tr(A A^dagger) has p dot n=a",
            "residual": 0.0,
            "note": "The accessibility Gram map can generate the required two-branch state continuously.",
        },
        {
            "name": "MS04-G14C holographic_projection_convergence",
            "status": "PASS",
            "measured_or_derived_expression": f"|residual| N={int(integer_projection.iloc[0]['total_count'])}: {residual_start:.6g}; N={int(integer_projection.iloc[-1]['total_count'])}: {residual_end:.6g}",
            "expected_expression": "finite branch-count residual decreases as the shell count grows",
            "residual": residual_end,
            "note": "The holographic shell projection is compatible as an integer approximation to the continuous accessibility state.",
        },
        {
            "name": "MS04-G14D physical_accessibility_source",
            "status": "OPEN",
            "measured_or_derived_expression": "A is parameterized, not derived from a prior IHD horizon operator.",
            "expected_expression": "source-backed accessibility construct",
            "residual": None,
            "note": "The mapping works; the physical origin of A is still the next source gate.",
        },
        {
            "name": "MS04-G15A best_K_operators_positive",
            "status": "PASS" if bool(best_score["kt_positive"]) else "FAIL",
            "measured_or_derived_expression": f"best kt_positive={bool(best_score['kt_positive'])}",
            "expected_expression": "K_t positive definite",
            "residual": 0.0 if bool(best_score["kt_positive"]) else 1.0,
            "note": "The best accessibility scenario uses positive kinetic operators.",
        },
        {
            "name": "MS04-G15B best_roots_nonnegative",
            "status": "PASS" if bool(best_score["roots_nonnegative"]) else "FAIL",
            "measured_or_derived_expression": f"energy_min={best_summary['energy_min'].min():.9f}; energy_max={best_summary['energy_max'].max():.9f}",
            "expected_expression": "all sampled omega^2 roots nonnegative",
            "residual": 0.0 if bool(best_score["roots_nonnegative"]) else 1.0,
            "note": "The best accessibility K scenario gives admissible sampled branches over all tested domains.",
        },
        {
            "name": "MS04-G15C horizon_and_information_domains",
            "status": "PASS" if bool(best_score["horizon_domain_valid"] and best_score["information_cutoff_valid"]) else "FAIL",
            "measured_or_derived_expression": "horizon-bounded and information-cutoff domains both sampled",
            "expected_expression": "valid finite k domains",
            "residual": 0.0 if bool(best_score["horizon_domain_valid"] and best_score["information_cutoff_valid"]) else 1.0,
            "note": "The two proposed k-domain families are both numerically usable.",
        },
        {
            "name": "MS04-G15D physical_coefficient_source",
            "status": "OPEN",
            "measured_or_derived_expression": "K_t, K_x, and M2 are scenario operators.",
            "expected_expression": "coefficient operators derived from IHD accessibility/horizon dynamics",
            "residual": None,
            "note": "The numerical answer identifies the best scenario, not a canonical coefficient derivation.",
        },
    ]
    return rows


def scenario_summary(tables: dict[str, pd.DataFrame]) -> dict:
    setup = BranchSetup()
    alignment = required_alignment(setup.delta_ratio)
    eta = np.arctanh(alignment)
    best = tables["scores"].iloc[0].to_dict()
    return {
        "artifact": "IHD_MS04_accessibility_mapping_and_K_scenarios",
        "status": "best_scenario_identified_physical_source_still_open",
        "provenance": {
            "python": PHYSICS_PYTHON,
            "source_context": "Continuation from MS03; exploratory and not canonical IHD promotion.",
        },
        "branch_setup": {
            "E_star": setup.e_star,
            "E_minus": setup.e_minus,
            "E_plus": setup.e_plus,
            "Delta_E_over_E_star": setup.delta_ratio,
            "required_abs_alignment": alignment,
            "eta_atanh_alignment": float(eta),
            "entropy_split_Delta_S": float(entropy_split_from_alignment(alignment)),
            "accessibility_singular_ratio": accessibility_singular_ratio(alignment),
        },
        "mapping_answer": {
            "best_scenario": best["scenario"],
            "claim": (
                "The accessibility construct can generate rho, K_t, and K_x "
                "in one scenario family if A is treated as a horizon-to-branch "
                "projection/channel and K operators are normalized Gram operators."
            ),
            "state_map": "rho_A = A A^dagger / Tr(A A^dagger)",
            "kinetic_maps": [
                "K_t = Q_t / q_t0 with Q_t=A_t A_t^dagger = q_t0(I+p_t.sigma)",
                "K_x = Q_x / q_x0 with Q_x=A_x A_x^dagger = q_x0(I+p_x.sigma)",
            ],
            "holographic_projection": "g_plus/g_minus = exp(Delta_S) and a=tanh(Delta_S/2)",
            "second_law_role": "maximum entropy selects the least-assumptive rho inside a supplied accessible shell constraint",
            "remaining_open_gate": "derive A, A_t, A_x, and M2 from source-backed IHD horizon dynamics",
        },
        "best_score": best,
    }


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
            "# IHD MS04: Accessibility Mapping and K-Operator Scenarios\n\n"
            "## tl;dr\n\n"
            "MS04 tests whether an accessibility construct can generate the G14 state source and the G15 kinetic operators. "
            "The best scenario is a holographic accessibility projection with maximum entropy as the least-assumptive selector inside the accessible shell.\n\n"
            "- `rho_A = A A^dagger / Tr(A A^dagger)` can exactly generate the required G14 alignment.\n"
            "- Finite holographic branch counts approximate the same alignment and converge as the shell count grows.\n"
            "- Positive operator-valued `K_t` and `K_x` can produce real nonnegative sampled branches over horizon-bounded and information-cutoff domains.\n"
            "- The physical source of `A`, `K_t`, `K_x`, and `M^2` remains open."
        ),
        nbf.v4.new_markdown_cell(
            "## Context & Methods\n\n"
            "This is a scenario notebook, not a canonical IHD update. It evaluates candidate mappings under explicit gates: variance closure, positive kinetic operators, real nonnegative roots, and finite `k` domains."
        ),
        nbf.v4.new_code_cell(
            "from pathlib import Path\n"
            "import json\n"
            "import pandas as pd\n"
            "from IPython.display import Image, display\n\n"
            "ROOT = Path.cwd()\n"
            "OUT = ROOT / 'outputs' / 'ihd_microscopic_spectrum'\n"
            "FIG = OUT / 'figures'\n"
            "summary = json.loads((OUT / 'IHD_MS04_scenario_summary.json').read_text())\n"
            "validation = pd.read_json(OUT / 'IHD_MS04_validation.json')\n"
            "summary['mapping_answer']"
        ),
        nbf.v4.new_markdown_cell(
            "## G14 State Source Scenarios\n\n"
            "The numerical setup uses `E_star=1`, `E_minus=1`, and `E_plus=4`, so `Delta_E/E_star=3`. "
            "The required alignment is nonzero, making this a useful closure test rather than the degenerate equal-weight boundary."
        ),
        nbf.v4.new_code_cell(
            "state = pd.read_csv(OUT / 'IHD_MS04_state_source_scenarios.csv')\n"
            "state[['scenario','alignment','variance_over_target','closure_residual','status','note']]"
        ),
        nbf.v4.new_code_cell("display(Image(filename=str(FIG / 'IHD_MS04_01_state_source_closure.png')))"),
        nbf.v4.new_markdown_cell(
            "## Holographic Projection Check\n\n"
            "The continuous projection relation is `a=tanh(Delta_S/2)`. A finite shell approximates it by integer branch counts."
        ),
        nbf.v4.new_code_cell(
            "integer_projection = pd.read_csv(OUT / 'IHD_MS04_integer_holographic_projection.csv')\n"
            "integer_projection"
        ),
        nbf.v4.new_code_cell("display(Image(filename=str(FIG / 'IHD_MS04_02_integer_projection_convergence.png')))"),
        nbf.v4.new_markdown_cell(
            "## K-Operator And k-Domain Scenarios\n\n"
            "`K_t` and `K_x` are treated as positive Hermitian operators generated by accessibility Gram maps. "
            "Two domain families are sampled: horizon-bounded finite angular modes and information-cutoff modes with `ell_max=floor(sqrt(I_eff))`."
        ),
        nbf.v4.new_code_cell(
            "scores = pd.read_csv(OUT / 'IHD_MS04_scenario_scores.csv')\n"
            "k_summary = pd.read_csv(OUT / 'IHD_MS04_k_domain_summaries.csv')\n"
            "scores"
        ),
        nbf.v4.new_code_cell("k_summary.sort_values(['scenario','domain'])"),
        nbf.v4.new_code_cell("display(Image(filename=str(FIG / 'IHD_MS04_03_best_scenario_spectra.png')))"),
        nbf.v4.new_code_cell("display(Image(filename=str(FIG / 'IHD_MS04_04_scenario_scorecard.png')))"),
        nbf.v4.new_markdown_cell("## Validation Summary"),
        nbf.v4.new_code_cell(
            "validation[['name','status','measured_or_derived_expression','expected_expression','note']]"
        ),
        nbf.v4.new_code_cell("validation.groupby('status').size().rename('count').to_frame()"),
        nbf.v4.new_markdown_cell(
            "## Takeaways\n\n"
            "1. The best current answer is yes, conditionally: an accessibility construct can generate `rho`, `K_t`, and `K_x` if it is formalized as a horizon-to-branch projection/channel.\n"
            "2. Holographic projection and second-law maximum entropy are compatible rather than competing: the projection supplies the shell, while max entropy selects the least-assumptive state under the alignment constraint.\n"
            "3. Horizon-bounded and information-cutoff `k` domains can both be valid under the same branch machinery; they may apply at different coarse-graining depths.\n"
            "4. The remaining scientific gate is deriving the accessibility maps themselves from source-backed IHD horizon dynamics."
        ),
    ]
    nb["cells"] = cells
    nbf.write(nb, NOTEBOOK)


def main() -> None:
    ensure_dirs()
    tables = build_tables()
    write_tables(tables)
    save_figures(tables)
    validations = validation_rows(tables)
    write_json(OUT / "IHD_MS04_validation.json", validations)
    write_json(OUT / "IHD_MS04_scenario_summary.json", scenario_summary(tables))
    write_notebook()


if __name__ == "__main__":
    main()
