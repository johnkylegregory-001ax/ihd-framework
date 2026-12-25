from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import nbformat as nbf
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from ihd_ms03_derivations import (  # noqa: E402
    g14_alignment_derivation,
    g15_density_derivation,
    ms03_validations,
)


OUT = ROOT / "outputs" / "ihd_microscopic_spectrum"
FIG = OUT / "figures"
NOTEBOOK = OUT / "IHD_MS03_Derived_Open_Gate_Reductions.ipynb"
PHYSICS_PYTHON = "python"


def ensure_dirs() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)


def write_json(path: Path, payload: dict | list) -> None:
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


def write_tables() -> None:
    gaps = np.linspace(2.0, 8.0, 301)
    alignment_abs = np.sqrt(1.0 - 4.0 / (gaps**2))
    w_low = (1.0 - alignment_abs) / 2.0
    w_high = (1.0 + alignment_abs) / 2.0
    entropy = -(w_low * np.log(w_low) + w_high * np.log(w_high))
    pd.DataFrame(
        {
            "Delta_E_over_E_star": gaps,
            "required_abs_alignment": alignment_abs,
            "w_low": w_low,
            "w_high": w_high,
            "branch_entropy_nats": entropy,
            "derived_from": "E_star^2=(1-a^2)*Delta_E^2/4",
        }
    ).to_csv(OUT / "IHD_MS03_required_alignment_curve.csv", index=False)

    q = np.linspace(0.0, 6.0, 301)
    scenarios = [
        ("open_all_q_illustrative", 1.0, 0.25, 0.08),
        ("finite_band_illustrative", 0.45, 0.85, -0.18),
        ("blocked_then_open_illustrative", -0.4, 0.35, 0.1),
    ]
    rows = []
    for name, d0, d2_half, d4 in scenarios:
        values = d0 + 2.0 * d2_half * q + d4 * q**2
        for q_value, d_value in zip(q, values, strict=True):
            rows.append(
                {
                    "scenario": name,
                    "q_equals_k_squared": q_value,
                    "D_of_q": d_value,
                    "real_roots_region": d_value >= 0.0,
                    "illustrative_not_coefficients": True,
                }
            )
    pd.DataFrame(rows).to_csv(OUT / "IHD_MS03_discriminant_scenarios.csv", index=False)


def save_figures() -> None:
    plt.style.use("seaborn-v0_8-whitegrid")
    alignment = pd.read_csv(OUT / "IHD_MS03_required_alignment_curve.csv")
    disc = pd.read_csv(OUT / "IHD_MS03_discriminant_scenarios.csv")

    fig, ax1 = plt.subplots(figsize=(7.2, 4.8))
    ax1.plot(
        alignment["Delta_E_over_E_star"],
        alignment["required_abs_alignment"],
        color="#264653",
        linewidth=2.0,
        label=r"$|a|=\sqrt{1-4E_*^2/\Delta E^2}$",
    )
    ax1.set_xlabel(r"branch split $\Delta E/E_*$")
    ax1.set_ylabel(r"required $|p\cdot n|$")
    ax1.set_ylim(-0.02, 1.02)
    ax2 = ax1.twinx()
    ax2.plot(
        alignment["Delta_E_over_E_star"],
        alignment["branch_entropy_nats"],
        color="#e76f51",
        linewidth=1.7,
        label="branch entropy",
    )
    ax2.set_ylabel("conditional branch entropy (nats)")
    lines, labels = ax1.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax1.legend(lines + lines2, labels + labels2, loc="center right")
    ax1.axvline(2.0, color="#666666", linestyle="--", linewidth=1.0)
    ax1.text(
        0.03,
        0.04,
        "Feasible closure starts at Delta E/E*=2; rho still needs a physical source.",
        transform=ax1.transAxes,
        fontsize=8.5,
    )
    ax1.set_title("G14 derived alignment required for variance closure")
    fig.tight_layout()
    fig.savefig(FIG / "IHD_MS03_01_required_bloch_alignment.png", dpi=190)
    fig.savefig(FIG / "IHD_MS03_01_required_bloch_alignment.svg")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    for scenario, group in disc.groupby("scenario"):
        label = scenario.replace("_illustrative", "").replace("_", " ")
        ax.plot(group["q_equals_k_squared"], group["D_of_q"], linewidth=1.8, label=label)
    ax.axhline(0.0, color="#222222", linestyle="--", linewidth=1.0)
    ax.set_xlabel(r"$q=k^2$")
    ax.set_ylabel(r"$D(q)=C(q)^2-\Delta_t\Delta_A(q)$")
    ax.set_title("G15 discriminant as a quadratic in k^2")
    ax.legend(loc="best")
    ax.text(
        0.03,
        0.04,
        "Curves are invariant-geometry examples only, not derived coefficients.",
        transform=ax.transAxes,
        fontsize=8.5,
    )
    fig.tight_layout()
    fig.savefig(FIG / "IHD_MS03_02_discriminant_quadratic_in_k2.png", dpi=190)
    fig.savefig(FIG / "IHD_MS03_02_discriminant_quadratic_in_k2.svg")
    plt.close(fig)

    validations = pd.read_json(OUT / "IHD_MS03_validation.json")
    status_counts = validations.groupby("status").size().reindex(["PASS", "FAIL", "OPEN"], fill_value=0)
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    colors = {"PASS": "#2a9d8f", "FAIL": "#d62828", "OPEN": "#f4a261"}
    ax.bar(status_counts.index, status_counts.values, color=[colors[item] for item in status_counts.index])
    ax.set_ylabel("gate count")
    ax.set_title("MS03 derivation validation state")
    for index, value in enumerate(status_counts.values):
        ax.text(index, value + 0.08, str(int(value)), ha="center", va="bottom", fontsize=11)
    ax.set_ylim(0, max(status_counts.values) + 1.2)
    fig.tight_layout()
    fig.savefig(FIG / "IHD_MS03_03_validation_status_summary.png", dpi=190)
    fig.savefig(FIG / "IHD_MS03_03_validation_status_summary.svg")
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
            "# IHD MS03: Derived Open-Gate Reductions\n\n"
            "## tl;dr\n\n"
            "MS03 derives the strongest closure conditions available from the current two-level Pauli operator structure.\n\n"
            "- G14: the variance target fixes `a = p dot n` through `a^2 = 1 - 4 E_*^2 / Delta_E^2`.\n"
            "- G15: the formal density of states is derived from the generalized dispersion polynomial and its implicit derivative.\n"
            "- The physical source gates remain OPEN: no independent `rho`, coefficient functions, or `k` domain are invented here."
        ),
        nbf.v4.new_markdown_cell(
            "## Context & Methods\n\n"
            "This notebook is a derivation layer, not a numerical physics claim. It builds on MS01/MS02 and keeps source facts, operator algebra, and proposed interpretation separated. "
            "The equations below are necessary-and-sufficient symbolic reductions under the stated two-level assumptions."
        ),
        nbf.v4.new_code_cell(
            "from pathlib import Path\n"
            "import json\n"
            "import pandas as pd\n"
            "from IPython.display import Image, display\n\n"
            "ROOT = Path.cwd()\n"
            "OUT = ROOT / 'outputs' / 'ihd_microscopic_spectrum'\n"
            "FIG = OUT / 'figures'\n"
            "derivations = json.loads((OUT / 'IHD_MS03_symbolic_derivations.json').read_text())\n"
            "validation = pd.read_json(OUT / 'IHD_MS03_validation.json')\n"
            "validation[['name','status','measured_or_derived_expression','expected_expression','note']]"
        ),
        nbf.v4.new_markdown_cell(
            "## G14: Energy-Variance Closure\n\n"
            "Let `a = p dot n`, where `p` is the Bloch vector of the state and `n` is the spectral-projector direction. "
            "The weights become `w_+ = (1+a)/2` and `w_- = (1-a)/2`. Therefore\n\n"
            "`Var(E) = (1-a^2) Delta_E^2 / 4`.\n\n"
            "The target `E_*^2` is reachable if and only if `Delta_E^2 >= 4 E_*^2`, with the alignment shown below."
        ),
        nbf.v4.new_code_cell("derivations['G14_alignment_closure']"),
        nbf.v4.new_code_cell(
            "alignment = pd.read_csv(OUT / 'IHD_MS03_required_alignment_curve.csv')\n"
            "alignment.head(), alignment.tail()"
        ),
        nbf.v4.new_code_cell("display(Image(filename=str(FIG / 'IHD_MS03_01_required_bloch_alignment.png')))"),
        nbf.v4.new_markdown_cell(
            "### Conditional Maximum-Entropy State\n\n"
            "If a maximum-entropy principle is later accepted as a physical state rule, the state constrained by the derived alignment is "
            "`rho = (I + a n.sigma)/2` with Lagrange multiplier `eta = atanh(a)`. "
            "This is not automatically adopted as IHD physics; it is a conditional mathematical candidate."
        ),
        nbf.v4.new_markdown_cell(
            "## G15: Formal Spectral Density\n\n"
            "With `x = omega^2` and `A(k)=M^2+k^2K_x`, define the Pauli determinant metric `<u,v> = u0v0 - u_vec dot v_vec`. "
            "Then `det(A-xK_t)=Delta_t*x^2 - 2*C(k)*x + Delta_A(k)`, where `C(k)` is linear in `k^2` and `Delta_A(k)` is quadratic in `k^2`."
        ),
        nbf.v4.new_code_cell("derivations['G15_density_of_states']"),
        nbf.v4.new_code_cell("display(Image(filename=str(FIG / 'IHD_MS03_02_discriminant_quadratic_in_k2.png')))"),
        nbf.v4.new_markdown_cell(
            "The density of states follows as the delta-function pushforward over branch roots. In three isotropic dimensions:\n\n"
            "`rho_3(E) = g E/pi^2 * sum_{s,j} k_j^2 / |dx_s/dk(k_j)|`.\n\n"
            "This formula is now derived. A numerical DOS remains unavailable until `K_t`, `K_x`, `M^2`, and `D_k` are source-derived."
        ),
        nbf.v4.new_markdown_cell("## Validation Summary"),
        nbf.v4.new_code_cell("validation.groupby('status').size().rename('count').to_frame()"),
        nbf.v4.new_code_cell("display(Image(filename=str(FIG / 'IHD_MS03_03_validation_status_summary.png')))"),
        nbf.v4.new_markdown_cell(
            "## Takeaways\n\n"
            "1. The G14 algebraic closure is derived: the target variance fixes the required state/projector alignment.\n"
            "2. The G14 physical state source remains open unless a state rule, such as a source-backed maximum-entropy principle, is accepted.\n"
            "3. The G15 formal DOS is derived as a pushforward of the generalized dispersion roots.\n"
            "4. The G15 numerical/physical DOS remains open until coefficient functions and the momentum domain are derived."
        ),
    ]
    nb["cells"] = cells
    nbf.write(nb, NOTEBOOK)


def main() -> None:
    ensure_dirs()
    derivations = {
        "artifact": "IHD_MS03_symbolic_derivations",
        "status": "formal_derivations_complete_physical_sources_open",
        "provenance": {
            "python": PHYSICS_PYTHON,
            "source_context": "Continuation from MS01/MS02 open gates; exploratory and not canonical IHD promotion.",
        },
        "G14_alignment_closure": g14_alignment_derivation(),
        "G15_density_of_states": g15_density_derivation(),
    }
    write_json(OUT / "IHD_MS03_symbolic_derivations.json", derivations)
    write_json(OUT / "IHD_MS03_validation.json", ms03_validations())
    write_tables()
    save_figures()
    write_notebook()


if __name__ == "__main__":
    main()
