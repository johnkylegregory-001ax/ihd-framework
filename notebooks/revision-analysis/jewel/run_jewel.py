"""Solve the Jewel occupation laws and compare them with Haldane-Wu.

Writes results.json and two figures.  Run with:  uv run python run_jewel.py
"""

import json
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from jewel import Law, hw_closed_form

warnings.filterwarnings("ignore", category=RuntimeWarning)
HERE = Path(__file__).parent

# Reference palette (dataviz skill defaults, validated for colour-vision deficiency)
SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e7e6e2"
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
BLUE_RAMP = ["#86b6ef", "#2a78d6", "#104281"]

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "font.family": "DejaVu Sans", "font.size": 10.5, "text.color": INK,
    "axes.edgecolor": GRID, "axes.labelcolor": INK2, "axes.titlesize": 11.5,
    "axes.titleweight": "bold", "axes.titlelocation": "left", "axes.titlepad": 10,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.color": INK2, "ytick.color": INK2, "xtick.major.size": 0, "ytick.major.size": 0,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "lines.linewidth": 2, "lines.solid_capstyle": "round", "lines.solid_joinstyle": "round",
    "legend.frameon": False,
})

G_REF, LAM_REF = 0.5, 1.0
XS = np.linspace(-6, 6, 961)


def curve(law, xs=XS):
    out = [law.occupation(x) for x in xs]
    return np.array([o[0] for o in out]), np.array([o[1] for o in out])


def transition(law):
    """x below which the global maximum sits at saturation (nan if continuous)."""
    n, edge = curve(law, np.linspace(-6, 1, 7001))
    xs = np.linspace(-6, 1, 7001)
    if not edge.any() or edge.all():
        return np.nan, np.nan
    j = np.where(~edge)[0][0]
    return float(xs[j]), float(n[j])


results = {"g": G_REF, "checks": {}, "self_consistent": [], "minimal": []}

# -- checks ------------------------------------------------------------------
hw = Law("hw", G_REF)
results["checks"]["hw_solver_vs_wu_closed_form_max_abs_error"] = float(
    max(abs(hw.occupation(x)[0] - hw_closed_form(x, G_REF)) for x in np.linspace(-8, 8, 33))
)
corpus_table = {(0.1, 0.5): 0.546, (0.1, 2.0): 0.750, (0.01, 0.5): 0.378,
                (0.01, 2.0): 0.537, (0.001, 0.5): 0.292, (0.001, 2.0): 0.432}
results["checks"]["minimal_kernel_onset_chi_c"] = [
    {"g": g, "mu": mu, "corpus_rev9": ref,
     "recomputed": round(float((L := Law("minimal", g, mu * g / (1 - g))).chi(L.instability_onset())), 4)}
    for (g, mu), ref in corpus_table.items()
]
scan = [(g, lam) for g in np.linspace(0.05, 0.95, 19) for lam in (0.05, 0.1, 0.5, 1, 2, 5, 20)]
results["checks"]["self_consistent_unstable_cases_in_scan"] = sum(
    not np.isnan(Law("selfconsistent", g, lam).instability_onset()) for g, lam in scan
)
results["checks"]["scan_size"] = len(scan)

# -- self-consistent kernel: size of the deformation -------------------------
n_hw, _ = curve(hw)
for lam in (0.5, 1.0, 1.5):
    L = Law("selfconsistent", G_REF, lam)
    n, _ = curve(L)
    ratio = n / n_hw
    b = lam * G_REF * (1 - G_REF)
    g_sat = 0.5 * (G_REF + np.sqrt(G_REF**2 + 2 * b))
    results["self_consistent"].append({
        "lambda": lam,
        "saturation_occupation": round(float(L.n_max), 5),
        "haldane_wu_saturation": 1 / G_REF,
        "effective_g_at_saturation": round(float(g_sat), 5),
        "closed_form_check_1_over_nmax": round(float(1 / L.n_max), 5),
        "n_at_x0": round(float(L.occupation(0.0)[0]), 5),
        "hw_n_at_x0": round(float(hw.occupation(0.0)[0]), 5),
        "ratio_at_x_plus2": round(float(L.occupation(2.0)[0] / hw.occupation(2.0)[0]), 5),
        "ratio_at_x0": round(float(L.occupation(0.0)[0] / hw.occupation(0.0)[0]), 5),
        "ratio_at_x_minus6": round(float(ratio[0]), 5),
        "max_marginal_slope_a": round(float(L.a(L.n_max)), 5),
    })

# -- minimal kernel: where the equilibrium branch ends -----------------------
for lam in (0.5, 1.0, 1.5):
    L = Law("minimal", G_REF, lam)
    xt, nt = transition(L)
    nc = L.instability_onset()
    exact = {str(G): [round(float(L.exact_occupation(x, G)), 4) for x in (xt + 0.05, xt - 0.05)]
             for G in (10**3, 10**4, 10**5)}
    results["minimal"].append({
        "lambda": lam,
        "jump_at_x": round(xt, 3), "occupation_before_jump": round(nt, 4),
        "occupation_after_jump": 1 / G_REF, "chi_at_jump": round(float(L.chi(nt)), 4),
        "local_instability_onset_n": round(float(nc), 4), "chi_at_onset": round(float(L.chi(nc)), 4),
        "exact_counting_n_just_above_and_below_jump": exact,
    })

(HERE / "results.json").write_text(json.dumps(results, indent=2))
print(json.dumps(results, indent=2))

# -- figure 1: the three laws -------------------------------------------------
sc, mn = Law("selfconsistent", G_REF, LAM_REF), Law("minimal", G_REF, LAM_REF)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.9))

nn = np.linspace(0, 2, 801)[1:-1]
for law, col in ((hw, BLUE), (sc, ORANGE), (mn, AQUA)):
    m = nn < law.n_max
    ax1.plot(np.append(nn[m], law.n_max), np.append(law.y(nn[m]), 0.0), color=col)
ax1.set(xlim=(0, 2.05), ylim=(0, 1.02), xlabel="occupation per state, n",
        ylabel="available fraction, y(n)",
        title="Both Jewel kernels close state space faster than Haldane–Wu")
xt, nt = transition(mn)
for law, col, label in ((hw, BLUE, "Haldane–Wu"), (sc, ORANGE, "Jewel, self-consistent kernel"),
                        (mn, AQUA, "Jewel, minimal local kernel")):
    n, _ = curve(law)
    ax2.plot(XS, n, color=col, label=label)
xe = np.array([-5, -4, -3, -2, -1.4, xt - 0.12, xt + 0.12, -0.5, 0, 0.5, 1, 2, 3])
for law, col in ((hw, BLUE), (sc, ORANGE), (mn, AQUA)):
    ax2.plot(xe, [law.exact_occupation(x, 10**4) for x in xe], "o", ms=5.5, color=col,
             mec=SURFACE, mew=1.2, ls="none")
ax2.plot([], [], "o", ms=5.5, color=INK2, mec=SURFACE, mew=1.2, ls="none",
         label="exact counting, G = 10⁴ states")
ax2.set(xlim=(-6, 4), ylim=(0, 2.12), xlabel="β(E − μ)", ylabel="occupation per state, n",
        title="The laws agree when dilute and split as states fill")
ax2.annotate(f"minimal kernel jumps to\nsaturation at β(E − μ) = {xt:.2f}", (xt, 1.84), xytext=(-0.45, 1.72),
             color=INK, fontsize=9.5, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
ax2.annotate(f"self-consistent kernel\nsaturates at n = {sc.n_max:.3f}", (-4.6, sc.n_max), xytext=(-5.7, 1.02),
             color=INK, fontsize=9.5, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
fig.suptitle(f"Jewel occupation laws against Haldane–Wu   (g = {G_REF}, λ = {LAM_REF})",
             x=0.012, ha="left", fontsize=13, fontweight="bold")
fig.legend(*ax2.get_legend_handles_labels(), loc="upper left", bbox_to_anchor=(0.008, 0.925), ncol=4,
           fontsize=9.5, handlelength=1.6, columnspacing=2.2)
fig.tight_layout(rect=(0, 0, 1, 0.86), w_pad=3)
fig.savefig(HERE / "figures" / "jewel_vs_haldane_wu.png", dpi=170)

# -- figure 2: size of the deformation ---------------------------------------
fig, ax = plt.subplots(figsize=(7.8, 4.6))
ax.axhline(1.0, color=INK2, lw=1)
for lam, col in zip((0.5, 1.0, 1.5), BLUE_RAMP):
    L = Law("selfconsistent", G_REF, lam)
    n, _ = curve(L)
    r = n / n_hw
    ax.plot(XS, r, color=col, label=f"λ = {lam}")
    ax.annotate(f"λ = {lam}:  −{100 * (1 - r[0]):.0f}%", (-5.95, r[0]), xytext=(-5.85, r[0] + 0.012),
                color=INK, fontsize=9.5)
ax.annotate("Haldane–Wu", (4.2, 1.0), xytext=(4.25, 1.008), color=INK, fontsize=9.5)
ax.set(xlim=(-6, 6), ylim=(0.6, 1.03), xlabel="β(E − μ)",
       ylabel="occupation relative to Haldane–Wu",
       title=f"Self-consistent Jewel kernel: the deficit grows as states fill (g = {G_REF})")
ax.legend(loc="lower right", fontsize=9.5, title="deformation strength", title_fontsize=9.5)
fig.tight_layout()
fig.savefig(HERE / "figures" / "deformation_size.png", dpi=170)
