"""Profile chi-square of the T-B1 response amplitude, from fit_results.json."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from response import coherent_energy, ihd_background

HERE = Path(__file__).parent
SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e7e6e2"
COL = {"S": "#2a78d6", "A": "#eb6834", "N": "#1baf7a"}
NAME = {"S": "stationary", "A": "adiabatic", "N": "nonequilibrium"}

res = [r for r in json.loads((HERE / "fit_results.json").read_text()) if r["extension"] == "frozen"]
combos = list(dict.fromkeys(r["combination"] for r in res))

bg = ihd_background(0.3025, z_max=3.0)
print("peak increase in H(z) at each 95% limit:")
for r in res:
    rho, _ = coherent_energy(bg, r["closure"], r["phi_i_95"])
    r["peak_dlnH_at_limit"] = float(0.5 * np.log1p(rho / bg.e**2).max())
    print(f"  {r['combination']:26s} {r['closure']}  phi_i < {r['phi_i_95']:.2f}  ->  {100 * r['peak_dlnH_at_limit']:.2f}%")

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "font.family": "DejaVu Sans", "font.size": 10, "text.color": INK, "axes.edgecolor": GRID,
    "axes.labelcolor": INK2, "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.spines.top": False, "axes.spines.right": False, "xtick.color": INK2, "ytick.color": INK2,
    "xtick.major.size": 0, "ytick.major.size": 0, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "lines.linewidth": 2, "lines.solid_capstyle": "round", "legend.frameon": False})
fig, axes = plt.subplots(1, 5, figsize=(14.5, 3.9), sharey=True)
for ax, combo in zip(axes, combos):
    ax.axvspan(0, np.sqrt(0.1), color=GRID, lw=0)
    ax.axhline(2.71, color=INK2, lw=1)
    for r in (x for x in res if x["combination"] == combo):
        phi = [p["phi_i"] for p in r["profile"]]
        chi = np.array([p["chi2"] for p in r["profile"]]) - r["chi2_best"]
        ax.plot(phi, chi, color=COL[r["closure"]], label=NAME[r["closure"]])
    ax.set(xlim=(0, 1.2), ylim=(0, 10), xticks=[0, 0.4, 0.8], xlabel="rest amplitude φᵢ at z = 3",
           title=combo.replace("DESI + CMB + ", "+ ").replace("DESI + CMB", "DESI + CMB only"))
axes[0].set_ylabel("χ² above the best fit")
axes[0].annotate("95% limit", (1.19, 2.71), xytext=(1.18, 3.0), ha="right", color=INK, fontsize=9)
axes[0].annotate("linear\ndomain", (0.02, 8.4), color=INK, fontsize=9)
fig.legend(*axes[0].get_legend_handles_labels(), loc="upper left", bbox_to_anchor=(0.006, 0.9), ncol=3,
           fontsize=9.5, title="closure", title_fontsize=9.5, alignment="left")
fig.suptitle("T-B1 response amplitude: the data prefer none and limit it to φᵢ below 0.5–0.8",
             x=0.008, ha="left", fontsize=12.5, fontweight="bold")
fig.tight_layout(rect=(0, 0, 1, 0.78), w_pad=1.2)
fig.savefig(HERE / "figures" / "response_profiles.png", dpi=170)
(HERE / "fit_summary.json").write_text(json.dumps([{k: v for k, v in r.items() if k != "profile"} for r in res], indent=1))
