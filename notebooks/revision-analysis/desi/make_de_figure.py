"""Draw the (w0, wa) profile-likelihood regions from de_results.json."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).parent
SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e7e6e2"
FILLS = ["#104281", "#3987e5", "#b7d3f6"]       # 68%, 95%, 99.7% regions, dark to light
LEVELS = [0.0, 2.30, 6.18, 11.83]               # delta chi-square for two parameters

res = json.loads((HERE / "de_results.json").read_text())
w0, wa = np.array(res["grid"]["w0"]), np.array(res["grid"]["wa"])
panels = [(k, v) for k, v in res["combinations"].items() if "profile_chi2" in v]

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "font.family": "DejaVu Sans", "font.size": 10.5, "text.color": INK, "axes.edgecolor": GRID,
    "axes.labelcolor": INK2, "axes.titlesize": 11, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.spines.top": False, "axes.spines.right": False, "xtick.color": INK2, "ytick.color": INK2,
    "xtick.major.size": 0, "ytick.major.size": 0, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8})

fig, axes = plt.subplots(2, 2, figsize=(10.4, 8.6), sharex=True, sharey=True)
for ax, (label, v) in zip(axes.flat, panels):
    chi = np.array(v["profile_chi2"], dtype=float) - v["w0wa"]["chi2"]
    chi = np.where(np.isnan(chi), 1e3, chi)
    ax.contourf(w0, wa, chi, levels=LEVELS, colors=FILLS)
    ax.contour(w0, wa, chi, levels=LEVELS[1:], colors=SURFACE, linewidths=1.2)
    ax.plot(v["w0wa"]["w0"], v["w0wa"]["wa"], "o", ms=6, color=SURFACE, mec=INK, mew=1.2)
    ax.plot(-1.0, 0.0, "o", ms=8, color="#eb6834", mec=SURFACE, mew=1.5, zorder=5)
    ax.annotate("ΛCDM and IHD", (-1.0, 0.0), xytext=(-0.93, 0.33), color=INK, fontsize=9.5,
                arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
    ax.set_title(f"{label.replace('DESI + CMB + ', '+ ')}\nΛCDM {v['sigma_w0wa_over_LCDM']:.1f}σ, "
                 f"IHD {v['sigma_w0wa_over_IHD']:.1f}σ from the best fit", fontsize=10.5)
    ax.set(xlim=(w0.min(), w0.max()), ylim=(wa.min(), wa.max()), xticks=[-1.1, -0.9, -0.7, -0.5])
for ax in axes[-1]:
    ax.set_xlabel("w₀  (equation of state today)")
for ax in axes[:, 0]:
    ax.set_ylabel("wₐ  (evolution)")
handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in FILLS] + [
    plt.Line2D([], [], marker="o", ls="none", ms=6, color=SURFACE, mec=INK, mew=1.2),
    plt.Line2D([], [], marker="o", ls="none", ms=8, color="#eb6834", mec=SURFACE, mew=1.5)]
fig.legend(handles, ["68% region", "95%", "99.7%", "best fit", "ΛCDM (−1, 0) and IHD (−0.997, +0.002)"],
           loc="upper left", bbox_to_anchor=(0.01, 0.945), ncol=5, frameon=False, fontsize=9.5, columnspacing=1.6)
fig.suptitle("Evolving dark energy against ΛCDM and IHD: DESI DR2 BAO + CMB prior + supernovae",
             x=0.012, ha="left", fontsize=12.5, fontweight="bold")
fig.tight_layout(rect=(0, 0, 1, 0.90), h_pad=2.0)
fig.savefig(HERE / "figures" / "w0wa_regions.png", dpi=170)
