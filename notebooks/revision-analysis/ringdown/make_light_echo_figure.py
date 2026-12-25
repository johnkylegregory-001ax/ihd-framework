"""Figure for the returned-light search in Cyg X-1 (reads the output of light_echo_search.py).

Run with:  uv run python make_light_echo_figure.py
"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).parent
SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e7e6e2"
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "font.family": "DejaVu Sans", "font.size": 10.5, "text.color": INK, "axes.edgecolor": GRID,
    "axes.labelcolor": INK2, "axes.titlesize": 11, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.titlepad": 10, "axes.spines.top": False, "axes.spines.right": False, "xtick.color": INK2,
    "ytick.color": INK2, "xtick.major.size": 0, "ytick.major.size": 0, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.8, "lines.linewidth": 1.8, "lines.solid_capstyle": "round",
    "legend.frameon": False})
res = json.loads((HERE / "light_echo_search.json").read_text())["Cyg X-1"]
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 4.9), gridspec_kw={"width_ratios": [1, 1.35]})

freq, power, smooth = (np.array(res["spectrum"][k]) for k in ("freq", "power", "smooth"))
n = min(len(freq), len(power), len(smooth))
freq, power, smooth = freq[:n], power[:n], smooth[:n]
m = (freq > 2) & (freq < 128)
ax1.plot(freq[m], power[m] - res["noise"], color=BLUE, lw=0.8, label="measured, counting noise removed")
ax1.plot(freq[m], smooth[m] - res["noise"], color=ORANGE, lw=1.6, label="smooth model")
ax1.set(xscale="log", yscale="log", xlim=(2, 128), xlabel="frequency, Hz", ylabel="power (Leahy units)",
        title=f"Cyg X-1 power spectrum, {res['n_segments'] * 64 / 1e3:.1f} ks")
ax1.set_xticks([2, 5, 10, 20, 50, 100], ["2", "5", "10", "20", "50", "100"])
ax1.minorticks_off()
ax1.legend(loc="lower left", fontsize=9)

tau, z = np.array(res["scan"]["tau"]), np.array(res["scan"]["z"])
ax2.plot(tau, z, color=BLUE, lw=0.8)
ax2.axhline(0, color=INK2, lw=0.8)
for spin, t in ((0.95, 0.129), (0.99, 0.247), (0.9985, 0.576)):
    ax2.axvline(t, color=ORANGE, lw=1.0, ls=(0, (4, 3)))
    ax2.annotate(f"spin {spin}", (t * 1.03, -4.3), color=ORANGE, fontsize=9, ha="left", va="bottom")
ax2.annotate(f"largest value {res['z_max']:.2f}, at the edge of the range;\nthe scan swings widely just below the edge,\nas broad features of the spectrum do", (0.112, res["z_max"] - 0.05), xytext=(0.75, 3.75),
             color=INK, fontsize=9, ha="left", va="center", arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
ax2.set(xscale="log", xlim=(0.11, 2.6), ylim=(-4.5, 4.5), xlabel="delay of the copy, s", ylabel="size of the ripple, in standard errors",
        title=f"No significant ripple (p = {res['p_value']:.2f}); copy smaller than {100 * res['upper_limit']:.2f}% at 90%")
ax2.set_xticks([0.11, 0.2, 0.5, 1, 2], ["0.11", "0.2", "0.5", "1", "2"])
ax2.minorticks_off()
fig.suptitle("Search for returned light in Cyg X-1 (Rossi X-ray Timing Explorer, 1999, public data)", x=0.008, ha="left", fontsize=12.5, fontweight="bold")
fig.tight_layout(rect=(0, 0, 1, 0.93), w_pad=2.5)
fig.savefig(HERE / "figures" / "light_echo.png", dpi=170)
