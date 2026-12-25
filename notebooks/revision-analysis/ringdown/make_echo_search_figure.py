"""Figure for the GW250114 echo search (reads the output of echo_search.py).

Run with:  uv run python make_echo_search_figure.py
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
res = json.loads((HERE / "echo_search.json").read_text())["GW250114"]
fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.6, 4.9), gridspec_kw={"width_ratios": [1.5, 1, 1]})

shift, snr = np.array(res["series"]["shift_ms"]), np.array(res["series"]["snr"])
m = (shift > -150) & (shift < 780)
bgq = res["background"]
ax1.axvspan(-12, 12, color=ORANGE, alpha=0.18, lw=0)
ax1.plot(shift[m], snr[m], color=BLUE, lw=0.9)
for q, lab in ((bgq["q90_snr"], "90% of background"), (bgq["q99_snr"], "99%")):
    ax1.axhline(q, color=INK2, lw=1.0, ls=(0, (4, 3)))
    ax1.annotate(lab, (775, q + 0.08), ha="right", va="bottom", color=INK2, fontsize=9)
ax1.annotate("predicted onset\n±12 ms", (16, 5.35), ha="left", va="top", color=ORANGE, fontsize=9.5)
ax1.set(xlim=(-150, 780), ylim=(0, 5.5), xlabel="echo onset relative to the prediction, ms", ylabel="coherent signal-to-noise ratio",
        title="Nothing stands out at the predicted time")

bg = np.array(bgq["max_window_snr"])
frac = 1.0 - np.arange(len(bg)) / len(bg)
keep = bg < 6.5
ax2.plot(bg[keep], frac[keep], color=BLUE)
on = res["on_source"]["snr"]
ax2.axvline(on, color=ORANGE, lw=1.6)
ax2.annotate(f"on-source {on:.2f}\np = {res['p_value']:.2f}", (on + 0.08, 0.5), ha="left", va="center", color=ORANGE, fontsize=9.5)
ax2.set(yscale="log", xlim=(1.2, 6.5), ylim=(3e-4, 1.2), xlabel="largest signal-to-noise ratio in a ±12 ms window",
        ylabel="fraction of background positions above", title=f"Background: {bgq['n']} positions")

ys = np.array([float(k) for k in res["injections"]])
for scale, col, lab in (("2.0", AQUA, "stand-in × 2"), ("1.0", BLUE, "stand-in as it is"), ("0.5", INK2, "stand-in × 0.5")):
    eff = [res["injections"][str(y)][scale] for y in ys]
    ax3.plot(ys, eff, color=col, marker="o", ms=4)
    lim = res["upper_limit_90"][scale]
    ax3.annotate(f"{lab}: y₀ < {lim:.2f}", (2.05, {"2.0": 0.30, "1.0": 0.20, "0.5": 0.10}[scale]), ha="right", va="center", color=col, fontsize=9.5)
ax3.axhline(0.9, color=INK2, lw=1.0, ls=(0, (4, 3)))
ax3.set(xscale="log", xlim=(0.09, 2.2), ylim=(0, 1.03), xlabel="film strength y₀", ylabel="fraction of added echoes louder than on-source",
        title="90% upper limits on y₀")
ax3.set_xticks([0.1, 0.2, 0.5, 1.0, 2.0], ["0.1", "0.2", "0.5", "1", "2"])
ax3.minorticks_off()
fig.suptitle("Search of the GW250114 strain for the echo of the binary film stack (H1 and L1, public data)", x=0.008, ha="left", fontsize=12.5, fontweight="bold")
fig.tight_layout(rect=(0, 0, 1, 0.93), w_pad=2.2)
fig.savefig(HERE / "figures" / "echo_search.png", dpi=170)
