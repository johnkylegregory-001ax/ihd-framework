"""Figure for the second echo search (reads the output of echo_search_v2.py).

Run with:  uv run python make_echo_search_v2_figure.py
"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).parent
SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e7e6e2"
BLUE, ORANGE, AQUA, VIOLET = "#2a78d6", "#eb6834", "#1baf7a", "#7a5cd6"

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "font.family": "DejaVu Sans", "font.size": 10.5, "text.color": INK, "axes.edgecolor": GRID,
    "axes.labelcolor": INK2, "axes.titlesize": 11, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.titlepad": 10, "axes.spines.top": False, "axes.spines.right": False, "xtick.color": INK2,
    "ytick.color": INK2, "xtick.major.size": 0, "ytick.major.size": 0, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.8, "lines.linewidth": 1.8, "lines.solid_capstyle": "round",
    "legend.frameon": False})
res = json.loads((HERE / "echo_search_v2.json").read_text())
names = list(res["events"])
short = [n.split("_")[0] for n in names]
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.0), gridspec_kw={"width_ratios": [1, 1.15]})

rows = np.arange(len(names))[::-1]
for y, n in zip(rows, names):
    e = res["events"][n]
    q = e["background_snr_quantiles"]
    ax1.plot([q["0.5"], q["0.99"]], [y, y], color=GRID, lw=7, solid_capstyle="butt")
    ax1.plot([q["0.9"]] * 2, [y - 0.22, y + 0.22], color=INK2, lw=1.2)
    ax1.plot([e["on_source_snr"]], [y], "o", color=ORANGE, ms=7)
    ax1.annotate(f"p = {e['p_value']:.2f}", (4.45, y), ha="right", va="center", color=INK2, fontsize=9)
ax1.set_yticks(rows, short)
ax1.set(xlim=(1.2, 4.5), ylim=(-1.75, len(names) - 0.3), xlabel="largest coherent signal-to-noise ratio in the predicted window",
        title="No event stands out from its own background")
ax1.grid(axis="y", visible=False)
ax1.annotate("bar: background, median to 99%;  tick: 90%;  dot: at the predicted time", (1.25, -1.45), ha="left", va="bottom", color=INK2, fontsize=9)

models = (("formation", AQUA, "source from horizon formation"), ("peak", BLUE, "from the strain peak (the stated result)"),
          ("peak_corotating", VIOLET, "from the peak, only above the horizon's rotation frequency"), ("late", INK2, "from 10 masses after the peak"))
labels = short + ["all seven"]
rows2 = np.arange(len(labels))[::-1]
for y, n in zip(rows2, names + [None]):
    block = res["combined"] if n is None else res["events"][n]
    lim, sens = block["limits"], block["sensitivity"]
    for key, col, _ in models:
        a, b = lim.get(key), sens.get(key)
        v = None if a is None or b is None else max(a, b)           # the safer of the limit as run and the typical limit
        if v is None:
            ax2.annotate(">1", (1.12, y), ha="center", va="center", color=col, fontsize=8.5)
        else:
            ax2.plot([v], [y], "o", color=col, ms=7)
ax2.axhline(0.5, color=GRID, lw=1.0)
for key, col, lab in models:
    ax2.plot([], [], "o", color=col, ms=7, label=lab)
ax2.set_yticks(rows2, labels)
ax2.set(xscale="log", xlim=(0.045, 1.25), ylim=(-0.7, len(labels) - 0.3), xlabel="90% upper limit on the film strength y₀",
        title="Limits on y₀ for four choices of the source (the safer of as-run and typical)")
ax2.set_xticks([0.05, 0.1, 0.2, 0.5, 1.0], ["0.05", "0.1", "0.2", "0.5", "1"])
ax2.minorticks_off()
ax2.grid(axis="y", visible=False)
ax2.legend(loc="upper left", bbox_to_anchor=(0.0, -0.16), fontsize=9, ncol=2, columnspacing=1.5, handletextpad=0.3)
fig.suptitle("Second echo search: seven mergers, echoes sourced by a simulated waveform", x=0.008, ha="left", fontsize=12.5, fontweight="bold")
fig.tight_layout(rect=(0, 0.02, 1, 0.93), w_pad=2.5)
fig.savefig(HERE / "figures" / "echo_search_v2.png", dpi=170)
