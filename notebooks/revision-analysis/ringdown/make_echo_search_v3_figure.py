"""Figure for the third echo search (reads the stored results of echo_search_v3.py).

Run with:  uv run python make_echo_search_v3_figure.py
"""

import json
import pickle
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import echo_search_v3 as v3
from echo_search_v2 import ALL_MODELS, DATA, N_DRAW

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

events = json.loads((HERE / "echo_events.json").read_text())
results = [pickle.loads((DATA / f"v3_{ev['name']}.pkl").read_bytes()) for ev in events]
fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(16.5, 4.9), gridspec_kw={"width_ratios": [1.25, 0.9, 1]})

r = results[0]
t, s = r["series"]
ax1.axvspan(-r["window_ms"], r["window_ms"], color=GRID, alpha=0.8, lw=0)
ax1.plot(t, s, color=BLUE, lw=0.9)
for q, style in ((0.5, ":"), (0.9, "--")):
    ax1.axhline(np.sqrt(np.quantile(r["bg"], q)), color=INK2, lw=0.9, ls=style)
ax1.text(495, np.sqrt(np.quantile(r["bg"], 0.9)) + 0.08, "90% of background windows", ha="right", fontsize=8.5, color=INK2)
ax1.text(495, np.sqrt(np.quantile(r["bg"], 0.5)) + 0.08, "background median", ha="right", fontsize=8.5, color=INK2)
ax1.annotate("predicted\nwindow", (0, 4.25), ha="center", fontsize=9, color=INK2)
ax1.set(xlim=(-150, 500), ylim=(0, 4.8), xlabel="onset, ms from the cells law's prediction (293.6 ms)", ylabel="coherent signal-to-noise ratio",
        title="GW250114: nothing at the predicted time")

names = [x["name"].split("_")[0] for x in results]
pct = [100 * np.mean(x["bg"] < x["stat"]) for x in results]
ax2.barh(range(len(names)), pct, color=BLUE, height=0.55)
ax2.axvline(50, color=INK2, lw=0.9, ls=":")
ax2.set_yticks(range(len(names)), names)
ax2.invert_yaxis()
ax2.grid(axis="y", visible=False)
ax2.set(xlim=(0, 100), xlabel="percentile of the on-source value in its background", title="On-source values sit low")

rng = np.random.default_rng(v3.SEED + 2)
w = np.array([x["mu"] ** 2 for x in results])
draw = lambda arrs: sum(wi * rng.choice(a, size=N_DRAW) for wi, a in zip(w, arrs))
med = np.median(draw([x["bg"] for x in results]))
labels = {"formation": "from horizon formation", "peak": "from the strain peak", "peak_corotating": "peak, above the rotation frequency", "late": "10 masses after the peak"}
for m, colour in zip(("formation", "peak", "peak_corotating", "late"), (ORANGE, BLUE, AQUA, VIOLET)):
    eff = [np.mean(draw([x["inj"][(m, sc)] for x in results]) > med) for sc in v3.S_GRID]
    ax3.plot(v3.S_GRID, eff, "o-", color=colour, ms=4, label=labels[m])
ax3.axhline(0.9, color=INK2, lw=0.9, ls="--")
ax3.axvline(1.0, color=INK, lw=1.0)
ax3.text(1.04, 0.05, "the prediction", fontsize=9, color=INK, rotation=90, va="bottom")
ax3.set(xscale="log", xlim=(0.23, 3.0), ylim=(0, 1.02), xlabel="amplitude scale s on the predicted echo", ylabel="share of added echoes above the background median",
        title="Seven events together, typical limits")
ax3.set_xticks([0.25, 0.5, 1, 2], ["0.25", "0.5", "1", "2"])
ax3.minorticks_off()
ax3.legend(loc="lower left", fontsize=8.5)
fig.tight_layout()
fig.savefig(HERE / "figures" / "echo_search_v3.png", dpi=150)
print("wrote figures/echo_search_v3.png")
