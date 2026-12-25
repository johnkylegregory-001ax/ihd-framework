"""Figure for the echo transfer function (reads the output of echo_transfer.py).

Run with:  uv run python make_echo_figure.py
"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).parent
SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e7e6e2"
BLUE, ORANGE = "#2a78d6", "#eb6834"

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "font.family": "DejaVu Sans", "font.size": 10.5, "text.color": INK, "axes.edgecolor": GRID,
    "axes.labelcolor": INK2, "axes.titlesize": 11, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.titlepad": 10, "axes.spines.top": False, "axes.spines.right": False, "xtick.color": INK2,
    "ytick.color": INK2, "xtick.major.size": 0, "ytick.major.size": 0, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.8, "lines.linewidth": 2, "lines.solid_capstyle": "round",
    "legend.frameon": False})
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 4.9))

g = json.loads((HERE / "echo_transfer.json").read_text())["grid"]
w = np.array(g["omega"])
ax1.plot(w, g["curves"]["4.0"]["abs_K"], color=BLUE, label="films 4 apart")
ax1.plot(w, g["curves"]["8.0"]["abs_K"], color=ORANGE, label="films 8 apart")
ax1.set(xlim=(0, 1.2), ylim=(0, 0.2), xlabel="frequency, GM ω/c³", ylabel="echo transfer function, |K|",
        title="How much of the wave entering the horizon comes back out")
for mode, x in (("220", 0.37367), ("330", 0.59944), ("440", 0.80918)):
    ax1.plot([x, x], [0.0, 0.168], color=INK2, lw=1.0, ls=(0, (4, 3)))
    ax1.annotate(f"{mode} mode", (x + 0.012, 0.172), color=INK, fontsize=9)
ax1.annotate("below about 0.3 the barrier\nlets almost nothing through", (0.015, 0.05), color=INK, fontsize=9)
ax1.legend(loc="upper left", fontsize=9)

d = np.load(HERE / "echo_transfer_waves.npz")
t = d["t"] - 70.0
m = (t > 70) & (t < 170)
ax2.plot(t[m], d["evolved"][m], color=INK, lw=3.2, label="evolved wave equation")
ax2.plot(t[m], d["predicted"][m], color=BLUE, lw=1.3, label="transfer function applied to the black-hole run")
ax2.set(xlim=(70, 170), xlabel="time after the direct signal, GM/c³", ylabel="echo signal / primary peak",
        title="The transfer function reproduces the evolved echoes")
ax2.legend(loc="upper right", fontsize=9)
fig.suptitle("Echo transfer function for a fading stack (non-spinning hole, ℓ = 2, even parity, outermost film at depth 40)",
             x=0.008, ha="left", fontsize=12.5, fontweight="bold")
fig.tight_layout(rect=(0, 0, 1, 0.93), w_pad=2.5)
fig.savefig(HERE / "figures" / "echo_transfer.png", dpi=170)
