"""Figure for the film-stack model (reads the output of film_stack.py).

Run with:  uv run python make_film_figure.py
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from film_stack import EXAMPLES, stack_reflectivity
from wall_evolution import X_OBS, X_PULSE, envelope

HERE = Path(__file__).parent
SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e7e6e2"
COLOURS = ["#2a78d6", "#eb6834", "#1baf7a"]

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "font.family": "DejaVu Sans", "font.size": 10.5, "text.color": INK, "axes.edgecolor": GRID,
    "axes.labelcolor": INK2, "axes.titlesize": 11, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.titlepad": 10, "axes.spines.top": False, "axes.spines.right": False, "xtick.color": INK2,
    "ytick.color": INK2, "xtick.major.size": 0, "ytick.major.size": 0, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.8, "lines.linewidth": 2, "lines.solid_capstyle": "round",
    "legend.frameon": False})
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 4.9))

k = np.linspace(0.005, 1.2, 3000)
for (name, films), col in zip(EXAMPLES.items(), COLOURS):
    ax1.plot(k, np.abs(stack_reflectivity(k, films)), color=col, label=name)
for mode, w in (("220", 0.37367), ("330", 0.59944), ("440", 0.80918)):
    ax1.plot([w, w], [0.0, 0.172], color=INK2, lw=1.0, ls=(0, (4, 3)))
    ax1.annotate(f"{mode} mode", (w + 0.012, 0.178), ha="left", color=INK, fontsize=9)
ax1.set(xlim=(0, 1.2), ylim=(0, 0.27), xlabel="frequency, GM ω/c³", ylabel="reflectivity of the stack, |ρ|",
        title="What the stack reflects, by frequency")
ax1.legend(loc="upper right", fontsize=9)

d = np.load(HERE / "film_stack_waves.npz")
t = d["t"] - (X_PULSE + X_OBS)
peak = np.abs(d["black_hole"]).max()
m = (t > 40) & (t < 330)
for name, col in zip(EXAMPLES, COLOURS):
    w = d[name.replace(" ", "_").replace(",", "")]
    ax2.semilogy(t[m], (envelope(w - d["black_hole"]) / peak)[m], color=col, label=name)
ax2.set(xlim=(40, 330), ylim=(1e-5, 1), xlabel="time after the direct signal, GM/c³",
        ylabel="echo signal / primary peak", title="Echoes: outermost film at depth 40, so the first return is at 80")
ax2.legend(loc="upper right", fontsize=9)
fig.suptitle("The leaf as a stack of films (non-spinning hole, ℓ = 2, even parity)", x=0.008, ha="left",
             fontsize=12.5, fontweight="bold")
fig.tight_layout(rect=(0, 0, 1, 0.93), w_pad=2.5)
fig.savefig(HERE / "figures" / "film_stack.png", dpi=170)
