"""Figure for the reflecting-layer evolution (reads the output of wall_evolution.py).

Run with:  uv run python make_layer_figure.py
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from wall_evolution import envelope

HERE = Path(__file__).parent
SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e7e6e2"
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
DIRECT = 70.0                      # light-travel time in to x = 0 and out to the observer

d = np.load(HERE / "wall_evolution_waves.npz")
t = d["t"] - DIRECT
peak = np.abs(d["black_hole"]).max()
env = lambda y: envelope(y) / peak

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "font.family": "DejaVu Sans", "font.size": 10.5, "text.color": INK, "axes.edgecolor": GRID,
    "axes.labelcolor": INK2, "axes.titlesize": 11, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.titlepad": 10, "axes.spines.top": False, "axes.spines.right": False, "xtick.color": INK2,
    "ytick.color": INK2, "xtick.major.size": 0, "ytick.major.size": 0, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.8, "lines.linewidth": 2, "lines.solid_capstyle": "round",
    "legend.frameon": False})
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 4.9))

m = (t > -5) & (t < 330)
for key, col, depth in (("layer_depth_80", AQUA, 80), ("layer_depth_40", ORANGE, 40), ("layer_depth_20", BLUE, 20)):
    ax1.semilogy(t[m], env(d[key])[m], color=col, label=f"layer at depth {depth}")
    ax1.annotate(f"first echo\nat 2 × {depth}", (2 * depth + 4, 0.35), ha="center", va="bottom", color=INK, fontsize=9)
ax1.semilogy(t[m], env(d["black_hole"])[m], color=INK, lw=1.6, label="black hole")
ax1.set(xlim=(-5, 330), ylim=(1e-9, 20), xlabel="time after the direct signal, GM/c³",
        ylabel="signal envelope / primary peak", title="A layer near the horizon: echoes, not a shifted ringdown")
ax1.legend(loc="lower left", fontsize=9)

m = (t > 0) & (t < 380)
for key, col, lab in (("memory_r0.1_tau0", BLUE, "no memory"), ("memory_r0.1_tau20", ORANGE, "memory time 20"),
                      ("memory_r0.1_tau40", AQUA, "memory time 40")):
    ax2.semilogy(t[m], env(d[key] - d["black_hole"])[m], color=col, label=lab)
for i, tau in enumerate((20.0, 40.0)):
    tt = np.array([60.0, 380.0])
    ax2.semilogy(tt, 2e-3 * np.exp(-(tt - 60.0) / tau), color=INK2, lw=1.1, ls=(0, (4, 3)),
                 label="decay at the memory time" if i == 0 else None)
    ax2.annotate(f"{tau:.0f}", (386, 2e-3 * np.exp(-320.0 / tau)), color=INK, fontsize=9, va="center")
ax2.set(xlim=(0, 410), ylim=(1e-14, 1), xlabel="time after the direct signal, GM/c³",
        ylabel="|difference from black hole| / primary peak",
        title="Memory kernel at depth 10: no slow exponential appears")
ax2.legend(loc="upper right", fontsize=9, title="reflectivity 0.1")
fig.suptitle("Time-domain response with a reflecting layer (Schwarzschild, ℓ = 2)", x=0.008, ha="left",
             fontsize=12.5, fontweight="bold")
fig.tight_layout(rect=(0, 0, 1, 0.93), w_pad=2.5)
fig.savefig(HERE / "figures" / "layer_evolution.png", dpi=170)
