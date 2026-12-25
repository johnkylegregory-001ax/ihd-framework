"""Figure for the log-space note (reads the output of log_space.py).

Run with:  uv run python make_log_space_figure.py
"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from film_depth import L_LOG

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
res = json.loads((HERE / "log_space.json").read_text())
spec = np.load(HERE / "log_space_spectra.npz")
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.2), gridspec_kw={"width_ratios": [1, 1.15]})

# Left: energies of a background quantum and of one of the hole's own quanta, against depth
fl = res["floor"]
n_floor, n_films = fl["floor_bit"], fl["films"]
band_end = n_floor - fl["span_bits"]
top, floor_t = 0.5 * np.log2(2 * np.pi), -np.log2(2 * np.pi)          # log2 of sqrt(2 pi) and of 1 / 2 pi
n = np.linspace(96, n_floor, 200)
sky = lambda x: top + (x - band_end)
hole = lambda x: floor_t + (x - n_floor)
ax1.plot(n[n <= band_end], sky(n[n <= band_end]), color=ORANGE)
ax1.plot(n, hole(n), color=BLUE)
for j in range(n_films):
    ax1.plot([n_floor - j] * 2, [-41, -38.6], color=INK, lw=1.0)
ax1.axvline(n_floor, color=INK, lw=1.2)
ax1.axvline(band_end, color=INK2, lw=1.0, ls=(0, (4, 3)))
ax1.axhline(top, color=GRID, lw=1.0)
ax1.plot([band_end], [top], "o", color=ORANGE, ms=6)
ax1.plot([n_floor], [floor_t], "o", color=BLUE, ms=6)
ax1.annotate("a quantum of\nthe cosmic\nbackground", (97.6, -11.5), color=ORANGE, fontsize=9.5, ha="left", va="top")
ax1.annotate("a quantum at the\nhole's own temperature", (121.5, -19.0), color=BLUE, fontsize=9.5, ha="left", va="top")
ax1.annotate("reaches the top of the band,\n√(2π)·kT_P: the stack begins", (band_end + 0.7, top + 1.4), color=INK, fontsize=9, ha="left", va="bottom")
ax1.annotate("floor, one Planck\nlength up: kT_P/2π\non every black hole", (n_floor + 0.8, floor_t), color=INK, fontsize=9, ha="left", va="center")
ax1.annotate(f"{n_films} films, one per bit", (0.5 * (band_end + n_floor), -37.9), color=INK, fontsize=9, ha="center", va="bottom")
ax1.annotate("", (band_end, -33.3), (n_floor, -33.3), arrowprops=dict(arrowstyle="<->", color=INK2, lw=1.0))
ax1.annotate(f"{fl['span_bits']:.2f} bits = log₂(T_sky / T_H) − 3.98", (0.5 * (band_end + n_floor) + 1.5, -32.8), color=INK2, fontsize=9, ha="center", va="bottom")
ax1.set(xlim=(96, 148), ylim=(-41, 8), xlabel="depth, bits of blueshift", ylabel="energy seen by an observer at rest, log₂(E / kT_P)",
        title="The stack spans the bits between sky and hole")

# Right: thermal emission in l = 2 gravitons, no spin, with and without films
w = spec["omega"]
scale = 1e6 / (2 * np.pi)
m = (w > 0.2) & (w < 0.62)
ax2.plot(w[m], scale * spec["y0_0.7"][m], color=BLUE, lw=0.9, label="with the film stack, y₀ = 0.7")
ax2.plot(w[m], scale * spec["bare"][m], color=ORANGE, lw=2.0, label="bare hole")
row = res["films_emission"]["rows"]["0.7"]
ax2.annotate(f"total with films: {100 * row['power_ratio']:.1f}% of the bare hole's\n{100 * row['film_share']:.0f}% of it starts in the films\nlines {np.pi / 294.87:.4f} apart in Mω, the echo spacing",
             (0.615, 0.62 * scale * spec["y0_0.7"][m].max()), color=INK, fontsize=9, ha="right", va="center")
ax2.set(xlim=(0.2, 0.62), ylim=(0, None), xlabel="frequency Mω  (G = c = 1)", ylabel="power per unit Mω, 10⁻⁶ ħc⁶/G²M²",
        title="Thermal emission, ℓ = 2 gravitons, no spin (one polarisation, one m)")
ax2.legend(loc="upper left", fontsize=9)
fig.suptitle("The film stack in logarithmic variables (GW250114 remnant: 62.7 solar masses)", x=0.008, ha="left", fontsize=12.5, fontweight="bold")
fig.tight_layout(rect=(0, 0, 1, 0.93), w_pad=2.5)
fig.savefig(HERE / "figures" / "log_space.png", dpi=170)
