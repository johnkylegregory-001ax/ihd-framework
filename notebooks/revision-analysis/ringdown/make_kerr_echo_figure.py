"""Figure for the spinning barrier and the first echo (reads the output of kerr_greybody.py).

Run with:  uv run python make_kerr_echo_figure.py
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
d = json.loads((HERE / "kerr_greybody.json").read_text())
w = np.array(d["grid"]["omega"])
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 4.9))

ax1.plot(w, d["grid"]["spin_0.0"], color=BLUE, label="no spin")
ax1.plot(w, d["grid"]["spin_0.68"], color=ORANGE, label="spin 0.68")
for x, col, lab in ((0.37367, BLUE, "220 mode,\nno spin"), (d["at_220"]["omega"], ORANGE, "220 mode,\nspin 0.68")):
    ax1.plot([x, x], [0.0, 0.47], color=col, lw=1.0, ls=(0, (4, 3)))
    ax1.annotate(lab, (x - 0.012, 0.56), ha="right", color=INK, fontsize=9)
ax1.set(xlim=(0.2, 1.0), ylim=(-0.02, 1.02), xlabel="frequency, GM ω/c³", ylabel="fraction of energy that escapes",
        title="The barrier seen from inside (ℓ = m = 2)")
ax1.legend(loc="lower right", fontsize=9)

fe = d["first_echo"]
from scipy.interpolate import CubicSpline

from film_stack import geometric, stack_reflectivity

fine = np.linspace(0.2, 1.0, 1601)
esc = np.sqrt(np.clip(CubicSpline(w, d["grid"]["spin_0.68"])(fine), 0.0, None))
for a_step, col in ((8.0, BLUE), (24.0, ORANGE)):
    rho = np.abs(stack_reflectivity((fine - d["m_omega_h"]).astype(complex), geometric(fe["depth"], a_step, 8, 0.12, 0.7)))
    ax2.plot(fine, esc * rho, color=col, label=f"films {a_step:.0f} apart")
x = d["at_220"]["omega"]
ax2.plot([x, x], [0.0, 0.118], color=INK2, lw=1.0, ls=(0, (4, 3)))
ax2.annotate("220 mode", (x + 0.012, 0.118), color=INK, fontsize=9)
ax2.annotate("below 0.39 the stack sees a\nnegative frequency and the\nbarrier lets nothing out", (0.205, 0.128), color=INK, fontsize=9)
ax2.set(xlim=(0.2, 1.0), ylim=(0, 0.16), xlabel="frequency, GM ω/c³", ylabel="first-echo amplitude factor",
        title=f"First echo at spin 0.68, outermost film at depth {fe['depth']:.0f}")
ax2.legend(loc="upper right", fontsize=9)
fig.suptitle("Spinning remnant: what escapes the barrier, and what the first echo carries", x=0.008, ha="left",
             fontsize=12.5, fontweight="bold")
fig.tight_layout(rect=(0, 0, 1, 0.93), w_pad=2.5)
fig.savefig(HERE / "figures" / "kerr_echo.png", dpi=170)
