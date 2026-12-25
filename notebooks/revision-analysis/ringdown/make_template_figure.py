"""Figure for the GW250114 echo template (reads the output of echo_template.py).

Run with:  uv run python make_template_figure.py
"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

HERE = Path(__file__).parent
SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e7e6e2"
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
RAMP = LinearSegmentedColormap.from_list("blue", ["#cde2fb", "#86b6ef", "#3987e5", "#1c5cab"])

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "font.family": "DejaVu Sans", "font.size": 10.5, "text.color": INK, "axes.edgecolor": GRID,
    "axes.labelcolor": INK2, "axes.titlesize": 11, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.titlepad": 10, "axes.spines.top": False, "axes.spines.right": False, "xtick.color": INK2,
    "ytick.color": INK2, "xtick.major.size": 0, "ytick.major.size": 0, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.8, "lines.linewidth": 1.8, "lines.solid_capstyle": "round",
    "legend.frameon": False})
res = json.loads((HERE / "echo_template.json").read_text())
data = np.genfromtxt(HERE / "templates" / "gw250114_echo_templates.csv", delimiter=",", names=True)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.0), gridspec_kw={"width_ratios": [1.25, 1]})

t = data["time_s"] * 1e3
m = (t > 215) & (t < 330)
for key, col, lab in (("echo_a24_p07_y01", ORANGE, "films 24 apart (16.2 ms between pulses)"),
                      ("echo_a8_p07_y01", BLUE, "films 8 apart (5.4 ms between pulses)")):
    ax1.plot(t[m], 100 * data[key][m], color=col, label=lab)
ax1.axvline(res["delay_s"] * 1e3, color=INK2, lw=1.0, ls=(0, (4, 3)))
ax1.annotate(f"predicted onset\n{res['delay_s'] * 1e3:.0f} ms", (res["delay_s"] * 1e3 - 1.2, 1.1), ha="right", color=INK, fontsize=9)
ax1.set(xlim=(215, 330), ylim=(-1.6, 1.6), xlabel="time after the ringdown begins, ms (detector frame)",
        ylabel="strain, % of the initial ringdown amplitude",
        title="Echo of the GW250114 ringdown for two film spacings (y₀ = 0.1, fading ratio 0.7)")
ax1.legend(loc="lower right", fontsize=9)

sc = res["scan"]
need = np.array([[np.nan if v is None else v for v in sc["y0_needed_for_fraction_0.125"][str(a)]] for a in sc["spacings"]])
im = ax2.imshow(need, cmap=RAMP, aspect="auto", origin="lower")
ax2.set_xticks(range(len(sc["ratios"])), [str(p) for p in sc["ratios"]])
ax2.set_yticks(range(len(sc["spacings"])), [f"{a:.0f}" for a in sc["spacings"]])
ax2.grid(False)
for i in range(need.shape[0]):
    for j in range(need.shape[1]):
        ax2.text(j, i, f"{need[i, j]:.2f}", ha="center", va="center", fontsize=9, color=INK if need[i, j] < 0.62 else SURFACE)
ax2.set(xlabel="fading ratio per film", ylabel="film spacing, GM/c³",
        title="Film strength y₀ needed for an echo at 1/8 of the mode's SNR")
fig.suptitle("Echo template for the GW250114 remnant, detector frame", x=0.008, ha="left", fontsize=12.5, fontweight="bold")
fig.tight_layout(rect=(0, 0, 1, 0.93), w_pad=2.5)
fig.savefig(HERE / "figures" / "echo_template.png", dpi=170)
