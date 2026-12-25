"""Figure for the energy-floor closure (reads candidate_tests.json; NORMALISATION.md sections 9 to 12).

Run with:  uv run python make_closure_figure.py
"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from normalisation import ALPHA_REG, H0_REG, L_HBAR, U_GAMMA, rho_crit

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
fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(16.5, 4.9), gridspec_kw={"width_ratios": [1, 1, 1.05]})

cands = json.loads((HERE / "candidate_tests.json").read_text())["candidates"]
c = np.array([v["c"] for v in cands.values()])
d = np.array([v["bao_cmb"]["dchi2"] for v in cands.values()])
fit = np.polyfit(c, d, 2)
grid = np.linspace(2.39, 2.57, 200)
ax1.plot(grid, np.polyval(fit, grid), color=BLUE)
ax1.plot(c, d, "o", color=BLUE, ms=5)
for name, x, dy in (("12/5", 2.4, 0.6), ("√6", np.sqrt(6), 0.7), ("π²/4", np.pi**2 / 4, 0.9), ("5/2", 2.5, 0.8)):
    ax1.annotate(name, (x, np.polyval(fit, x)), (x + 0.004, np.polyval(fit, x) + dy), fontsize=9.5, color=INK)
ax1.axhline(1, color=INK2, lw=0.8, ls=":")
ax1.axhline(4, color=INK2, lw=0.8, ls=":")
ax1.text(2.568, 1.15, "1σ", fontsize=8.5, color=INK2, ha="right")
ax1.text(2.568, 4.15, "2σ", fontsize=8.5, color=INK2, ha="right")
ax1.set(xlim=(2.39, 2.57), ylim=(-0.4, 16), xlabel="coefficient c in  ε = c·L²·u_γ  (present epoch)", ylabel="χ² above the fit with Ω_m free",
        title="DESI + Planck, H₀ the only free number")

eps = ALPHA_REG * rho_crit(H0_REG)
a = np.linspace(0.78, 1.1, 300)
coef = eps / ((L_HBAR + np.log(a)) ** 2 * U_GAMMA / a**4)
ax2.plot(a, coef, color=BLUE)
ax2.axhline(np.pi**2 / 4, color=ORANGE, lw=1.2)
ax2.text(0.785, np.pi**2 / 4 + 0.07, "π²/4", color=ORANGE, fontsize=9.5)
ax2.plot([1.0], [eps / (L_HBAR**2 * U_GAMMA)], "o", color=INK, ms=5)
ax2.annotate("now", (1.0, 2.46), (1.012, 2.05), fontsize=9.5, color=INK)
a_x = 1 / 1.221804
ax2.plot([a_x], [eps / ((L_HBAR + np.log(a_x)) ** 2 * U_GAMMA / a_x**4)], "o", color=AQUA, ms=6)
ax2.annotate("one-bit crossing,\nz = 0.2218", (a_x, 1.11), (0.83, 0.62), fontsize=9.5, color=AQUA)
ax2.set(xlim=(0.78, 1.1), ylim=(0.5, 3.8), xlabel="scale factor", ylabel="ε / (L²·u_γ) at that epoch",
        title="The coefficient holds at one moment only")

rows = [("bath's Hubble friction, 3·H_γ", 1 / np.pi), ("bath's dilution rate, 4·H_γ", 4 / (3 * np.pi)), ("4π·H_γ", 4 / 3)]
ax3.axvspan(1.396 - 0.007, 1.396 + 0.007, color=ORANGE, alpha=0.35, lw=0)
ax3.axvline(1.396, color=ORANGE, lw=1.2)
ax3.barh(range(len(rows)), [r[1] for r in rows], color=BLUE, height=0.5)
for i, (label, k) in enumerate(rows):
    ax3.text(k - 0.02, i, f"{k:.3f}", va="center", ha="right", fontsize=9.5, color="white")
ax3.set_yticks(range(len(rows)), [r[0] for r in rows])
ax3.invert_yaxis()
ax3.grid(axis="y", visible=False)
ax3.text(1.385, 2.62, "data: 1.396 ± 0.007", color=ORANGE, fontsize=9.5, ha="right")
ax3.set(xlim=(0, 1.6), ylim=(2.8, -0.6), xlabel="K = γ / (3π·H_γ) at the crossing", title="K as a ratio of frictions")
fig.tight_layout()
fig.savefig(HERE / "figures" / "closure.png", dpi=150)
print("wrote figures/closure.png")
