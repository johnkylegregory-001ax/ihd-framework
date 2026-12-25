"""Figure for MICROSCOPIC_SPECTRUM_AND_OPEN_ITEMS.md: the critical frequency, the two strength laws, the shape moment.

Run with:  uv run python make_open_items_figure.py
"""

import logging
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad

warnings.filterwarnings("ignore")
logging.disable(logging.CRITICAL)
import qnm                                                   # noqa: E402

from echo_model import N, OMEGA, T_AXIS, Remnant             # noqa: E402
from film_stack import stack_reflectivity                    # noqa: E402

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
fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(16.5, 4.9), gridspec_kw={"width_ratios": [1, 1.25, 1]})

# 1. Mode frequencies over kappa against spin
spins = np.linspace(0.0, 0.95, 96)
kappa = np.sqrt(1 - spins**2) / (2 * (1 + np.sqrt(1 - spins**2)))
omega_h = spins / (2 * (1 + np.sqrt(1 - spins**2)))
for (l, m), colour in (((2, 2), BLUE), ((3, 3), AQUA), ((4, 4), VIOLET)):
    w = np.array([qnm.modes_cache(s=-2, l=l, m=m, n=0)(a=a)[0].real for a in spins])
    ax1.plot(spins, w / kappa, color=colour, ls="--", lw=1.2)
    ax1.plot(spins, (w - m * omega_h) / kappa, color=colour, label=f"{l}{m}0")
ax1.axhline(np.sqrt(2 * np.pi), color=ORANGE, lw=1.2)
ax1.text(0.94, np.sqrt(2 * np.pi) - 0.32, "critical frequency, √(2π)·κ", color=ORANGE, fontsize=9, ha="right")
ax1.plot([0.68642], [2.50189], "o", color=INK, ms=5)
ax1.annotate("equal-mass remnant,\nfrequency at infinity", (0.68642, 2.50189), (0.30, 4.6), fontsize=9, color=INK2,
             arrowprops={"arrowstyle": "-", "color": INK2, "lw": 0.8})
ax1.set(xlim=(0, 0.95), ylim=(0, 6), xlabel="spin", ylabel="frequency / surface gravity",
        title="Solid: in the films' frame. Dashed: at infinity")
ax1.legend(loc="upper left", fontsize=9, ncol=3)

# 2. Echo of the simulated waveform under the two strength laws
rem = Remnant(62.7, 0.68, 0.09)
step = np.log(2.0) / rem.kappa
n_up = rem.n_films - 1
cells = [(rem.depth + step * (n_up - j), 4.0 ** -j, 0.0) for j in range(1, n_up + 1)]


def echo_of(films, source):
    w = OMEGA[rem.band]
    r = stack_reflectivity((w - rem.m_omega_h).astype(complex), films) * rem.sqrt_g(w) * rem.parity(w)
    tr = np.zeros(N, dtype=complex)
    rt = r * rem.r_bh(w)
    tr[rem.band] = rt / (1.0 - rt)
    return np.fft.ifft(tr * np.fft.fft(source))


src = rem.source("peak")
t_ms = T_AXIS * rem.unit * 1e3
keep = (t_ms > 200) & (t_ms < 360)
ax2.plot(t_ms[keep], np.abs(echo_of(rem.stack(0.19), src))[keep], color=BLUE, label="adopted law, halving inward, y₀ = 0.19")
ax2.plot(t_ms[keep], np.abs(echo_of(cells, src))[keep], color=ORANGE, label="cells law, 4⁻ʲ from the floor, no free number")
ax2.axvspan(236.0 - 9.4, 236.0 + 9.4, color=GRID, alpha=0.7, lw=0)
ax2.text(236.0, 0.083, "window scanned\nin the second search", ha="center", va="top", fontsize=8.5, color=INK2)
ax2.set(xlim=(200, 360), ylim=(0, 0.088), xlabel="time after the strain peak, ms (GW250114)", ylabel="echo envelope / signal peak",
        title="Echo of the simulated waveform, two strength laws")
ax2.legend(loc="upper right", fontsize=9, bbox_to_anchor=(1.0, 0.80))

# 3. Shape moment against the width of the occupied spectrum
r = 0.595157
A = lambda u: 2 * r * np.cosh(2 * u)
widths = np.geomspace(0.05, 37.0, 80)
mz = [2 * r * quad(lambda u: 1 / np.sqrt(A(u)), 0, w)[0] / quad(lambda u: np.sqrt(A(u)), 0, w, epsabs=0, epsrel=1e-10)[0] for w in widths]
ax3.plot(2 * widths / np.log(2), mz, color=BLUE)
ax3.axhline(0.8, color=INK2, lw=0.8, ls=":")
ax3.text(0.17, 0.12, "dotted: corpus stress-test value 0.8", fontsize=9, color=INK2)
ax3.axvline(1.1018, color=AQUA, lw=1.2)
ax3.text(1.2, 3e-13, "accessible band\ntoday, 1.10 bits", fontsize=9, color=AQUA)
ax3.axvline(106.684, color=ORANGE, lw=1.2)
ax3.text(98, 3e-6, "whole support,\n106.7 bits", fontsize=9, color=ORANGE, ha="right")
ax3.set(xscale="log", yscale="log", xlim=(0.15, 130), ylim=(1e-17, 3), xlabel="width of a number-flat occupied spectrum, bits",
        ylabel="shape moment M_Z", title="A wide spectrum freezes the response")
ax3.set_xticks([0.2, 1, 10, 100], ["0.2", "1", "10", "100"])
ax3.minorticks_off()

fig.tight_layout()
fig.savefig(HERE / "figures" / "open_items.png", dpi=150)
print("wrote figures/open_items.png")
