"""Film: the energy floor through cosmic history, the one-bit crossing, and the closure registered there.

Left, above: the energy densities of the photon bath, of matter and of the floor against the size of the universe.
Left, below: the width of the accessible band, artanh(Delta), in bits.  Right: the band itself, from a photon of the
bath up to the Planck energy, and at the crossing the floor's quantum built up one equal step for each e-fold of it
(Revision 16.1 sections 12 and 13).  Numbers from history.py.

Run with:  uv run python render.py            (writes floor_history.mp4, floor_history_poster.png, floor_history_final.png)
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FFMpegWriter

import history as hs

HERE = Path(__file__).parent
plt.rcParams["animation.ffmpeg_path"] = "/path/to/ihd-wrk/miniforge3/envs/ihd-paraview/bin/ffmpeg"
BG, INK, DIM, CYAN, ORANGE, VIOLET, GOLD = "#07090f", "#e8ecf4", "#7f8aa3", "#5fd4ff", "#ff9a4d", "#c58bff", "#ffd27a"
plt.rcParams.update({"figure.facecolor": BG, "axes.facecolor": BG, "savefig.facecolor": BG, "font.family": "DejaVu Sans", "font.size": 13,
                     "text.color": INK, "axes.edgecolor": "#2a3142", "axes.labelcolor": DIM, "xtick.color": DIM, "ytick.color": DIM,
                     "xtick.major.size": 0, "ytick.major.size": 0, "xtick.minor.size": 0, "ytick.minor.size": 0})
FPS = 30
K_DATA = "1.396 ± 0.007"
A_MIN, A_MAX = 1e-3, 3.4
# (seconds, scale factor): the cursor's path, with holds at the landmarks
KEYS = ((0.0, A_MIN), (4.5, hs.A_PHOTON), (6.0, hs.A_PHOTON), (9.0, 0.6), (10.5, hs.A_MATTER), (11.5, hs.A_MATTER), (12.5, hs.A_CROSS),
        (22.5, hs.A_CROSS), (24.5, 1.0), (26.5, 1.0), (30.0, 3.2), (31.0, 3.2))
END = int(FPS * KEYS[-1][0])
ease = lambda v: 0.5 - 0.5 * np.cos(np.pi * np.clip(v, 0.0, 1.0))
sup = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def sci(x, digits=2):
    e = int(np.floor(np.log10(abs(x))))
    return f"{x / 10.0**e:.{digits}f} × 10{str(e).translate(sup)}"


def a_at(t):
    for (t0, a0), (t1, a1) in zip(KEYS[:-1], KEYS[1:]):
        if t <= t1:
            w = float(ease((t - t0) / (t1 - t0)))
            return a0 if a0 == a1 else (np.exp(np.log(a0) + w * (np.log(a1) - np.log(a0))) if a0 < 0.5 else a0 + w * (a1 - a0))
    return KEYS[-1][1]


a_grid = np.geomspace(A_MIN, A_MAX, 1200)
DPI = 120                              # 1920 x 1080
fig = plt.figure(figsize=(16, 9), dpi=DPI)
ax = fig.add_axes([0.065, 0.455, 0.585, 0.40])
ax2 = fig.add_axes([0.065, 0.115, 0.585, 0.245])
ax3 = fig.add_axes([0.705, 0.115, 0.27, 0.50])

for axis in (ax, ax2):
    axis.set_xscale("log")
    axis.set_xlim(A_MIN, A_MAX)
    for s_ in ("top", "right"):
        axis.spines[s_].set_visible(False)
    axis.minorticks_off()
ax.set_yscale("log")
ax.set_ylim(3e-17, 2.0)
ax.set_yticks([1e-15, 1e-12, 1e-9, 1e-6, 1e-3], ["10⁻¹⁵", "10⁻¹²", "10⁻⁹", "10⁻⁶", "10⁻³"])
ax.minorticks_off()
ax.set_xticks([1e-3, 1e-2, 0.1, 0.5, 1], ["redshift 999", "99", "9", "1", "0"])
ax2.set_xticks([1e-3, 1e-2, 0.1, 0.5, 1, 2], ["0.001", "0.01", "0.1", "0.5", "1", "2"])
ax2.set_xlabel("size of the universe, today = 1", fontsize=11.5)
ax.plot(a_grid, hs.photons(a_grid), color=CYAN, lw=2.0)
ax.plot(a_grid, hs.matter(a_grid), color=VIOLET, lw=2.0)
ax.plot(a_grid, hs.floor(a_grid), color=GOLD, lw=2.4)
ax.text(2.2e-3, hs.photons(2.2e-3) * 0.012, "the photon bath", color=CYAN, fontsize=12.5, rotation=-18)
ax.text(1.4e-2, hs.matter(1.4e-2) * 5.0, "matter", color=VIOLET, fontsize=12.5, rotation=-13.5)
ax.text(1.25e-3, hs.EPS_I * 3.2, "the floor", color=GOLD, fontsize=12.5)
ax.text(1.0, 6e-17, "today", color=DIM, fontsize=10.5, ha="center")
fig.text(0.065, 0.868, "energy in a cubic metre of space, joules", color=DIM, fontsize=12)
fig.text(0.065, 0.373, "width of the accessible band, in bits", color=DIM, fontsize=12)
ax2.set_ylim(0, 1.42)
ax2.set_yticks([0, 0.5, 1.0])
ax2.axhline(1.0, color=DIM, lw=0.8, ls=(0, (2, 3)))
band_line, = ax2.plot([], [], color=GOLD, lw=2.2)
marks = []
for a_, col in ((hs.A_PHOTON, CYAN), (hs.A_MATTER, VIOLET), (hs.A_CROSS, GOLD)):
    marks.append((a_, [ax.axvline(a_, color=col, lw=0.9, alpha=0.0, ls=(0, (4, 4))), ax2.axvline(a_, color=col, lw=0.9, alpha=0.0, ls=(0, (4, 4)))]))
cur = [ax.axvline(A_MIN, color=INK, lw=0.9, alpha=0.6), ax2.axvline(A_MIN, color=INK, lw=0.9, alpha=0.6)]
dots = ax.scatter([A_MIN] * 3, [1, 1, 1], s=42, c=[CYAN, VIOLET, GOLD], zorder=5)
dot2 = ax2.scatter([A_MIN], [0], s=42, color=GOLD, zorder=5)
one_bit = ax2.text(hs.A_CROSS * 0.93, 1.09, "", color=GOLD, fontsize=12, ha="right")

# the band, drawn in doublings of energy above a photon of today's bath
TOP = hs.L_HBAR / np.log(2)
ax3.set_xlim(0, 1)
ax3.set_ylim(-9, TOP + 7)
ax3.axis("off")
ax3.imshow(np.linspace(0, 1, 256)[::-1, None], extent=(0.06, 0.24, -6, TOP), aspect="auto", cmap="magma", vmin=-0.25, vmax=1.25, alpha=0.9, zorder=1)
cover = ax3.fill_between([0.05, 0.25], -9, 0, color=BG, zorder=2, lw=0)
for b in range(0, 110, 10):
    ax3.plot([0.24, 0.27], [TOP - b, TOP - b], color=DIM, lw=0.8, zorder=3)
ax3.text(0.15, TOP + 1.6, "Planck energy", color=INK, fontsize=11.5, ha="center")
foot = ax3.text(0.15, -3.5, "", color=CYAN, fontsize=11.5, ha="center", va="top", linespacing=1.3)
width_txt = ax3.text(0.30, 0.5 * TOP, "", color=INK, fontsize=11.5, va="center", linespacing=1.4)
for n_ in range(1, 74):
    ax3.plot([0.60, 0.74], [TOP - n_ / np.log(2)] * 2, color=BG, lw=0.6, zorder=4)
stair = ax3.fill_between([0.60, 0.74], 0, 0, color=GOLD, alpha=0.0, lw=0, zorder=3)
stair_txt = ax3.text(0.78, 0.0, "", color=GOLD, fontsize=11.5, va="center", linespacing=1.4)
fig.text(0.705, 0.628, "the band", color=DIM, fontsize=12)

title = fig.text(0.065, 0.94, "The energy floor through cosmic history", fontsize=17, weight="bold")
stage = fig.text(0.975, 0.905, "", fontsize=13.5, color=INK, ha="right", va="top", linespacing=1.35)
read = fig.text(0.705, 0.80, "", fontsize=12.5, color=INK, va="top", linespacing=1.5)
closure = fig.text(0.705, 0.80, "", fontsize=11.8, color=GOLD, va="top", linespacing=1.5)
fig.text(0.975, 0.022, "The corpus's background with the registry's values (Revisions 14.11 to 16.1): matter 0.308, the floor 5.479 × 10⁻¹⁰ J/m³, H₀ = 67.81.  "
         "The closure is registered, not derived; K is taken from DESI and Planck.", color=DIM, fontsize=9.6, ha="right")

T_X = 12.5                                               # arrival at the crossing; the closure is shown during the hold
L_X, STEP_EV = hs.L_CROSS, hs.E_STAR / hs.L_CROSS / hs.EV


def draw(i):
    t = i / FPS
    a = float(a_at(t))
    for ln in cur:
        ln.set_xdata([a, a])
    dots.set_offsets([[a, hs.photons(a)], [a, hs.matter(a)], [a, float(hs.floor(a))]])
    m = a_grid <= a
    band_line.set_data(a_grid[m], hs.band_bits(a_grid[m]))
    bits = float(hs.band_bits(a))
    dot2.set_offsets([[a, bits]])
    for a_, lines in marks:
        for ln in lines:
            ln.set_alpha(0.7 if a >= a_ * 0.999 else 0.0)
    if a >= hs.A_CROSS * 0.999:
        one_bit.set_text("one bit")
    # the band
    low = -np.log2(a)
    cover.remove()
    globals()["cover"] = ax3.fill_between([0.05, 0.25], -9, low, color=BG, zorder=2, lw=0)
    foot.set_y(low - 1.2)
    foot.set_text(f"a photon of the bath\n{hs.T_GAMMA / a:.3g} K")
    width_txt.set_text(f"{hs.support_bits(a):.1f}\ndoublings\nof energy")
    in_hold = T_X <= t < 22.5
    # readouts, or the closure during the hold at the crossing
    z = 1 / a - 1
    when = f"redshift {z:.3g}" if z > 0.0005 else ("today" if abs(z) <= 0.0005 else f"{a:.2f} times today's size")
    if not in_hold or t < T_X + 2.5:
        read.set_text(f"{when}\nage {hs.age_gyr(a):.2f} billion years\nfloor's quantum / expansion's: {hs.E_STAR / (hs.HBAR * hs.H0 * np.sqrt(float(hs.e2(a)))):.3f}\naccessible band: {bits:.3f} bits")
        closure.set_text("")
    else:
        read.set_text("")
        closure.set_text("the closure registered here (Revision 16.1, eq. 12):\n"
                         "expansion rate  =  K × width of the band\n"
                         "        × the rate the photon bath alone would give\n"
                         f"K = {K_DATA} from the data")
    # the floor's quantum built up over the e-folds of the band
    fill = float(ease((t - (T_X + 5.0)) / 3.5)) if in_hold else 0.0
    globals()["stair"].remove()
    globals()["stair"] = ax3.fill_between([0.60, 0.74], low, low + fill * (TOP - low), color=GOLD, alpha=0.85 if fill > 0 else 0.0, lw=0, zorder=3)
    if fill > 0:
        stair_txt.set_y(low + 0.5 * fill * (TOP - low))
        stair_txt.set_text(f"{fill * L_X:.1f} e-folds\n{sci(fill * L_X * STEP_EV)} eV" + ("\n= the floor's\nquantum" if fill > 0.999 else ""))
    else:
        stair_txt.set_text("")
    if t < 4.5:
        s = "early on, the photon bath and matter far outweigh the floor"
    elif a < hs.A_MATTER * 0.999:
        s = "redshift 9.7: the floor overtakes the photon bath"
    elif a < hs.A_CROSS * 0.999:
        s = "redshift 0.31: the floor overtakes matter"
    elif t < T_X + 2.5:
        s = "redshift 0.2218, the one-bit crossing: the floor's quantum is 3/2 of the\nexpansion's, and the accessible band is exactly one bit wide"
    elif t < T_X + 5.0:
        s = "the corpus registers its closure at this moment,\nbecause it is defined without reference to now"
    elif t < T_X + 8.5:
        s = f"read as a ground-state shift: each e-fold of the band adds\nthe same {sci(STEP_EV, 1)} eV to the floor's quantum"
    elif in_hold:
        s = "the size of that step is what the data fix (K).\nIt is not yet derived"
    elif a < 1.0005:
        s = "today: the accessible band is 1.10 bits wide"
    else:
        s = "from here the floor drives the expansion;\nthe accessible band tends to 1.28 bits"
    stage.set_text(s)


writer = FFMpegWriter(fps=FPS, codec="libx264", extra_args=["-pix_fmt", "yuv420p", "-crf", "19"])
with writer.saving(fig, str(HERE / "floor_history.mp4"), dpi=DPI):
    for i in range(END):
        draw(i)
        writer.grab_frame()
        if i == int(FPS * (T_X + 9.0)):
            fig.savefig(HERE / "floor_history_poster.png", dpi=DPI)
draw(END - 1)
fig.savefig(HERE / "floor_history_final.png", dpi=DPI)
print(f"wrote floor_history.mp4 ({END} frames, {END / FPS:.0f} s)")
