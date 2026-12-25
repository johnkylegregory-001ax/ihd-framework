"""Render echo_well.npz (from simulate.py) as a film: the well in bits above, the distant signal below.

Run with:  uv run python render.py            (writes echo_well.mp4 and echo_well_poster.png)
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FFMpegWriter

HERE = Path(__file__).parent
plt.rcParams["animation.ffmpeg_path"] = "/path/to/ihd-wrk/miniforge3/envs/ihd-paraview/bin/ffmpeg"
BG, INK, DIM, CYAN, ORANGE, VIOLET, GOLD = "#07090f", "#e8ecf4", "#7f8aa3", "#5fd4ff", "#ff9a4d", "#c58bff", "#ffd27a"
plt.rcParams.update({"figure.facecolor": BG, "axes.facecolor": BG, "savefig.facecolor": BG, "font.family": "DejaVu Sans", "font.size": 13,
                     "text.color": INK, "axes.edgecolor": "#2a3142", "axes.labelcolor": DIM, "xtick.color": DIM, "ytick.color": DIM,
                     "xtick.major.size": 0, "ytick.major.size": 0})

d = np.load(HERE / "echo_well.npz")
x, t, psi, v = d["x"], d["t"], d["psi"], d["v"]
x_films, y_films, bits, x_floor = d["x_films"], d["y_films"], d["bits"], float(d["x_floor"])
obs, t_obs = d["obs"], d["t_obs"]
unit_ms = float(d["mass"]) * 4.925491e-3
kappa = 0.25
step = np.log(2) / kappa
x_of_bit = lambda n: x_films[0] - (n - bits[0]) * step

DPI = 120                              # 1920 x 1080
fig = plt.figure(figsize=(16, 9), dpi=DPI)
ax = fig.add_axes([0.045, 0.40, 0.935, 0.50])
ax2 = fig.add_axes([0.045, 0.085, 0.935, 0.22])

ax.set_xlim(x_floor - 9, 112)
ax.set_ylim(-0.78, 1.18)
ax.axvspan(x_floor - 9, x_floor, color=GOLD, alpha=0.9, lw=0)
ax.fill_between(x, -0.78, -0.78 + 4.2 * v, color=ORANGE, alpha=0.28, lw=0)
for xf, yf in zip(x_films, y_films):
    ax.axvline(xf, color=VIOLET, lw=1.3, alpha=0.18 + 0.75 * (yf / y_films[0]) ** 0.3)
tick_bits = [20, 40, 60, 80, 100, 120]
ax.set_xticks([x_of_bit(n) for n in tick_bits] + [0, 50, 100], [f"{n} bits" for n in tick_bits] + ["barrier", "50", "100"])
ax.set_yticks([])
for s in ("top", "right", "left"):
    ax.spines[s].set_visible(False)
ax.text(x_floor - 4.5, 0.2, "floor: one Planck length above the horizon", rotation=90, ha="center", va="center", color=BG, fontsize=11, weight="bold")
ax.text(x_films[0] + 5, 1.08, f"←  {len(x_films)} films, one per bit, each half as strong as the one above", ha="left", color=VIOLET, fontsize=12.5)
ax.text(6, -0.60, "barrier\n(the light ring)", color=ORANGE, fontsize=12, ha="left")
ax.text(108, 1.08, "to the observer  →", color=DIM, fontsize=12.5, ha="right")
ax.text(x_of_bit(55), -0.68, "depth in bits: each bit doubles the blueshift a falling wave has gained", color=DIM, fontsize=12.5, ha="center")
line, = ax.plot(x, psi[0], color=CYAN, lw=1.8)
glow, = ax.plot(x, psi[0], color=CYAN, lw=6, alpha=0.16)
inside = x < -8
ghost, = ax.plot(x[inside], np.clip(5 * psi[0][inside], -0.7, 1.0), color=INK, lw=0.8, alpha=0.45)
ax.text(x_of_bit(78), 0.62, "thin line: the same wave, five times enlarged", color=DIM, fontsize=11, ha="center")
stamp = fig.text(0.045, 0.945, "", fontsize=17, color=INK, weight="bold")
stage = fig.text(0.98, 0.945, "", fontsize=15, color=INK, ha="right")
fig.text(0.045, 0.345, "what a distant observer records", color=DIM, fontsize=12.5)
fig.text(0.98, 0.012, "Solution of the wave equation on a non-spinning hole with the film stack of Revision 16.1.  Film strength y₀ = 0.5 for visibility; the searches allow at most about 0.1 to 0.5.",
         color=DIM, fontsize=10, ha="right")

ax2.set_xlim(0, t[-1])
ax2.set_ylim(-0.37, 0.37)
ax2.set_yticks([])
ax2.set_xticks(np.arange(0, t[-1], 200), [f"{k:.0f} ms" for k in np.arange(0, t[-1], 200) * unit_ms])
for s in ("top", "right", "left"):
    ax2.spines[s].set_visible(False)
trace, = ax2.plot([], [], color=CYAN, lw=1.4)
cursor = ax2.axvline(0, color=INK, lw=0.8, alpha=0.5)
note = ax2.text(0, 0.29, "", color=GOLD, fontsize=12.5, ha="center")
first = ax2.text(0, 0.29, "", color=DIM, fontsize=12.5, ha="center")

stages = ((0, "a pulse falls toward the black hole"), (55, "part rings off the barrier and escapes; the rest falls down the well"),
          (318, "each film returns a copy, half as strong as the last"), (460, "the copies climb back up the well"),
          (640, "they cross the barrier: the echo"))
sub = max(1, len(t_obs) // 6000)


def draw(i):
    line.set_ydata(psi[i])
    glow.set_ydata(psi[i])
    ghost.set_ydata(np.clip(5 * psi[i][inside], -0.7, 1.0))
    stamp.set_text(f"t = {t[i]:5.0f} GM/c³  =  {t[i] * unit_ms:5.1f} ms")
    stage.set_text([s for t0, s in stages if t[i] >= t0][-1])
    m = t_obs <= t[i]
    trace.set_data(t_obs[m][::sub], obs[m][::sub])
    cursor.set_xdata([t[i], t[i]])
    if t[i] > 262:
        first.set_text("the signal general relativity gives")
        first.set_x(262)
    if t[i] > 835:
        note.set_text("echo")
        note.set_x(855)
    return line, glow, trace, cursor


writer = FFMpegWriter(fps=30, codec="libx264", extra_args=["-pix_fmt", "yuv420p", "-crf", "19"])
poster = int(np.argmin(np.abs(t - 405)))
with writer.saving(fig, str(HERE / "echo_well.mp4"), dpi=DPI):
    for i in range(len(t)):
        draw(i)
        writer.grab_frame()
        if i == poster:
            fig.savefig(HERE / "echo_well_poster.png", dpi=DPI)
draw(len(t) - 1)
fig.savefig(HERE / "echo_well_final.png", dpi=DPI)
print(f"wrote echo_well.mp4 ({len(t)} frames, {len(t) / 30:.0f} s)")
