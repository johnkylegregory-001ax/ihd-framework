"""Render echo_data.npz (from prepare.py) as a film: GW250114's record, the cells-law echo, and what the search computes.

Run with:  uv run python render.py            (writes echo_data.mp4, echo_data_poster.png, echo_data_final.png)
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

DET = "L1"
S_LIMIT = 0.68                        # 90% limit on the scale for GW250114 alone, source from the peak, typical noise (ECHO_SEARCH_V3.md)
FPS = 30
d = np.load(HERE / "echo_data.npz")
t, data, merger, echo = d["t_ms"], d[f"data_{DET}"], d[f"merger_{DET}"], d[f"echo_peak_{DET}"]
lag, cu, cv, su, sv, ginv = d["lag_ms"], d["cu"], d["cv"], d["su_peak"], d["sv_peak"], d["ginv"]
bg, delay, window = d["bg"], float(d["delay_ms"]), float(d["window_ms"])
scan_max, scan_max_ms, scan_share = float(d["scan_max"]), float(d["scan_max_ms"]), float(np.mean(d["scan_bg"] >= d["scan_max"]))
pos = delay + lag                     # when the echo would begin, ms after the peak
in_win = np.abs(lag) <= window
quad = lambda a, b: ginv[0, 0] * a * a + 2 * ginv[0, 1] * a * b + ginv[1, 1] * b * b
curve = lambda s: np.sqrt(quad(cu + s * su, cv + s * sv))
on_source = lambda s: float(curve(s)[in_win].max())
share = lambda x: float(np.mean(bg >= x))
median = float(np.median(bg))
print(f"on-source {on_source(0):.2f}; with the predicted echo {on_source(1):.2f} (noise above: {share(on_source(1)):.4f});"
      f" at the limit {on_source(S_LIMIT):.2f} (noise above: {share(on_source(S_LIMIT)):.3f}); noise median {median:.2f}")

ease = lambda x: 0.5 - 0.5 * np.cos(np.pi * np.clip(x, 0.0, 1.0))
A, B1, B2, C, C2, D, E, F, END = 0, 90, 150, 270, 510, 630, 780, 930, 1050

DPI = 120                              # 1920 x 1080
fig = plt.figure(figsize=(16, 9), dpi=DPI)
ax = fig.add_axes([0.045, 0.555, 0.935, 0.325])
ax2 = fig.add_axes([0.045, 0.115, 0.70, 0.315])
ax3 = fig.add_axes([0.765, 0.115, 0.215, 0.315], sharey=ax2)
X_LIM = (-110, 905)

ax.set_xlim(*X_LIM)
ax.set_yticks([])
ax.set_xticks(np.arange(-100, 901, 100), [f"{k} ms" for k in np.arange(-100, 901, 100)])
for s_ in ("top", "right", "left"):
    ax.spines[s_].set_visible(False)
win1 = ax.axvspan(delay - window, delay + window, color=GOLD, alpha=0.0, lw=0)
rec, = ax.plot(t, data, color=INK, lw=0.7, alpha=0.6)
fit, = ax.plot(t[t < 150], merger[t < 150], color=CYAN, lw=1.8)
pred, = ax.plot([], [], color=GOLD, lw=1.9)
slide, = ax.plot([], [], color=GOLD, lw=1.3, alpha=0.75)
fig.text(0.045, 0.895, "the record: strain in the Livingston detector, divided by its noise", color=DIM, fontsize=12.5)
lab_fit = ax.text(18, 0.80, "the merger, fitted with\na simulated waveform", color=CYAN, fontsize=12, transform=ax.get_xaxis_transform(), va="top")
lab_pred = ax.text(delay + 16, 0.93, "", color=GOLD, fontsize=12, transform=ax.get_xaxis_transform(), va="top")

ax2.set_xlim(*X_LIM)
ax2.set_ylim(0, 6.0)
ax2.set_xticks(np.arange(-100, 901, 100), [f"{k} ms" for k in np.arange(-100, 901, 100)])
ax2.set_yticks([0, 1, 2, 3, 4, 5])
for s_ in ("top", "right"):
    ax2.spines[s_].set_visible(False)
ax2.axvspan(delay - window, delay + window, color=GOLD, alpha=0.16, lw=0)
real, = ax2.plot([], [], color=CYAN, lw=1.5)
added, = ax2.plot([], [], color=GOLD, lw=1.9)
cursor = ax2.axvline(pos[0], color=INK, lw=0.8, alpha=0.0)
mark = ax2.scatter([delay], [0], s=46, color=INK, zorder=5, alpha=0.0)
fig.text(0.045, 0.445, "what the search computes: how well the predicted echo fits the record (signal-to-noise), for each time it could begin", color=DIM, fontsize=12.5)
ax2.text(delay, 5.62, "the predicted time", color=GOLD, fontsize=11.5, ha="center")
med2 = ax2.axhline(median, color=VIOLET, lw=0.9, alpha=0.0, ls=(0, (2, 3)))
lab_med = ax2.text(-104, median + 0.09, "", color=VIOLET, fontsize=10.5)
lab_max = ax2.text(-104, 5.9, "", color=INK, fontsize=10.5, va="top", linespacing=1.3)
lead, = ax2.plot([36, scan_max_ms - 2], [4.92, scan_max + 0.07], color=DIM, lw=0.8, visible=False)
lab_max.set_visible(False)

counts, edges = np.histogram(bg, bins=np.linspace(0, 6.0, 91))
bars = ax3.barh(0.5 * (edges[1:] + edges[:-1]), counts / counts.max(), height=edges[1] - edges[0], color=VIOLET, alpha=0.0, lw=0)
ax3.set_xlim(0, 1.12)
ax3.set_xticks([])
plt.setp(ax3.get_yticklabels(), visible=False)
for s_ in ("top", "right", "bottom"):
    ax3.spines[s_].set_visible(False)
level2 = ax2.axhline(0, color=INK, lw=0.9, alpha=0.0, ls=(0, (4, 4)))
level3 = ax3.axhline(0, color=INK, lw=1.4, alpha=0.0)
med3 = ax3.axhline(median, color=VIOLET, lw=1.0, alpha=0.0, ls=(0, (2, 3)))
lab_bg = fig.text(0.98, 0.445, "", color=VIOLET, fontsize=12.5, ha="right")
read = ax3.text(1.10, 5.95, "", color=INK, fontsize=12.5, ha="right", va="top", linespacing=1.35)

stamp = fig.text(0.045, 0.945, "GW250114: looking for the echo of the cells law", fontsize=17, color=INK, weight="bold")
stage = fig.text(0.98, 0.945, "", fontsize=14.5, color=INK, ha="right")
fig.text(0.98, 0.047, "Public strain from GWOSC, drawn between 60 and 500 Hz.  The search is the third echo search (analysis/ECHO_SEARCH_V3.md), its rules fixed before the data were looked at.",
         color=DIM, fontsize=9.8, ha="right")
fig.text(0.98, 0.018, "Echo size: the wave entering the horizon is counted from the strain peak.  Counted from the horizon's formation the predicted echo is a third larger and the limit is 0.48.",
         color=DIM, fontsize=9.8, ha="right")

stages = ((A, "the loudest merger recorded so far"),
          (B1, "after the merger the record is detector noise"),
          (B2, "the cells law's echo, drawn to the same scale: smaller than the noise"),
          (C, "so the search slides that shape along the record and measures the agreement"),
          (C2, "at the predicted time: 0.96.  Noise alone gives more 99 times in 100"),
          (D, "had the predicted echo been in the record"),
          (E, f"the limit: at {S_LIMIT} of that size, nine in ten would still rise above the middle of the noise"),
          (F, "the record as it is: no echo at the predicted time"))


def scale_at(i):
    if i < D:
        return 0.0
    if i < E:
        return float(ease((i - D) / 80))
    if i < F:
        return 1.0 - (1.0 - S_LIMIT) * float(ease((i - E) / 50))
    return S_LIMIT * (1.0 - float(ease((i - F) / 45)))


def draw(i):
    stage.set_text([s for i0, s in stages if i >= i0][-1])
    y_half = 9.6 - (9.6 - 1.95) * float(ease((i - B1) / (B2 - B1)))
    ax.set_ylim(-y_half, y_half)
    s = scale_at(i)
    rec.set_ydata(data + s * echo)
    lab_fit.set_alpha(1.0 - float(ease((i - B1) / 40)))
    # the prediction, drawn in from the left
    shown = float(ease((i - B2 - 20) / 70))
    win1.set_alpha(0.16 * float(ease((i - B2) / 30)))
    if i >= B2 + 20:
        m = (t >= delay - 45) & (t <= delay - 45 + shown * (t[-1] - delay + 45))
        pred.set_data(t[m], echo[m])
        lab_pred.set_text("the predicted echo")
    sweep = (i - C) / (C2 - C - 20)
    pred.set_alpha(0.35 if 0 <= sweep < 1 else 1.0)
    if 0 <= sweep < 1:
        k = int(sweep * (len(lag) - 1))
        slide.set_data(t, np.interp(t - lag[k], t, echo, left=0.0, right=0.0))
        cursor.set_xdata([pos[k], pos[k]])
        cursor.set_alpha(0.5)
        real.set_data(pos[:k + 1], curve(0.0)[:k + 1])
        if pos[k] > scan_max_ms + 25:
            lab_max.set_visible(True)
            lead.set_visible(True)
            lab_max.set_text(f"largest value in this stretch:\n{scan_max:.1f}.  Noise alone does as well\nin one stretch in {1 / scan_share:.0f}")
    elif sweep >= 1:
        slide.set_data([], [])
        cursor.set_alpha(0.0)
        real.set_data(pos, curve(0.0))
        real.set_alpha(1.0 if s == 0 else 0.4)
    # the noise's own values, and the value in the window
    a = float(ease((i - C2) / 45))
    for b in bars:
        b.set_alpha(0.6 * a)
    med3.set_alpha(0.9 * a)
    med2.set_alpha(0.55 * a)
    if i >= C2:
        lab_bg.set_text("the same measure at 12,449 places in the noise")
        lab_med.set_text("middle of the noise")
        v = on_source(s)
        for ln in (level2, level3):
            ln.set_ydata([v, v])
            ln.set_alpha(0.85 * a)
        mark.set_offsets([[pos[in_win][np.argmax(curve(s)[in_win])], v]])
        mark.set_alpha(a)
        p = share(v)
        often = f"{100 * p:.0f} times in 100" if p >= 0.01 else f"{1000 * p:.0f} times in 1000"
        head = "echo added: none" if s < 0.005 else f"echo added: {s:.2f} of the prediction"
        read.set_text(f"{head}\nat the predicted time: {v:.2f}\nnoise alone gives more {often}")
    if s > 0:
        added.set_data(pos, curve(s))
    else:
        added.set_data([], [])


writer = FFMpegWriter(fps=FPS, codec="libx264", extra_args=["-pix_fmt", "yuv420p", "-crf", "19"])
with writer.saving(fig, str(HERE / "echo_data.mp4"), dpi=DPI):
    for i in range(END):
        draw(i)
        writer.grab_frame()
        if i == E - 20:
            fig.savefig(HERE / "echo_data_poster.png", dpi=DPI)
draw(END - 1)
fig.savefig(HERE / "echo_data_final.png", dpi=DPI)
print(f"wrote echo_data.mp4 ({END} frames, {END / FPS:.0f} s)")
