"""Jewel reference laws: occupation against energy for four counting rules.
Usage: python reference_laws.py OUT.png
The points are the screening table that all JWL-LIT studies share (computed by JewelCore.wl).
Haldane-Wu (g = 1/2) and Fermi-Dirac are drawn from their closed forms; the Jewel lines join the points."""
import glob, json, os, sys
from pathlib import Path
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.lines import Line2D
from scipy.interpolate import PchipInterpolator as P
for p in glob.glob(os.environ.get("LATO", os.path.expanduser("~/.fonts")) + "/Lato-*.ttf"): fm.fontManager.addfont(p)
FONT = "Lato" if any(e.name == "Lato" for e in fm.fontManager.ttflist) else "DejaVu Sans"
BG, FG, MU, GR = "#0B1124", "#F4F0E6", "#B4BEDA", "#26304F"
plt.rcParams.update({"font.family": FONT, "font.size": 12, "text.color": FG, "axes.edgecolor": MU, "axes.labelcolor": FG,
    "xtick.color": MU, "ytick.color": MU, "axes.facecolor": BG, "figure.facecolor": BG, "savefig.facecolor": BG, "axes.spines.top": False, "axes.spines.right": False})
T = json.loads((Path(__file__).parent / "python/JWL-LIT-EXS-001/JWL-EXS-001_results.json").read_text())["reference_table"]
x = np.array([r["x"] for r in T], float); c = lambda k: np.array([r[k] for r in T], float)
hw, fd = (lambda t: 1 / np.sqrt(.25 + np.exp(2 * t))), (lambda t: 1 / (1 + np.exp(t)))
assert abs(hw(x) - c("haldane_wu_g_half")).max() < 1e-9 and abs(fd(x) - c("fermi_dirac")).max() < 1e-9
f, a = plt.subplots(figsize=(12, 9.4)); f.subplots_adjust(.075, .115, .972, .805); s = np.linspace(-2, 4, 400)
a.grid(axis="y", color=GR, lw=.8); a.set_axisbelow(True)
u = s[s >= 0]; js, jm = c("jewel_selfconsistent"), c("jewel_minimal"); m = x >= 0
for name, col, mk, st, lines, y in (
    ("Haldane-Wu, g = 1/2", "#8FC2FF", "s", "-", [(s, hw(s))], c("haldane_wu_g_half")),
    ("Jewel, minimal", "#7FE0B0", "^", "--", [(s[s <= -1], np.full((s <= -1).sum(), 2.)), (u, P(x[m], jm[m])(u))], jm),
    ("Jewel, self-consistent", "#FFB547", "o", "-", [(s, P(x, js)(s))], js),
    ("Fermi-Dirac", "#FF8FA3", "D", "-.", [(s, fd(s))], c("fermi_dirac"))):
    for p, q in lines: a.plot(p, q, color=col, lw=2.6, ls=st)
    a.plot(x, y, mk, color=col, ms=9, mec=BG, mew=1.2, label=name, zorder=4)
a.text(-.9, 2.0, "The minimal rule jumps down\nsomewhere between −1 and 0", color="#7FE0B0", fontsize=12.5, va="center", bbox=dict(fc=BG, ec="none", pad=3))
a.set(xlim=(-2.12, 4.12), ylim=(0, 2.15), xlabel="Energy above the chemical potential, in units of temperature:  x = (E − μ) / kT", ylabel="Average number in each state, n")
a.xaxis.label.set_size(13.5); a.yaxis.label.set_size(13.5)
h, l = a.get_legend_handles_labels()
h = [Line2D([], [], color=k.get_color(), marker=k.get_marker(), ms=9, lw=2.6, ls=z, mec=BG) for k, z in zip(h, ("-", "--", "-", "-."))]
f.legend(h, l, loc="center left", bbox_to_anchor=(.012, .853), ncol=4, frameon=False, fontsize=12.5, handlelength=2.8, columnspacing=2.2)
f.text(.022, .957, "Four ways of counting particles", fontsize=25, weight="bold", va="center")
f.text(.022, .903, "At high energy all four agree. At low energy the two Jewel rules fill a state differently from Haldane-Wu.", fontsize=14.5, color=MU, va="center")
f.text(.022, .034, "John Kyle Gregory. Computed at seven energies (points), g = 1/2 and λ = 1 for both Jewel rules. No data are shown. JWL-LIT studies.", fontsize=11.5, color=MU, va="center")
# Shows: Four ways of counting particles: line plot, energy across, occupation up, four rules. At x = 0 they give 0.89 (Haldane-Wu), 0.77 (Jewel minimal), 0.74 (Jewel self-consistent) and 0.50 (Fermi-Dirac).
# Methods:
# 1. Points are the shared screening table of the JWL-LIT studies, at seven energies.
# 2. Haldane-Wu and Fermi-Dirac curves use their closed forms, checked against the table.
# 3. The Jewel curves are smooth lines through the points; nothing is drawn across the jump of the minimal rule.
f.savefig(sys.argv[1], dpi=200); plt.close(f)
