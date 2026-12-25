"""D_perp = kB T / hbar omega_perp across the Gate 4 primary domain.

Three stacked panels, one shared log-T axis. No dual axes anywhere.
Writes outputs/figures/JWL_06_transverse_degeneracy.png and a CSV of the
plotted values so the figure is auditable.
"""
import sys, math, csv
sys.path.insert(0, "src")
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from wei_replication import HBAR, K_B, TRANSVERSE_FREQUENCY_HZ, AXIAL_FREQUENCY_HZ
from gate4 import PRIMARY_DOMAIN

E_PERP_NK = HBAR * 2 * math.pi * TRANSVERSE_FREQUENCY_HZ / K_B * 1e9   # 333.55 nK
E_Z_NK    = HBAR * 2 * math.pi * AXIAL_FREQUENCY_HZ      / K_B * 1e9   #  10.22 nK

# K_secant from the executed JWL_04 run (outputs/fits/JWL_04_blind_fit.json chain)
K_SECANT = {260: 1.1261, 525: 1.1720, 840: 0.9966, 1330: 0.8474,
            1680: 0.9557, 2607: 0.9776, 3102: 0.9701, 3911: 0.8694}

T  = np.array(PRIMARY_DOMAIN, float)
D  = T / E_PERP_NK
G  = 1.0 - np.exp(-D)
K  = np.array([K_SECANT[t] for t in PRIMARY_DOMAIN])
Tc = np.geomspace(200, 4500, 400)          # continuous curve
Dc = Tc / E_PERP_NK
Gc = 1.0 - np.exp(-Dc)

BLUE, AMBER, GREY, INK = "#2563EB", "#D97706", "#9AA0A6", "#1F2328"
FLAG = np.array([t in (260, 525) for t in PRIMARY_DOMAIN])
T_STAR = E_PERP_NK                          # where D_perp = 1

plt.rcParams.update({"font.size": 10, "axes.edgecolor": "#C9CDD3",
                     "axes.labelcolor": INK, "text.color": INK,
                     "xtick.color": "#5B6169", "ytick.color": "#5B6169",
                     "axes.linewidth": 0.8, "figure.dpi": 160})

fig, ax = plt.subplots(3, 1, figsize=(7.2, 9.0), sharex=True,
                       gridspec_kw={"hspace": 0.16})

def dress(a):
    a.grid(True, which="both", color="#E8EAED", lw=0.7, zorder=0)
    a.set_axisbelow(True)
    for s in ("top", "right"):
        a.spines[s].set_visible(False)
    a.axvline(T_STAR, color=GREY, lw=1.2, ls=(0, (5, 3)), zorder=1)

# ---- A ------------------------------------------------------------------
a = ax[0]; dress(a)
a.plot(Tc, Dc, color=BLUE, lw=2, zorder=3)
a.scatter(T[~FLAG], D[~FLAG], s=54, color=BLUE, ec="white", lw=1.6, zorder=5)
a.scatter(T[FLAG],  D[FLAG],  s=96, color=AMBER, ec="white", lw=1.6, zorder=6,
          marker="D")
a.axhline(1.0, color=GREY, lw=1.0, ls=":", zorder=1)
a.axhline(0.5, color=GREY, lw=1.0, ls=(0, (1, 3)), zorder=1)
a.text(4300, 0.50, r"$k_BT = E_{\rm zp}^{(1)}$" "\n" r"($D_\perp = 1/2$)",
       color=GREY, fontsize=8, va="center", ha="left")
a.set_yscale("log")
a.set_ylabel(r"$D_\perp = k_BT/\hbar\omega_\perp = k_BT/E_{\rm zp}^{(xy)}$")
a.set_title(r"Transverse accessibility across the Gate 4 primary domain"
            "\n" r"level spacing $\hbar\omega_\perp/k_B = E_{\rm zp}^{(xy)}/k_B = 333.55$ nK"
            "\n" r"one radial dof: $E_{\rm zp}^{(1)}/k_B = 166.78$ nK, where $k_BT/E_{\rm zp}^{(1)} = 2D_\perp$",
            loc="left", fontsize=10.5, pad=10)
a.text(T_STAR * 1.10, 1.02, r"$D_\perp = 1$,  333.6 nK", color=GREY,
       fontsize=8.5, va="bottom", ha="left")
for t, d in zip(T, D):
    a.annotate(f"{d:.2f}", (t, d), textcoords="offset points", xytext=(0, 9),
               ha="center", fontsize=8, color="#5B6169")

# ---- B ------------------------------------------------------------------
b = ax[1]; dress(b)
b.plot(Tc, Gc, color=BLUE, lw=2, zorder=3)
b.scatter(T[~FLAG], G[~FLAG], s=54, color=BLUE, ec="white", lw=1.6, zorder=5,
          label="inside the bound")
b.scatter(T[FLAG],  G[FLAG],  s=96, color=AMBER, ec="white", lw=1.6, zorder=6,
          marker="D", label=r"$K_{\rm secant} > 1$")
b.axhline(1.0, color=GREY, lw=1.0, ls=":", zorder=1)
b.set_ylim(0.40, 1.06)
b.set_ylabel(r"$g_\perp = 1 - e^{-D_\perp}$")
b.legend(frameon=False, loc="center right", fontsize=9,
         bbox_to_anchor=(1.0, 0.42))
for t, g in zip(T, G):
    if t > 1680:                     # 0.9996 / 0.9999 / 1.0000 -- collide, and say nothing new
        continue
    b.annotate(f"{g:.3f}", (t, g), textcoords="offset points", xytext=(0, -16),
               ha="center", fontsize=8, color="#5B6169")
b.annotate(r"saturated:  $g_\perp > 0.999$", (2900, 0.965), fontsize=8.5,
           color="#5B6169", ha="center")

# ---- C ------------------------------------------------------------------
c = ax[2]; dress(c)
c.axhline(1.0, color=INK, lw=1.3, zorder=2)
c.scatter(T[~FLAG], K[~FLAG], s=54, color=BLUE, ec="white", lw=1.6, zorder=5)
c.scatter(T[FLAG],  K[FLAG],  s=96, color=AMBER, ec="white", lw=1.6, zorder=6,
          marker="D")
c.set_ylabel(r"$K_{\rm secant} = 2aE_r/k_BT$")
c.set_xlabel("temperature  T  (nK)")
c.set_xscale("log")
c.set_xticks(list(PRIMARY_DOMAIN))
c.set_xticklabels([str(t) for t in PRIMARY_DOMAIN], fontsize=8.5, rotation=45)
c.minorticks_off()
c.text(215, 1.012, r"Maxwell–Boltzmann bound  $K=1$", fontsize=8.5, color=INK)
c.set_ylim(0.80, 1.24)

fig.savefig("outputs/figures/JWL_06_transverse_degeneracy.png",
            bbox_inches="tight", facecolor="white")

with open("outputs/figures/JWL_06_transverse_degeneracy.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["T_nK", "D_perp", "g_perp", "K_secant", "K_exceeds_1"])
    for t, d, g, k in zip(PRIMARY_DOMAIN, D, G, K):
        w.writerow([t, round(d, 4), round(g, 5), k, bool(k > 1)])

print(f"hbar*w_perp/kB = {E_PERP_NK:.2f} nK    hbar*w_z/kB = {E_Z_NK:.3f} nK")
print(f"{'T':>6} {'D_perp':>8} {'g_perp':>8} {'K_sec':>7}")
for t, d, g, k in zip(PRIMARY_DOMAIN, D, G, K):
    print(f"{t:>6} {d:>8.3f} {g:>8.4f} {k:>7.4f}")
print("\nwrote outputs/figures/JWL_06_transverse_degeneracy.{png,csv}")
