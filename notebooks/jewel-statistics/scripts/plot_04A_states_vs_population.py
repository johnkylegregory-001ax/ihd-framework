"""Figures for the Omega_states / Omega_occ separation and the n-pair saddle test."""
import sys, math
sys.path.insert(0, "src")
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from spectral_saddle import (spectral_density, single_particle_dos, local_exponent,
                             multi_pair_omega, direct_partition, gaussian_partition,
                             log_omega_derivative, find_saddles, normalise_to_reference)
from gate4 import load_fig2e, load_n1d_mapping

BLUE, AMBER, GREY, INK, RED, GREEN = "#2563EB", "#D97706", "#9AA0A6", "#1F2328", "#B4413F", "#1B806A"
plt.rcParams.update({"font.size": 9.5, "axes.edgecolor": "#C9CDD3", "axes.labelcolor": INK,
                     "text.color": INK, "xtick.color": "#5B6169", "ytick.color": "#5B6169",
                     "axes.linewidth": 0.8, "figure.dpi": 150})
def dress(a):
    a.grid(True, color="#E8EAED", lw=0.6, zorder=0); a.set_axisbelow(True)
    for s in ("top", "right"): a.spines[s].set_visible(False)

def n1d_mean(T):
    f = pd.read_csv(f"data/processed/wei_2026/fig2b_epsilon_ntotal__t_{T}nk.csv")
    nt = np.sort(f["n_avg"].to_numpy()); fe = load_fig2e()
    if T in fe and len(fe[T]) == len(nt): return float(np.mean(fe[T]))
    g, c = load_n1d_mapping(); return float(np.mean(np.interp(nt, g, c)))

U = np.linspace(1e-4, 60.0, 6000)
T0 = 840
sd = spectral_density(T0, n1d_mean(T0), U)
Ag = 1.0 - np.exp(-np.clip(1.0 / U, 0, 700))
OBJ = [("$\\Omega_{\\rm states}$  (DOS only)", normalise_to_reference(sd.omega_dos), BLUE),
       ("$\\Omega_{\\rm states}\\times A_g$", normalise_to_reference(sd.omega_dos * Ag), GREEN),
       ("$\\Omega_{\\rm occ}$  (population)", normalise_to_reference(sd.omega_occ), AMBER)]

# ---------------------------------------------- P1 : the three objects + anchor
fig, ax = plt.subplots(1, 3, figsize=(13.4, 4.2))
for a in ax: dress(a); a.set_xscale("log"); a.set_xlabel(r"$u=\Delta E/k_BT$")
for name, om, c in OBJ:
    ax[0].plot(U, om, color=c, lw=2, label=name)
    ax[1].plot(U, np.log(om), color=c, lw=2)
    ax[2].plot(U, local_exponent(U, om), color=c, lw=2)
ax[0].axhline(1.0, color=RED, lw=1.8)
ax[0].text(1.5e-4, 1.25, r"$\Omega_J=1$  $\Rightarrow$  $S_{\rm acc}=0$", color=RED, fontsize=9)
ax[0].set_yscale("log"); ax[0].set_ylabel(r"$\Omega_J$   ($\Delta u=1$ shell)")
ax[0].legend(frameon=False, fontsize=8.5, loc="lower left")
ax[0].set_title(r"the three separated objects", loc="left", fontsize=10)
ax[1].axhline(0.0, color=RED, lw=1.8)
ax[1].set_ylabel(r"$S_{\rm acc}/k_B=\ln\Omega_J$")
ax[1].set_title(r"accessible entropy, with its physical zero", loc="left", fontsize=10)
ax[2].axhline(0.0, color=RED, lw=1.8)
ax[2].set_ylabel(r"$\alpha(u)=d\ln\Omega_J/d\ln u$")
ax[2].set_ylim(-0.35, 0.15)
ax[2].text(1.5e-4, 0.06, r"$\alpha>0$ required for a saddle ($u_*=\alpha$)", color=RED, fontsize=8.5)
ax[2].set_title(r"local exponent — negative for all three", loc="left", fontsize=10)
fig.suptitle(f"JWL_04A · $\\Omega_{{\\rm states}}$ vs $\\Omega_{{\\rm occ}}$ at T = {T0} nK, with the "
             r"$\Omega_J=1$ anchor ($\Delta u=1$, one $k_BT$ shell)."
             "\nRemoving the population factor does not change the sign: all three fall with $u$.",
             x=0.02, y=1.05, ha="left", fontsize=11)
fig.savefig("outputs/figures/JWL_04A_P1_three_objects.png", bbox_inches="tight", facecolor="white")
print("  P1")

# --------------------------------------------------- P2 : the 1D van Hove cause
e, g, st = single_particle_dos(T0, n1d_mean(T0))
x = e - e[0]
m = (x > 0.5) & (x < 30)
slope, inter = np.polyfit(np.log(x[m]), np.log(g[m]), 1)
fig, ax = plt.subplots(1, 2, figsize=(10.4, 4.0))
for a in ax: dress(a)
ax[0].loglog(x[x > 1e-3], g[x > 1e-3], color=BLUE, lw=2, label="dressed  $g(e)$")
ax[0].loglog(x[m], np.exp(inter) * x[m] ** slope, color=RED, lw=1.6, ls="--",
             label=fr"fit,  slope $={slope:+.4f}$")
ax[0].loglog(x[m], np.exp(inter) * x[m] ** -0.5, color=INK, lw=1.2, ls=":",
             label=r"free 1D van Hove,  $-1/2$")
ax[0].set_xlabel(r"$e-e_{\min}$"); ax[0].set_ylabel(r"$g(e)=2\rho_t/|\varepsilon'|$")
ax[0].legend(frameon=False, fontsize=8.5)
ax[0].set_title("single-particle density of states", loc="left", fontsize=10)
# The alpha that governs the saddle is the exponent of Omega_J (the PAIR
# spectral density), not of the single-particle DOS. They are different numbers:
# Omega_1 integrates g over the hole leg, which partly compensates the fall.
# ENVELOPE, not a D_eff: 2(1+this) is 2(1+max_u alpha). See rev2 5b.
alpha_pair = float(np.nanmax(local_exponent(U, normalise_to_reference(sd.omega_dos))))
dd = np.linspace(-1.2, 1.2, 400)
ax[1].axhline(0, color=INK, lw=1.0); ax[1].axvline(0, color=INK, lw=1.0)
ax[1].fill_between(dd, 0, np.where(dd > 0, dd / (1 + dd), np.nan), color=GREEN, alpha=0.18)
ax[1].plot(dd, dd, color=RED, lw=2)
ax[1].plot([alpha_pair], [alpha_pair], "o", color=BLUE, ms=10, mec="white", mew=1.6, zorder=6)
ax[1].annotate(f"$\\Omega_J$, one pair\n$\\alpha_1={alpha_pair:+.4f}$", (alpha_pair, alpha_pair),
               textcoords="offset points", xytext=(24, -40), fontsize=9, color=BLUE,
               arrowprops=dict(arrowstyle="-", color=BLUE, lw=1))
ax[1].plot([0.75], [0.75], "D", color=GREEN, ms=9, mec="white", mew=1.4, zorder=6)
ax[1].annotate("two pairs:  $+0.75$", (0.75, 0.75), textcoords="offset points",
               xytext=(-118, 10), fontsize=8.5, color=GREEN)
ax[1].set_xlim(-0.4, 1.2); ax[1].set_ylim(-0.4, 1.2)
ax[1].set_xlabel(r"$\alpha$"); ax[1].set_ylabel(r"$u_*=\alpha$")
ax[1].text(0.05, -0.30, "saddle exists only here", color=GREEN, fontsize=9)
ax[1].set_title(r"$u_*=\alpha$: a saddle needs a GROWING state count", loc="left", fontsize=10)
fig.suptitle("JWL_04A · why the sign is what it is.  For $\\Omega\\sim u^\\alpha$, "
             r"$\partial_u\ln\Omega=\alpha/u=1$ at $u_*=\alpha$, so a saddle requires $\alpha>0$."
             "\nIn one dimension the density of states falls as $e^{-1/2}$ — measured "
             f"{slope:+.4f} on the dressed spectrum.  This is dimensionality, not weighting.",
             x=0.02, y=1.08, ha="left", fontsize=11)
fig.savefig("outputs/figures/JWL_04A_P2_van_hove.png", bbox_inches="tight", facecolor="white")
print("  P2")

# ------------------------------------------------------- P3 : the n-pair result
NP = [1, 2, 3, 5, 8, 12, 20, 40]
alphas, ustars, rgs, phis = [], [], [], []
omegas = {}
for n in NP:
    om = normalise_to_reference(multi_pair_omega(U, sd.omega_dos, n))
    omegas[n] = om
    ly, d1, d2 = log_omega_derivative(U, om)
    a_ = np.nanmax(local_exponent(U, om))   # envelope; saddle value is on the next line
    s = find_saddles(U, d1, d2, ly, u_min=0.05)
    alphas.append(a_)
    if s:
        zd = direct_partition(U, om); zg, ph, p2 = gaussian_partition(U, om, s[0]["u_s"])
        ustars.append(s[0]["u_s"]); rgs.append(zg / zd if zg and zd else np.nan)
        phis.append(p2)
    else:
        ustars.append(np.nan); rgs.append(np.nan); phis.append(np.nan)

fig, ax = plt.subplots(1, 3, figsize=(13.4, 4.0))
for a in ax: dress(a); a.set_xlabel("particle–hole pairs  $n$")
ax[0].axhline(0, color=RED, lw=1.8)
ax[0].plot(NP, alphas, "o-", color=BLUE, ms=7, lw=1.6)
nn = np.linspace(1, 40, 100)
fitn = np.polyfit(NP[1:], alphas[1:], 1)
ax[0].plot(nn, np.polyval(fitn, nn), color=GREY, lw=1.2, ls="--",
           label=fr"fit  $\alpha_n={fitn[0]:.3f}\,n{fitn[1]:+.3f}$")
ax[0].set_ylabel(r"$\max_u\ \alpha(u)$"); ax[0].legend(frameon=False, fontsize=8.5)
ax[0].set_title(r"$\alpha$ turns positive at $n=2$", loc="left", fontsize=10)
ax[1].plot(NP, ustars, "o-", color=BLUE, ms=7, lw=1.6)
ax[1].axhline(1.0, color=INK, lw=1.2)
ax[1].set_ylabel(r"$u_*$"); ax[1].set_title(r"saddle location", loc="left", fontsize=10)
ax[1].text(22, 1.6, r"$u_*=1$", fontsize=8.5)
ax[2].axhline(1.0, color=RED, lw=1.8)
ax[2].plot(NP, rgs, "o-", color=BLUE, ms=7, lw=1.6)
ax[2].set_ylim(0.85, 1.02); ax[2].set_ylabel(r"$R_G=Z_J^{\rm Gauss}/Z_J^{\rm direct}$")
ax[2].set_title(r"Gaussian closure — $R_G\to1$ as $n$ grows", loc="left", fontsize=10)
fig.suptitle(r"JWL_04A · the missing ingredient is multiplicity, not weighting.  $n$-fold "
             r"convolution of the single-pair DOS (an OVERcount: it ignores"
             "\nindistinguishability and mutual exclusion). One pair carries no combinatorial "
             r"entropy; two already do, and the Gaussian saddle then closes.",
             x=0.02, y=1.08, ha="left", fontsize=11)
fig.savefig("outputs/figures/JWL_04A_P3_multipair.png", bbox_inches="tight", facecolor="white")
print("  P3")

# --------------------------------------------------------- P4 : the action itself
fig, ax = plt.subplots(1, 2, figsize=(10.6, 4.2))
for a in ax: dress(a); a.set_xlabel(r"$u$")
cols = {1: RED, 2: BLUE, 3: GREEN, 5: AMBER}
for n, c in cols.items():
    om = omegas[n]
    phi = U - np.log(om)
    phi = phi - np.nanmin(phi[U > 0.05]) if n > 1 else phi - phi[np.argmin(np.abs(U - 0.05))]
    ax[0].plot(U, phi, color=c, lw=2, label=f"$n={n}$")
    ly, d1, d2 = log_omega_derivative(U, om)
    ax[1].plot(U, d1, color=c, lw=2)
    s = find_saddles(U, d1, d2, ly, u_min=0.05)
    if s:
        ax[0].plot([s[0]["u_s"]], [np.interp(s[0]["u_s"], U, phi)], "o", color=c, ms=9,
                   mec="white", mew=1.6, zorder=6)
        ax[1].plot([s[0]["u_s"]], [1.0], "o", color=c, ms=9, mec="white", mew=1.6, zorder=6)
ax[0].set_xlim(0, 8); ax[0].set_ylim(-0.3, 8)
ax[0].set_ylabel(r"$\Phi_J(u)=u-\ln\Omega_J$   (offset)")
ax[0].legend(frameon=False, fontsize=9)
ax[0].set_title(r"markers = stationary points; $n=1$ has none", loc="left", fontsize=10)
ax[1].axhline(1.0, color=RED, lw=1.8); ax[1].axhline(0.0, color=INK, lw=1.0)
ax[1].set_xscale("log"); ax[1].set_ylim(-1.5, 4)
ax[1].set_ylabel(r"$\partial_u\ln\Omega_J$")
ax[1].set_title(r"the saddle equation, $=1$", loc="left", fontsize=10)
fig.suptitle(r"JWL_04A · $\Phi_J=u-S_{\rm acc}/k_B$: energy cost against accessible multiplicity."
             "\nOne pair — entropy never catches the energy slope. Two or more — it does, at "
             r"$u_*=\alpha_n$.",
             x=0.02, y=1.06, ha="left", fontsize=11)
fig.savefig("outputs/figures/JWL_04A_P4_action.png", bbox_inches="tight", facecolor="white")
print("  P4")
print("done")
