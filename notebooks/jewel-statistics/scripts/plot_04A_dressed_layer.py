"""Figures for JWL_04A. Reads nothing sealed; recomputes from src/dressed_accessibility.py."""
import sys, math
sys.path.insert(0, "src")
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

from dressed_accessibility import (build_yang_yang_state, solve_dressed_spectrum,
                                   construct_particle_hole_cloud, bounded_accessibility,
                                   action_curve, action_derivative)
from lieb_liniger import UniformThermodynamics, ENERGY_SCALE_NK
from gate4 import PRIMARY_DOMAIN, load_fig2e, load_n1d_mapping

BLUE, AMBER, GREY, INK = "#2563EB", "#D97706", "#9AA0A6", "#1F2328"
plt.rcParams.update({"font.size": 9.5, "axes.edgecolor": "#C9CDD3", "axes.labelcolor": INK,
                     "text.color": INK, "xtick.color": "#5B6169", "ytick.color": "#5B6169",
                     "axes.linewidth": 0.8, "figure.dpi": 155})
def dress(a):
    a.grid(True, color="#E8EAED", lw=0.6, zorder=0); a.set_axisbelow(True)
    for s in ("top", "right"): a.spines[s].set_visible(False)

def n1d_mean(T):
    f = pd.read_csv(f"data/processed/wei_2026/fig2b_epsilon_ntotal__t_{T}nk.csv")
    nt = np.sort(f["n_avg"].to_numpy()); fe = load_fig2e()
    if T in fe and len(fe[T]) == len(nt): return float(np.mean(fe[T]))
    g, c = load_n1d_mapping(); return float(np.mean(np.interp(nt, g, c)))

print("building states ...")
states, specs = {}, {}
for T in PRIMARY_DOMAIN:
    st = build_yang_yang_state(T, n1d_mean(T))
    states[T] = st
    specs[T] = solve_dressed_spectrum(st, UniformThermodynamics(st.T_reduced, mu_max=3.0, mu_points=110))
cmap = plt.get_cmap("viridis")
norm_T = {T: i / (len(PRIMARY_DOMAIN) - 1) for i, T in enumerate(PRIMARY_DOMAIN)}

# ---------------------------------------------------- FIG 1: dressed spectrum
fig, ax = plt.subplots(2, 2, figsize=(9.4, 7.0)); ax = ax.ravel()
for a in ax: dress(a)
for T in PRIMARY_DOMAIN:
    st, sp = states[T], specs[T]
    c = cmap(norm_T[T]); k = st.k
    m = np.abs(k) <= 6
    ax[0].plot(k[m], st.epsilon[m], color=c, lw=1.6)
    ax[1].plot(k[m], st.theta[m], color=c, lw=1.6)
    ax[2].plot(k[m], st.rho_t[m] * 2 * math.pi, color=c, lw=1.6)
    ax[3].plot(k[m], sp.p_dr[m], color=c, lw=1.6)
ax[3].plot(k[m], k[m], color=INK, lw=1.0, ls="--", label="undressed,  $p = k$")
ax[3].legend(frameon=False, loc="upper left", fontsize=8.5)

ax[0].axhline(0, color=AMBER, lw=1.4)
ax[0].set_ylabel(r"$\varepsilon(k)$"); ax[0].set_ylim(-0.5, 8)
ax[0].set_title("dressed energy — never crosses zero", loc="left", fontsize=10)
ax[0].text(-5.7, -0.42, r"$\varepsilon = 0$ — never crossed: no Fermi point at any $T$",
           color=AMBER, fontsize=8.5, va="bottom")
ax[1].set_ylabel(r"$\vartheta(k) = [1+e^{\varepsilon/T}]^{-1}$")
ax[1].set_title("filling — always below ½", loc="left", fontsize=10)
ax[1].axhline(0.5, color=GREY, lw=1.0, ls=":")
ax[2].set_ylabel(r"$R(k) = 2\pi\rho_t(k)$"); ax[2].set_xlabel("rapidity  $k$   $[c]$")
ax[2].set_title("dressed state density", loc="left", fontsize=10)
ax[2].axhline(1.0, color=GREY, lw=1.0, ls=":")
ax[2].text(-5.7, 1.03, "free value  $R=1$", color=GREY, fontsize=8)
ax[3].set_ylabel(r"$p_{\rm dr}(k)$"); ax[3].set_xlabel("rapidity  $k$   $[c]$")
ax[3].set_title("dressed momentum", loc="left", fontsize=10)
sm = plt.cm.ScalarMappable(cmap=cmap); sm.set_array([])
cb = fig.colorbar(sm, ax=ax.tolist(), fraction=0.022, pad=0.02)
cb.set_ticks([norm_T[T] for T in PRIMARY_DOMAIN]); cb.set_ticklabels([str(T) for T in PRIMARY_DOMAIN])
cb.set_label("T (nK)", fontsize=9); cb.ax.tick_params(labelsize=8)
fig.suptitle("JWL_04A · dressed particle-hole layer, ${}^{6}$Li$_2$ Lieb–Liniger  (reduced units, "
             r"$\hbar=1$, $2m=1$)", x=0.02, ha="left", fontsize=11.5)
fig.savefig("outputs/figures/JWL_04A_dressed_spectrum.png", bbox_inches="tight", facecolor="white")
print("  fig 1")

# ------------------------------------------------- FIG 2: excitation continuum
# Monte-Carlo sampled rather than lattice-sampled: (k_h,k_p) -> (q,u) is a
# nonlinear map, so a regular lattice aliases into moire in the (q,u) histogram.
# The underlying object is a continuum; random sampling estimates it without
# imprinting the source grid.
rng = np.random.default_rng(4)
fig, ax = plt.subplots(1, 2, figsize=(9.8, 4.6), sharey=True, sharex=True)
for a_, T in zip(ax, (260, 3911)):
    dress(a_)
    st, sp = states[T], specs[T]
    reach = st.k.max()
    kh = rng.uniform(-reach, reach, 1_200_000)
    kp = rng.uniform(-reach, reach, 1_200_000)
    e_h, e_p = np.interp(kh, st.k, st.epsilon), np.interp(kp, st.k, st.epsilon)
    t_h, t_p = np.interp(kh, st.k, st.theta), np.interp(kp, st.k, st.theta)
    r_h, r_p = np.interp(kh, st.k, st.rho_t), np.interp(kp, st.k, st.rho_t)
    q = np.interp(kp, st.k, sp.p_dr) - np.interp(kh, st.k, sp.p_dr)
    dE = e_p - e_h
    w = t_h * (1.0 - t_p) * r_h * r_p
    ok = (dE > 0) & (w > 0)
    u = dE[ok] * ENERGY_SCALE_NK / T
    H, xe, ye = np.histogram2d(q[ok], u, bins=(110, 90), range=((-8, 8), (0, 8)),
                               weights=w[ok])
    H = np.ma.masked_where(H <= 0, H)
    vmax = H.max()
    im = a_.pcolormesh(xe, ye, H.T, cmap="magma_r", shading="auto",
                       norm=LogNorm(vmin=vmax * 1e-5, vmax=vmax))
    a_.axhline(1.0, color="#2563EB", lw=1.8, zorder=5)
    a_.set_xlabel(r"dressed momentum transfer  $q = \Delta p_{\rm dr}$   $[c]$")
    a_.set_title(f"T = {T} nK", loc="left", fontsize=10)
    fig.colorbar(im, ax=a_, fraction=0.046, pad=0.03,
                 label=r"$\vartheta(k_h)\,[1-\vartheta(k_p)]\,\rho_t\rho_t$")
ax[0].set_ylabel(r"$u = \Delta E\,/\,k_BT$")
ax[0].text(-7.6, 1.15, r"$u = 1$  ($\eta = 0$)", color="#2563EB", fontsize=8.5)
fig.suptitle("JWL_04A · dressed particle-hole continuum, weighted by occupation and dressed state "
             "density.\nBelow the blue line is thermally accessible. Colour spans five decades; "
             "no roton minimum exists in this model.",
             x=0.02, y=1.08, ha="left", fontsize=11)
fig.savefig("outputs/figures/JWL_04A_particle_hole_cloud.png", bbox_inches="tight", facecolor="white")
print("  fig 2")

# ---------------------------------------------------- FIG 3: action landscape
u = np.geomspace(1e-2, 50, 900)
fig, ax = plt.subplots(1, 2, figsize=(9.4, 3.9))
for a in ax: dress(a); a.set_xscale("log"); a.set_xlabel(r"$u = \beta\,\Delta E$")
ax[0].plot(u, action_curve(u), color=BLUE, lw=2)
ax[0].set_ylabel(r"$S(u) = u - \ln(1-e^{-1/u})$")
ax[0].set_title("the action collapses to one variable", loc="left", fontsize=10)
ax[0].set_ylim(0, 12)
d = action_derivative(u)
ax[1].axhline(0, color=AMBER, lw=1.6)
ax[1].plot(u, d, color=BLUE, lw=2)
umin = u[int(np.argmin(d))]
ax[1].plot([umin], [d.min()], "o", color=AMBER, ms=8, mec="white", mew=1.4, zorder=5)
ax[1].annotate(f"minimum {d.min():.3f}\nat u = {umin:.3f}", (umin, d.min()),
               textcoords="offset points", xytext=(14, 26), fontsize=9, color=AMBER,
               arrowprops=dict(arrowstyle="-", color=AMBER, lw=1))
ax[1].set_ylabel(r"$dS/du = 1 - u^{-2}/(e^{1/u}-1)$")
ax[1].set_title(r"never reaches zero $\Rightarrow$ no interior saddle", loc="left", fontsize=10)
ax[1].set_ylim(-0.15, 1.1)
fig.suptitle(r"JWL_04A · action landscape for $A_g = 1-e^{-D}$,  $D = k_BT/\Delta E$",
             x=0.02, ha="left", fontsize=11.5)
fig.savefig("outputs/figures/JWL_04A_action_landscape.png", bbox_inches="tight", facecolor="white")
print("  fig 3")

# ------------------------------------------------------ FIG 4: sweep summary
tab = pd.read_csv("outputs/tables/JWL_04A_accessibility_summary.csv")
fig, ax = plt.subplots(1, 3, figsize=(11.2, 3.6))
for a in ax: dress(a); a.set_xscale("log"); a.set_xlabel("T (nK)")
flag = tab["role"].str.startswith("A")
for a, col, lab in zip(ax, ("P_fraction", "f_acc", "K_secant"),
                       (r"$P_J^{\rm kin}/P_0^{\rm kin}$", r"$f_{\rm acc}=Z_J/Z_0$",
                        r"$K_{\rm secant}$")):
    a.plot(tab["T_nK"], tab[col], color=BLUE, lw=1.4, zorder=2)
    a.scatter(tab["T_nK"][~flag], tab[col][~flag], s=48, color=BLUE, ec="white", lw=1.4, zorder=5)
    a.scatter(tab["T_nK"][flag], tab[col][flag], s=80, color=AMBER, ec="white", lw=1.4,
              marker="D", zorder=6)
    a.set_ylabel(lab)
    a.set_xticks(list(tab["T_nK"])); a.set_xticklabels([str(t) for t in tab["T_nK"]],
                                                       rotation=45, fontsize=7.5)
    a.minorticks_off()
ax[2].axhline(1.0, color=INK, lw=1.2)
ax[0].set_title("kinematic accessible fraction", loc="left", fontsize=10)
ax[1].set_title("Boltzmann-weighted (WAPSI candidate)", loc="left", fontsize=10)
ax[2].set_title("Gate-4 marker, for comparison only", loc="left", fontsize=10)
ax[2].text(250, 1.012, "MB bound", fontsize=8, color=INK)
fig.suptitle("JWL_04A · sweep summary.  Diamonds are the two Gate-4 anomaly temperatures "
             "(260, 525 nK).", x=0.02, ha="left", fontsize=11.5)
fig.savefig("outputs/figures/JWL_04A_sweep_summary.png", bbox_inches="tight", facecolor="white")
print("  fig 4")
print("done")
