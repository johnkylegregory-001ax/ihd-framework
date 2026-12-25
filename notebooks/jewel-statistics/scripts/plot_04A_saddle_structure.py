"""JWL_04A pass 2 figures: the spectral-density saddle programme, items 1-12."""
import sys, json
sys.path.insert(0, "src")
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from spectral_saddle import canonical_weights, log_omega_derivative

BLUE, AMBER, GREY, INK, RED = "#2563EB", "#D97706", "#9AA0A6", "#1F2328", "#B4413F"
plt.rcParams.update({"font.size": 9.5, "axes.edgecolor": "#C9CDD3", "axes.labelcolor": INK,
                     "text.color": INK, "xtick.color": "#5B6169", "ytick.color": "#5B6169",
                     "axes.linewidth": 0.8, "figure.dpi": 150})
def dress(a):
    a.grid(True, color="#E8EAED", lw=0.6, zorder=0); a.set_axisbelow(True)
    for s in ("top", "right"): a.spines[s].set_visible(False)

d = np.load("outputs/tables/JWL_04A_spectral_cache.npz")
u, T, OCC, DOS = d["u"], d["T"], d["omega_occ"], d["omega_dos"]
sweep = pd.read_csv("outputs/tables/JWL_04A_saddle_sweep.csv")
SHOW = [260, 525, 840, 1330, 1680, 3911]
ANOM, MARK = (260, 525), 840
cmap = plt.get_cmap("viridis")
cn = {t: (np.log10(t) - np.log10(T.min())) / (np.log10(T.max()) - np.log10(T.min())) for t in T}
idx = {int(t): i for i, t in enumerate(T)}

def anchors(a, ylo=None):
    for t in ANOM: a.axvline(t, color=AMBER, lw=1.1, ls="--", zorder=1)
    a.axvline(MARK, color=GREY, lw=1.1, ls=":", zorder=1)

# ============================================================ F1 : Omega_J
fig, ax = plt.subplots(1, 2, figsize=(11.4, 4.3))
dress(ax[0])
for i, t in enumerate(T):
    ax[0].plot(u, OCC[i], color=cmap(cn[t]), lw=1.0 if t not in SHOW else 2.0,
               alpha=0.55 if t not in SHOW else 1.0)
ax[0].set_xscale("log"); ax[0].set_yscale("log")
ax[0].set_xlabel(r"$u = \Delta E/k_BT$"); ax[0].set_ylabel(r"$\Omega_J(u;T)$")
ax[0].axvline(1.0, color=INK, lw=1.2)
ax[0].set_title(r"excitation spectral density, availability-weighted", loc="left", fontsize=10)
ax[0].text(1.08, OCC.max() * 0.5, "u = 1", fontsize=8.5)
im = ax[1].pcolormesh(u, T, np.where(OCC > 0, OCC, np.nan), cmap="magma_r",
                      norm=LogNorm(vmin=OCC[OCC > 0].min(), vmax=OCC.max()), shading="auto")
ax[1].set_xscale("log"); ax[1].set_yscale("log")
ax[1].axvline(1.0, color="white", lw=1.4)
ax[1].set_xlabel(r"$u$"); ax[1].set_ylabel("T (nK)")
ax[1].set_yticks(SHOW); ax[1].set_yticklabels([str(s) for s in SHOW]); ax[1].minorticks_off()
fig.colorbar(im, ax=ax[1], fraction=0.046, pad=0.03, label=r"$\Omega_J$")
ax[1].set_title(r"$T$–$u$ heatmap, 33 temperatures", loc="left", fontsize=10)
sm = plt.cm.ScalarMappable(cmap=cmap); sm.set_array([])
cb = fig.colorbar(sm, ax=ax[0], fraction=0.046, pad=0.03)
cb.set_ticks([cn[t] for t in SHOW]); cb.set_ticklabels([str(s) for s in SHOW])
cb.set_label("T (nK)")
fig.suptitle(r"JWL_04A · item 1 — $\Omega_J(u;T)=\iint\mu_J\,\delta[u-\beta\Delta E]$,  "
             r"$\mu_J=\vartheta_h(1-\vartheta_p)\rho_t\rho_t$."
             "\n" r"$\Omega_J$ falls monotonically in $u$ at every temperature.",
             x=0.02, y=1.06, ha="left", fontsize=11)
fig.savefig("outputs/figures/JWL_04A_S1_omega.png", bbox_inches="tight", facecolor="white")
print("  F1")

# ================================================ F2 : P_J, u*, S_acc, Phi_J
fig, ax = plt.subplots(2, 2, figsize=(11.4, 7.6)); ax = ax.ravel()
for a in ax: dress(a)
for t in SHOW:
    i = idx[t]; P, _ = canonical_weights(u, OCC[i])
    ly, d1, d2 = log_omega_derivative(u, OCC[i])
    c = cmap(cn[t])
    ax[0].plot(u, P, color=c, lw=2, label=f"{t} nK")
    ax[2].plot(u, ly - ly[0], color=c, lw=2)
    ax[3].plot(u, (u - ly) - (0 - ly[0]), color=c, lw=2)
for a in (ax[0], ax[2], ax[3]):
    a.axvline(1.0, color=INK, lw=1.2); a.set_xscale("log"); a.set_xlabel(r"$u$")
ax[0].set_yscale("log"); ax[0].set_ylabel(r"$P_J(u;T)$")
ax[0].legend(frameon=False, fontsize=8.5, ncol=2)
ax[0].set_title(r"item 2 — $P_J=\Omega_J e^{-u}/\!\int\!\Omega_J e^{-u}$", loc="left", fontsize=10)
ax[2].set_ylabel(r"$S_{\rm acc}/k_B = \ln\Omega_J$  (offset)")
ax[2].set_title(r"item 5 — accessible spectral entropy", loc="left", fontsize=10)
ax[3].set_ylabel(r"$\Phi_J = u-\ln\Omega_J$  (offset)")
ax[3].set_title(r"item 6 — energy-space action; no stationary point found", loc="left", fontsize=10)
dress(ax[1]); anchors(ax[1])
ax[1].plot(sweep["T_nK"], sweep["u_star"], "o-", color=BLUE, ms=4, lw=1.4)
ax[1].axhline(1.0, color=INK, lw=1.2)
ax[1].set_xscale("log"); ax[1].set_yscale("log")
ax[1].set_xlabel("T (nK)"); ax[1].set_ylabel(r"$u_*=\arg\max_u P_J$")
ax[1].set_ylim(5e-4, 3)
ax[1].text(280, 0.0022, "$u_*$ pinned at the grid floor 0.001 at every $T$:\n"
           "$P_J$ has no interior maximum, and no secondary maxima were found",
           fontsize=8.5, color=RED)
ax[1].set_title(r"item 3 — dominant excitation coordinate", loc="left", fontsize=10)
fig.suptitle("JWL_04A · items 2, 3, 5, 6.  Dashed amber = Gate-4 anomaly temperatures "
             "(260, 525 nK); dotted grey = 840 nK comparison marker.",
             x=0.02, y=1.02, ha="left", fontsize=11)
fig.savefig("outputs/figures/JWL_04A_S2_PJ_entropy_action.png", bbox_inches="tight",
            facecolor="white")
print("  F2")

# ==================================================== F3 : the saddle equation
fig, ax = plt.subplots(1, 3, figsize=(13.2, 4.2))
for a in ax: dress(a); a.set_xscale("log"); a.set_xlabel(r"$u$")
# Below u ~ 0.02 the quadrature carries residual jitter and d ln Omega/du is
# diverging like -1/(u ln(1/u)) anyway -- further from the +1 line, not closer.
# The panels are cut there so the readable range is not compressed by it.
vis = u >= 3e-3
vis2 = u >= 1e-2
for t in SHOW:
    i = idx[t]; c = cmap(cn[t])
    _, d1o, d2o = log_omega_derivative(u, OCC[i])
    _, d1d, _ = log_omega_derivative(u, DOS[i])
    ax[0].plot(u[vis], d1o[vis], color=c, lw=2, label=f"{t} nK")
    ax[1].plot(u[vis], d1d[vis], color=c, lw=2)
    ax[2].plot(u[vis2], -d2o[vis2], color=c, lw=2)
for a in ax[:2]:
    a.axhline(1.0, color=RED, lw=2.0, zorder=6)
    a.axhline(0.0, color=INK, lw=1.0)
    a.set_ylim(-4.0, 1.5)
ax[0].set_ylabel(r"$\partial_u\ln\Omega_J$")
ax[0].legend(frameon=False, fontsize=8.5, ncol=2, loc="lower right")
ax[0].set_title("availability-weighted", loc="left", fontsize=10)
ax[1].set_title(r"DOS only ($\Lambda=12$, cutoff-dependent)", loc="left", fontsize=10)
ax[0].text(3.4e-3, 1.12, r"saddle condition $\partial_u\ln\Omega_J=1$ — never reached",
           color=RED, fontsize=9)
ax[2].set_ylabel(r"$\Phi_J''(u) = -\partial_u^2\ln\Omega_J$")
ax[2].axhline(0.0, color=INK, lw=1.0)
ax[2].set_yscale("symlog", linthresh=1e-2)
ax[2].set_xlim(1e-2, 30)
ax[2].set_title(r"item 8 — curvature along $u$; no saddle to evaluate it at",
                loc="left", fontsize=10)
fig.suptitle(r"JWL_04A · item 7, highest priority — the saddle equation $\partial_u\ln\Omega_J=1$."
             "\n"
             r"Across all 33 temperatures and both weighting conventions, "
             r"$\Omega_J$ is monotone decreasing in $u$, so $\partial_u\ln\Omega_J<0<1$ and "
             r"$\Phi_J'=1-\partial_u\ln\Omega_J>1$ everywhere."
             "\nNo crossing exists at any temperature in either convention; items 8 and 9 have no "
             "saddle to evaluate.",
             x=0.02, y=1.10, ha="left", fontsize=11)
fig.savefig("outputs/figures/JWL_04A_S3_saddle_equation.png", bbox_inches="tight",
            facecolor="white")
print("  F3")

# ======================================== F4 : accessibility & phase volume
acc = pd.read_csv("outputs/tables/JWL_04A_accessibility_summary.csv")
fig, ax = plt.subplots(2, 3, figsize=(13.2, 7.4)); ax = ax.ravel()
for a in ax: dress(a); a.set_xscale("log"); a.set_xlabel("T (nK)"); anchors(a)

ax[0].plot(sweep["T_nK"], sweep["f_acc_geometric"], "o-", color=BLUE, ms=4, lw=1.4,
           label=r"$f_{\rm acc}=V_{\rm acc}/V_{\rm tot}$  (geometric)")
ax[0].plot(sweep["T_nK"], sweep["f_u_below_1"], "s-", color=AMBER, ms=4, lw=1.4,
           label=r"$f_{u<1}=\int_0^1 P_J\,du$  (statistical)")
ax[0].plot(acc["T_nK"], acc["f_acc"], "^", color=RED, ms=7, ls="none",
           label=r"WAPSI $Z_J/Z_0$  (pass 1)")
ax[0].set_ylabel("fraction"); ax[0].legend(frameon=False, fontsize=8)
ax[0].set_title("item 4 — geometric vs statistical accessibility", loc="left", fontsize=10)

ax[1].plot(sweep["T_nK"], sweep["V_acc"], "o-", color=BLUE, ms=4, lw=1.4, label=r"$V_{\rm acc}$")
ax[1].plot(sweep["T_nK"], sweep["V_tot"], "s-", color=GREY, ms=4, lw=1.4, label=r"$V_{\rm tot}$")
ax[1].set_yscale("log"); ax[1].set_ylabel("weighted phase volume")
ax[1].legend(frameon=False, fontsize=8.5)
ax[1].set_title("item 10 — accessible phase volume", loc="left", fontsize=10)

s = sweep.sort_values("T_nK")
dfdT = np.gradient(s["f_acc_geometric"].to_numpy(), s["T_nK"].to_numpy())
d2fdT2 = np.gradient(dfdT, s["T_nK"].to_numpy())
ax[2].plot(s["T_nK"], dfdT, "o-", color=BLUE, ms=4, lw=1.4)
ax[2].axhline(0, color=INK, lw=1.0); ax[2].set_ylabel(r"$df_{\rm acc}/dT$   (nK$^{-1}$)")
ax[2].set_title("item 10 — first derivative", loc="left", fontsize=10)
ax[3].plot(s["T_nK"], d2fdT2, "o-", color=BLUE, ms=4, lw=1.4)
ax[3].axhline(0, color=INK, lw=1.0); ax[3].set_ylabel(r"$d^2f_{\rm acc}/dT^2$")
ax[3].set_title("item 10 — second derivative (noise-limited)", loc="left", fontsize=10)

ax[4].plot(sweep["T_nK"], sweep["geo_G_min"], "o-", color=BLUE, ms=4, lw=1.4)
ax[4].set_yscale("log"); ax[4].set_ylabel(r"$G_{\min}=\min_{\Delta E=k_BT}|\nabla\Delta E|$")
ax[4].set_title("item 11 — spectral flatness on the level set", loc="left", fontsize=10)
ax[5].plot(sweep["T_nK"], sweep["geo_length"], "o-", color=BLUE, ms=4, lw=1.4,
           label="boundary length")
ax[5].plot(sweep["T_nK"], sweep["geo_curvature_rms"], "s-", color=AMBER, ms=4, lw=1.4,
           label=r"rms curvature")
ax[5].set_yscale("log"); ax[5].set_ylabel(r"level-set geometry   ($|k|\leq 6$)")
ax[5].legend(frameon=False, fontsize=8.5)
ax[5].set_title("item 11 — level-set length and curvature", loc="left", fontsize=10)
fig.suptitle("JWL_04A · items 4, 10, 11.  Dense sweep 600–1800 nK included as requested.",
             x=0.02, y=1.01, ha="left", fontsize=11)
fig.savefig("outputs/figures/JWL_04A_S4_accessibility_volume.png", bbox_inches="tight",
            facecolor="white")
print("  F4")

# ================================================== F5 : combined summary
KSEC = dict(zip(acc["T_nK"], acc["K_secant"]))
fig, ax = plt.subplots(2, 3, figsize=(13.2, 7.4)); ax = ax.ravel()
fig.subplots_adjust(hspace=0.42, wspace=0.30)
for a in ax: dress(a); a.set_xscale("log"); a.set_xlabel("T (nK)"); anchors(a)
ax[0].axhline(0, color=INK, lw=1.2)
ax[0].plot(list(KSEC), [v - 1 for v in KSEC.values()], "o", color=BLUE, ms=7)
ax[0].set_ylabel(r"$K_{\rm secant}-1$")
ax[0].set_title("Gate-4 marker", loc="left", fontsize=10)
ax[1].plot(sweep["T_nK"], sweep["f_acc_geometric"], "o-", color=BLUE, ms=4, lw=1.4)
ax[1].set_ylabel(r"$f_{\rm acc}$"); ax[1].set_title("geometric accessibility", loc="left", fontsize=10)
ax[2].plot(sweep["T_nK"], sweep["f_u_below_1"], "o-", color=BLUE, ms=4, lw=1.4)
ax[2].set_ylabel(r"$f_{u<1}$"); ax[2].set_title("statistical accessibility", loc="left", fontsize=10)
ax[3].plot(sweep["T_nK"], sweep["u_star"], "o-", color=BLUE, ms=4, lw=1.4)
ax[3].axhline(1.0, color=INK, lw=1.2); ax[3].set_yscale("log"); ax[3].set_ylim(5e-4, 3)
ax[3].set_ylabel(r"$u_*$"); ax[3].set_title(r"dominant $u$ — at the floor everywhere",
                                            loc="left", fontsize=10)
ax[4].plot(sweep["T_nK"], sweep["d_lnOmega_du_max"], "o-", color=BLUE, ms=4, lw=1.4)
ax[4].axhline(1.0, color=RED, lw=2.0)
ax[4].set_ylabel(r"$\max_u\,\partial_u\ln\Omega_J$"); ax[4].set_ylim(-0.2, 1.3)
ax[4].text(280, 0.12, "gap to the saddle condition never closes", fontsize=8.5, color=RED)
ax[4].set_title(r"$\lambda$ proxy — distance to the saddle condition", loc="left", fontsize=10)
lnO1 = [np.interp(1.0, u, np.log(OCC[idx[int(t)]])) for t in sweep["T_nK"]]
ax[5].plot(sweep["T_nK"], np.array(lnO1) - lnO1[0], "o-", color=BLUE, ms=4, lw=1.4)
ax[5].set_ylabel(r"$S_{\rm acc}(u{=}1)/k_B$   (offset)")
ax[5].set_title("entropy response at the boundary", loc="left", fontsize=10)
fig.suptitle("JWL_04A · item 12 — aligned temperature summary.  Amber dashed = 260 and 525 nK "
             "(Gate-4 anomalies); grey dotted = 840 nK marker.\nEvery spectral quantity is "
             "smooth and monotone through all three; none of them shows a feature there.",
             x=0.02, y=1.03, ha="left", fontsize=11)
fig.savefig("outputs/figures/JWL_04A_S5_summary.png", bbox_inches="tight", facecolor="white")
print("  F5")
print("done")
