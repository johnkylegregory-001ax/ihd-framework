"""JWL_04A - the action as a surface over (k_h, k_p), not the collapsed curve.

The claim "no interior saddle" is a claim about the two-dimensional landscape.
These figures show it there:

    S_J(k_h,k_p) = u - ln(1 - e^{-1/u}),   u = [eps(k_p) - eps(k_h)] / kB T
    grad S = S'(u) grad u,   grad u = (-eps'(k_h), eps'(k_p)) / kB T
    Hess S = S''(u) (grad u)(grad u)^T + S'(u) diag(-eps''(k_h), eps''(k_p))

S'(u) > 0 everywhere, so grad S vanishes only where eps'(k_h) = eps'(k_p) = 0,
i.e. at k_h = k_p = 0 -- which sits on the Delta E = 0 boundary, not inside the
domain. The second term of the Hessian is indefinite wherever eps'' > 0, so the
curvature is saddle-shaped while the gradient still has no zero.
"""
import sys, math
sys.path.insert(0, "src")
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, ListedColormap, BoundaryNorm

from dressed_accessibility import (build_yang_yang_state, solve_dressed_spectrum,
                                   action_curve, action_derivative)
from lieb_liniger import UniformThermodynamics, ENERGY_SCALE_NK
from gate4 import load_fig2e, load_n1d_mapping

BLUE, AMBER, GREY, INK = "#2563EB", "#D97706", "#9AA0A6", "#1F2328"
plt.rcParams.update({"font.size": 9.5, "axes.edgecolor": "#C9CDD3", "axes.labelcolor": INK,
                     "text.color": INK, "xtick.color": "#5B6169", "ytick.color": "#5B6169",
                     "axes.linewidth": 0.8, "figure.dpi": 155})

def n1d_mean(T):
    f = pd.read_csv(f"data/processed/wei_2026/fig2b_epsilon_ntotal__t_{T}nk.csv")
    nt = np.sort(f["n_avg"].to_numpy()); fe = load_fig2e()
    if T in fe and len(fe[T]) == len(nt): return float(np.mean(fe[T]))
    g, c = load_n1d_mapping(); return float(np.mean(np.interp(nt, g, c)))

def adaptive_reach(st, T, u_target=9.0):
    """Rapidity window over which u = Delta E/(kB T) spans about u_target.

    A fixed window is useless here: ENERGY_SCALE_NK/T runs from 13.8 at 260 nK to
    0.92 at 3911 nK, so the same rapidity box holds u ~ 120 at low T and u ~ 8 at
    high T. Scaling the window to a common u-range is what makes the two
    temperatures comparable -- and the shrinking window IS the physics.
    """
    scale = ENERGY_SCALE_NK / T
    target = u_target / scale                       # required Delta eps
    k = st.k[st.k >= 0]
    e = np.interp(k, st.k, st.epsilon)
    e = e - e[0]
    i = int(np.searchsorted(e, target))
    return float(k[min(i, k.size - 1)])


def landscape(T, reach=None, n=260):
    st = build_yang_yang_state(T, n1d_mean(T))
    if reach is None:
        reach = adaptive_reach(st, T)
    grid = np.linspace(-reach, reach, n)
    eps = np.interp(grid, st.k, st.epsilon)
    d1 = np.gradient(eps, grid)
    d2 = np.gradient(d1, grid)
    KH, KP = np.meshgrid(grid, grid, indexing="ij")
    scale = ENERGY_SCALE_NK / T                       # reduced energy -> u
    u = (eps[None, :] - eps[:, None]) * scale
    u = np.where(u > 1e-9, u, np.nan)

    S = action_curve(u)
    Sp = action_derivative(u)
    h = 1e-5
    Spp = (action_derivative(u + h) - action_derivative(u - h)) / (2 * h)

    gh = -d1[:, None] * scale * np.ones_like(u)       # du/dk_h
    gp = d1[None, :] * scale * np.ones_like(u)        # du/dk_p
    grad = np.sqrt((Sp * gh) ** 2 + (Sp * gp) ** 2)

    Hhh = Spp * gh * gh + Sp * (-d2[:, None] * scale)
    Hpp = Spp * gp * gp + Sp * (d2[None, :] * scale)
    Hhp = Spp * gh * gp
    det = Hhh * Hpp - Hhp ** 2
    return grid, S, grad, det, Hhh, u, reach

# ------------------------------------------------------------- FIG A: surfaces
fig = plt.figure(figsize=(11.6, 5.6))
for i, T in enumerate((260, 3911)):
    g, S, *_rest = landscape(T)
    reach = _rest[-1]
    ax = fig.add_subplot(1, 2, i + 1, projection="3d")
    KH, KP = np.meshgrid(g, g, indexing="ij")
    Z = np.clip(S, 0, 14)
    ax.plot_surface(KH, KP, Z, cmap="viridis", linewidth=0, antialiased=True,
                    rcount=120, ccount=120, vmin=0, vmax=14)
    ax.set_xlabel(r"$k_h$", labelpad=-2); ax.set_ylabel(r"$k_p$", labelpad=-2)
    ax.set_zlabel(r"$S_J$", labelpad=-4)
    ax.set_zlim(0, 14)
    ax.set_title(f"T = {T} nK      window $|k| \\leq$ {reach:.2f}", loc="left",
                 fontsize=10.5, y=0.97)
    ax.view_init(elev=26, azim=-52)
    ax.tick_params(labelsize=7.5, pad=-1)
fig.suptitle(r"JWL_04A · the accessibility action $S_J(k_h,k_p)$ as a surface."
             "\n"
             r"Rapidity window scaled per temperature so both span $S_J \lesssim 14$; the gap is "
             r"$\Delta E \leq 0$, where $S_J$ is undefined."
             "\n"
             r"The valley floor is the $\Delta E \to 0$ edge — a boundary, not a stationary point.",
             x=0.02, y=1.10, ha="left", fontsize=11)
fig.subplots_adjust(left=0.02, right=0.94, top=0.86, wspace=0.10)
fig.savefig("outputs/figures/JWL_04A_action_surfaces.png", bbox_inches="tight", facecolor="white")
print("  fig A")

# --------------------------------------------------- FIG B: stationarity tests
T = 840
g, S, grad, det, Hhh, u, reach = landscape(T, n=300)
fig, ax = plt.subplots(1, 3, figsize=(14.6, 4.4))
fig.subplots_adjust(wspace=0.55, top=0.80, bottom=0.30)
for a in ax:
    a.set_aspect("equal"); a.set_xlabel(r"hole rapidity  $k_h$")
    for s in ("top", "right"): a.spines[s].set_visible(False)
ax[0].set_ylabel(r"particle rapidity  $k_p$")

cs = ax[0].contourf(g, g, np.clip(S, 0, 14).T, levels=22, cmap="viridis")
ax[0].contour(g, g, np.clip(S, 0, 14).T, levels=10, colors="white", linewidths=0.5, alpha=0.5)
fig.colorbar(cs, ax=ax[0], fraction=0.046, pad=0.10, label=r"$S_J$")
ax[0].set_title("action", loc="left", fontsize=10.5)

finite = np.isfinite(grad)
im = ax[1].pcolormesh(g, g, grad.T, cmap="magma_r", shading="auto",
                      norm=LogNorm(vmin=max(np.nanmin(grad[finite]), 1e-6),
                                   vmax=np.nanmax(grad[finite])))
fig.colorbar(im, ax=ax[1], fraction=0.046, pad=0.10, label=r"$|\nabla S_J|$")
gmin = np.nanmin(grad)
idx = np.unravel_index(np.nanargmin(np.where(finite, grad, np.inf)), grad.shape)
ax[1].plot(g[idx[0]], g[idx[1]], "o", color=BLUE, ms=9, mec="white", mew=1.6, zorder=6)
ax[1].set_title(rf"gradient — minimum {gmin:.3g}, on the boundary", loc="left", fontsize=10.5)

classify = np.full(det.shape, np.nan)
classify[np.isfinite(det) & (det < 0)] = 0          # saddle curvature
classify[np.isfinite(det) & (det > 0) & (Hhh > 0)] = 1   # local min curvature
classify[np.isfinite(det) & (det > 0) & (Hhh < 0)] = 2   # local max curvature
cmap3 = ListedColormap(["#D97706", "#2563EB", "#6B7280"])
ax[2].pcolormesh(g, g, classify.T, cmap=cmap3, norm=BoundaryNorm([-.5, .5, 1.5, 2.5], 3),
                 shading="auto")
frac = np.nanmean((classify == 0).astype(float))
ax[2].set_title(f"Hessian signature — saddle-type over {100*frac:.0f}% of the domain",
                loc="left", fontsize=10.5)
handles = [plt.Line2D([], [], marker="s", ls="", ms=9, color=c, label=l)
           for c, l in (("#D97706", r"$\det H < 0$  (saddle curvature)"),
                        ("#2563EB", r"$\det H > 0$, $H_{hh}>0$"),
                        ("#6B7280", r"$\det H > 0$, $H_{hh}<0$"))]
ax[2].legend(handles=handles, frameon=False, fontsize=8, loc="lower center",
             bbox_to_anchor=(0.5, -0.52), ncol=1)

fig.suptitle(f"JWL_04A · stationarity of the 2-D action at T = {T} nK, $|k| \\leq$ {reach:.2f}.  "
             r"The curvature is saddle-shaped almost everywhere, but $|\nabla S_J|$ never"
             "\nreaches zero inside the domain — so there is no interior saddle point to expand "
             "about.", x=0.02, y=1.00, ha="left", fontsize=11)
fig.savefig("outputs/figures/JWL_04A_action_stationarity.png", bbox_inches="tight",
            facecolor="white")
print("  fig B")
print(f"  |grad S| minimum on the interior grid = {gmin:.4g}")
print(f"  det H < 0 fraction = {frac:.3f}")
