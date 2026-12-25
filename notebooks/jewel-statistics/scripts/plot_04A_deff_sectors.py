import sys, math
sys.path.insert(0, "src")
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from spectral_saddle import (spectral_density, multi_pair_omega, local_exponent,
                             direct_partition, normalise_to_reference)
from multipair_counting import orbital_spectrum
from gate4 import load_fig2e, load_n1d_mapping

BLUE, AMBER, GREY, INK, RED, GREEN = "#2563EB", "#D97706", "#9AA0A6", "#1F2328", "#B4413F", "#1B806A"
plt.rcParams.update({"font.size": 9.5, "axes.edgecolor": "#C9CDD3", "axes.labelcolor": INK,
                     "text.color": INK, "xtick.color": "#5B6169", "ytick.color": "#5B6169",
                     "axes.linewidth": 0.8, "figure.dpi": 150})
def dress(a):
    a.grid(True, color="#E8EAED", lw=0.6, zorder=0); a.set_axisbelow(True)
    for s in ("top", "right"): a.spines[s].set_visible(False)
def n1d(T):
    f = pd.read_csv(f"data/processed/wei_2026/fig2b_epsilon_ntotal__t_{T}nk.csv")
    nt = np.sort(f["n_avg"].to_numpy()); fe = load_fig2e()
    return (float(np.mean(fe[T])) if (T in fe and len(fe[T]) == len(nt))
            else float(np.mean(np.interp(nt, *load_n1d_mapping()))))

U = np.linspace(1e-4, 60.0, 6000)
T0 = 840
sd = spectral_density(T0, n1d(T0), U)
cap = orbital_spectrum(T0, n1d(T0))["max_pairs_allowed"]

fig, ax = plt.subplots(1, 3, figsize=(13.6, 4.3))
for a in ax: dress(a)

# --- D_eff(u), running -------------------------------------------------------
ax[0].set_xscale("log"); ax[0].set_xlabel(r"$u=\Delta E/k_BT$")
cm = plt.get_cmap("viridis")
for i, T in enumerate((260, 840, 3911)):
    s = spectral_density(T, n1d(T), U)
    d_eff = 2.0 * (1.0 + local_exponent(U, normalise_to_reference(s.omega_dos)))
    ax[0].plot(U, d_eff, color=cm(i / 2), lw=2, label=f"{T} nK")
for n, c in ((2, BLUE), (3, GREEN)):
    om = normalise_to_reference(multi_pair_omega(U, sd.omega_dos, n))
    ax[0].plot(U, 2 * (1 + local_exponent(U, om)), color=c, lw=1.6, ls="--",
               label=f"$n={n}$ pairs")
ax[0].axhline(2.0, color=RED, lw=2.0)
ax[0].axhline(1.0, color=GREY, lw=1.0, ls=":")
ax[0].set_ylim(0.5, 6.5); ax[0].set_ylabel(r"$D_{\rm eff}(u)=2[1+d\ln\Omega/d\ln u]$")
ax[0].legend(frameon=False, fontsize=8, ncol=2, loc="upper right")
ax[0].text(1.4e-4, 2.12, r"$D_{\rm eff}=2$  — saddle threshold", color=RED, fontsize=8.5)
ax[0].text(1.4e-4, 0.62, r"$d=1$ single particle", color=GREY, fontsize=8)
ax[0].set_title(r"the exponent RUNS; $n=1$ never crosses 2", loc="left", fontsize=10)

# --- sector weights ----------------------------------------------------------
NP = list(range(1, 13))
zr, z1, z2, al = [], [], [], []
for n in NP:
    om = normalise_to_reference(multi_pair_omega(U, sd.omega_dos, n))
    z = direct_partition(U, om)
    zr.append(z); z1.append(z / math.factorial(n)); z2.append(z / math.factorial(n) ** 2)
    # ENVELOPE, not a D_eff: 2(1+this) is 2(1+max_u alpha). See rev2 5b.
    al.append(float(np.nanmax(local_exponent(U, om))))
for a_, lab, c in ((zr, "raw  $\\Omega_1^{*n}$", GREY), (z1, "$/n!$", BLUE),
                   (z2, "$/(n!)^2$", AMBER)):
    ax[1].semilogy(NP, np.array(a_) / a_[0], "o-", color=c, ms=5, lw=1.5, label=lab)
ax[1].axvline(cap + 0.5, color=RED, lw=1.6, ls="--")
ax[1].text(cap - 3.4, 1e-25, f"$n\\leq N_{{1D}}={cap}$", color=RED, fontsize=8.5)
ax[1].set_xlabel("particle–hole pairs  $n$"); ax[1].set_ylabel(r"$Z_n/Z_1$")
ax[1].legend(frameon=False, fontsize=8.5)
ax[1].set_title(r"$n_*=1$ under every normalisation", loc="left", fontsize=10)

# --- where the saddle is vs where the weight is ------------------------------
ax[2].axhline(0, color=RED, lw=1.8)
ax[2].plot(NP, al, "o-", color=BLUE, ms=5, lw=1.5)
ax[2].set_xlabel("particle–hole pairs  $n$")
ax[2].set_ylabel(r"$\alpha_n$   (saddle exists iff $>0$)")
axt = ax[2].twiny(); axt.set_xticks([]); axt.set_frame_on(False)
for n, z in zip(NP, np.array(z2) / z2[0]):
    if n in (1, 2, 3, 5):
        ax[2].annotate(f"$Z_n/Z_1={z:.1e}$", (n, al[n - 1]), textcoords="offset points",
                       xytext=(8, -4 if n > 1 else 8), fontsize=7.5, color=GREY)
ax[2].set_title(r"the sector with the saddle carries almost no weight",
                loc="left", fontsize=10)

fig.suptitle(r"JWL_04A · $D_{\rm eff}>2$ as the saddle criterion, and what factorial "
             r"normalisation does to the sectors.  $T=840$ nK."
             "\nThe divisor is $u$-independent so it cannot move $u_*$ at fixed $n$ — it "
             "decides which $n$ matters, and the answer is $n=1$, which has no saddle.",
             x=0.02, y=1.07, ha="left", fontsize=11)
fig.savefig("outputs/figures/JWL_04A_P5_deff_sectors.png", bbox_inches="tight", facecolor="white")
print("wrote P5")
