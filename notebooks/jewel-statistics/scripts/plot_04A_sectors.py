import sys, math
sys.path.insert(0, "src")
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE, AMBER, GREY, INK, RED, GREEN = "#2563EB", "#D97706", "#9AA0A6", "#1F2328", "#B4413F", "#1B806A"
plt.rcParams.update({"font.size": 9.5, "axes.edgecolor": "#C9CDD3", "axes.labelcolor": INK,
                     "text.color": INK, "xtick.color": "#5B6169", "ytick.color": "#5B6169",
                     "axes.linewidth": 0.8, "figure.dpi": 150})
def dress(a):
    a.grid(True, color="#E8EAED", lw=0.6, zorder=0); a.set_axisbelow(True)
    for s in ("top", "right"): a.spines[s].set_visible(False)

df = pd.read_csv("outputs/tables/JWL_04A_sector_populations.csv")
fig, ax = plt.subplots(1, 3, figsize=(13.6, 4.3))
for a in ax: dress(a); a.set_xscale("log"); a.set_xlabel("T (nK)")

cm = plt.get_cmap("viridis")
for i, n in enumerate((2, 3, 4, 5)):
    ax[0].plot(df["T_nK"], df[f"ustar{n}"], "o-", color=cm(i / 3), ms=5, lw=1.5,
               label=f"$n={n}$")
ax[0].axhline(1.0, color=RED, lw=1.8)
ax[0].text(270, 1.06, r"$u=1$ — accessibility boundary", color=RED, fontsize=8.5)
ax[0].set_ylabel(r"$u_*(n,T)$"); ax[0].legend(frameon=False, fontsize=8.5)
ax[0].set_title(r"$u_*$ exists for every $n\geq2$, falls with $T$", loc="left", fontsize=10)

ax[1].axhline(0.0, color=RED, lw=1.8)
ax[1].plot(df["T_nK"], df["D_eff_2"] - 2.0, "o-", color=BLUE, ms=6, lw=1.6)
ax[1].set_ylim(0, 1.3); ax[1].set_ylabel(r"$D_{\rm eff}^{(2)}-2$")
ax[1].text(270, 0.06, r"$D_{\rm eff}=2$ threshold", color=RED, fontsize=8.5)
ax[1].set_title(r"the two-pair sector clears the threshold at every $T$",
                loc="left", fontsize=10)

ax[2].set_yscale("log")
ax[2].plot(df["T_nK"], df["R21_adm"], "o-", color=BLUE, ms=5, lw=1.5,
           label="admissibility-weighted, no exclusion")
ax[2].plot(df["T_nK"], df["R21_dos"], "s-", color=GREY, ms=5, lw=1.5,
           label="DOS only, no exclusion")
ax[2].plot(df["T_nK"], [2.7e-2] * len(df), "^--", color=AMBER, ms=6, lw=1.4,
           label="per-length (previous turn — wrong)")
ax[2].axhline(1.0, color=RED, lw=1.8)
ax[2].fill_between(df["T_nK"], 2.7e-2, df["R21_adm"], color=RED, alpha=0.07)
ax[2].set_ylabel(r"$R_{21}=Z_2/Z_1$")
ax[2].legend(frameon=False, fontsize=7.5, loc="lower right")
ax[2].set_title(r"$R_{21}$ is NOT yet determined — five orders of bracket",
                loc="left", fontsize=10)

fig.suptitle("JWL_04A · what survives normalisation and what does not.  "
             r"$u_*$ and $D_{\rm eff}^{(2)}$ are robust; the sector weights are not."
             "\nThe shaded band is the current uncertainty in $R_{21}$: absolutising the "
             "state count moved it from $10^{-2}$ to $10^{2}$–$10^{3}$, and exclusion — "
             "still missing —\nis the only thing that can bound it from above.",
             x=0.02, y=1.09, ha="left", fontsize=11)
fig.savefig("outputs/figures/JWL_04A_P6_sectors.png", bbox_inches="tight", facecolor="white")
print("wrote P6")
