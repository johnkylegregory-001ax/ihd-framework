"""Structural properties of the T-B1 response that hold before any data are used.

1. Shape of the response delta ln H(z) for the three closures.
2. Dependence on the epoch z_i at which regularity (Phi' = 0) is imposed, and the largest
   response reachable inside the linear domain phi_i^2 < 0.1 (decision D14.10-3).

Run with:  uv run python structure.py
"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from response import coherent_energy, ihd_background, transfer

HERE = Path(__file__).parent
SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e7e6e2"
COL = {"S": "#2a78d6", "A": "#eb6834", "N": "#1baf7a"}
NAME = {"S": "stationary", "A": "adiabatic", "N": "nonequilibrium"}
OM = 0.307546469

out = {"closures": {}, "z_i_dependence": {}, "early_time_exponents": {}}
bg = ihd_background(OM, z_max=3.0)
for c in "SAN":
    t = transfer(bg, c)
    k, v = t.k_regular()
    bi = t.phi_initial()
    out["closures"][c] = {"v": v.tolist(), "phi_i_per_A": bi, "A2_linear_cap": 0.1 / bi**2,
                          "k_today": float(k[-1]), "k_max": float(k.max()), "z_of_k_max": float(bg.z[k.argmax()]),
                          "max_dlnH_in_linear_domain": float(0.1 / bi**2 * k.max())}

Z_I = [3, 4, 5, 7, 10, 15, 20, 30, 50, 100]
for c in "SAN":
    rows = []
    for zi in Z_I:
        b = ihd_background(OM, z_max=zi, points=int(3000 * np.log1p(zi) / np.log(4)) + 1)
        t = transfer(b, c)
        k, v = t.k_regular()
        late = b.z <= 3.0
        rows.append({"z_i": zi, "phi_i_per_A": t.phi_initial(), "k_max_below_z3": float(k[late].max()),
                     "max_dlnH_in_linear_domain": float(0.1 / t.phi_initial() ** 2 * k[late].max())})
    out["z_i_dependence"][c] = rows

# matter-era roots of lambda^2 + B lambda + Q = 0 with eps_H = 3/2, E^2 >> alpha_I
for c, (b_, q_) in {"S": (4.5, 4.0 / 0.8)}.items():
    r = np.roots([1.0, b_, q_])
    out["early_time_exponents"][c] = {"B": b_, "Q": q_, "roots": sorted(r.real.tolist())}

(HERE / "structure.json").write_text(json.dumps(out, indent=1))
for c, d in out["closures"].items():
    print(f"{c}: phi_i/A = {d['phi_i_per_A']:.3f}, linear cap A^2 < {d['A2_linear_cap']:.4f}, "
          f"k peaks at {d['k_max']:.4f} (z = {d['z_of_k_max']:.2f}), k(0) = {d['k_today']:.4f}, "
          f"max dlnH in linear domain = {100 * d['max_dlnH_in_linear_domain']:.3f}%")
print("z_i :", Z_I)
for c in "SAN":
    print(c, "max linear-domain dlnH below z=3 [%]:",
          " ".join(f"{100 * r['max_dlnH_in_linear_domain']:.2e}" for r in out["z_i_dependence"][c]))
print("matter-era decay exponents (stationary):", out["early_time_exponents"]["S"]["roots"])

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "font.family": "DejaVu Sans", "font.size": 10.5, "text.color": INK, "axes.edgecolor": GRID,
    "axes.labelcolor": INK2, "axes.titlesize": 11, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.titlepad": 10, "axes.spines.top": False, "axes.spines.right": False, "xtick.color": INK2,
    "ytick.color": INK2, "xtick.major.size": 0, "ytick.major.size": 0, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.8, "lines.linewidth": 2, "lines.solid_capstyle": "round",
    "legend.frameon": False})
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.7))
for c in "SAN":
    rho, _ = coherent_energy(bg, c, 0.8)
    ax1.plot(bg.z, 100 * 0.5 * np.log1p(rho / bg.e**2), color=COL[c], label=NAME[c])
ax1.set(xlim=(0, 3), ylim=(0, None), xlabel="redshift z", ylabel="increase in H(z), %",
        title="Response at φᵢ = 0.8 (about the expected 95% limit)")
ax2.axhline(1.0, color=INK2, lw=1)
ax2.annotate("roughly what current BAO data can see", (100, 1.0), xytext=(98, 1.35), ha="right", color=INK, fontsize=9.5)
for c in "SAN":
    ax2.plot(Z_I, [100 * r["max_dlnH_in_linear_domain"] for r in out["z_i_dependence"][c]], color=COL[c], marker="o",
             ms=5.5, mec=SURFACE, mew=1.2)
ax2.set(xscale="log", yscale="log", xlabel="epoch zᵢ at which the mode is at rest",
        ylabel="largest increase in H(z) at z < 3, %",
        title="Largest response inside the linear domain (φᵢ² < 0.1)")
fig.legend(*ax1.get_legend_handles_labels(), loc="upper left", bbox_to_anchor=(0.008, 0.93), ncol=3, fontsize=9.5,
           title="closure", title_fontsize=9.5, alignment="left")
fig.suptitle("T-B1 response sector: shape, and dependence on when the mode starts", x=0.012, ha="left",
             fontsize=12.5, fontweight="bold")
fig.tight_layout(rect=(0, 0, 1, 0.84), w_pad=3)
fig.savefig(HERE / "figures" / "response_structure.png", dpi=170)
