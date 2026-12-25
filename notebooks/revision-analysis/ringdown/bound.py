"""Limit on horizon reflectivity from published ringdown tests of general relativity.

Model (Revision 14.7): the horizon reflects with R(omega) = R0 / (1 - i omega tau), which
shifts the dominant ringdown mode by  delta(M omega) = D R(omega_0)  to first order.
The published tests quote fractional deviations of the 220 frequency and damping time,
    df = delta f / f = Re(delta omega) / Re(omega_0),
    dtau = delta tau / tau = Im(delta omega) / |Im(omega_0)|.

Criterion: each published 90% credible interval is treated as an independent (split)
Gaussian.  For each memory time tau, the limit is the R0 >= 0 at which chi-square rises
by 2.71 above its minimum over R0 (a 90% upper limit for one parameter).

Run with:  uv run python bound.py
"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from rw_response import response_coefficient

HERE = Path(__file__).parent
SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e7e6e2"
BLUE, ORANGE = "#2a78d6", "#eb6834"

# median and 90% credible interval (minus, plus) on the 220 mode from the pSEOBNR analyses
DATA = {
    "GW250114 (single event)": {
        "source": "arXiv:2509.08099", "df": (0.02, 0.02, 0.02), "dtau": (-0.01, 0.09, 0.10)},
    "GWTC-4.0 hierarchical (17 events)": {
        "source": "arXiv:2603.19021 eq. 11", "df": (0.00, 0.06, 0.06), "dtau": (0.16, 0.16, 0.18)},
}

W0, D = response_coefficient()


def shifts(r0, tau):
    """Fractional frequency and damping-time shifts for reflectivity r0 and memory time tau (units of M)."""
    dw = D * r0 / (1.0 - 1j * W0 * tau)
    return dw.real / W0.real, dw.imag / abs(W0.imag)


def chi2(r0, tau, d):
    total = 0.0
    for pred, (med, minus, plus) in zip(shifts(r0, tau), (d["df"], d["dtau"])):
        sigma = (plus if pred > med else minus) / 1.645
        total += ((pred - med) / sigma) ** 2
    return total


R0_GRID = np.linspace(0.0, 3.0, 6001)


def limit(tau, d):
    """Best-fit R0 >= 0, the chi-square penalty of R0 = 0, and the 90% upper limit at fixed tau."""
    c = np.array([chi2(r, tau, d) for r in R0_GRID])
    i = int(c.argmin())
    above = np.where((R0_GRID > R0_GRID[i]) & (c > c[i] + 2.71))[0]
    upper = float(R0_GRID[above[0]]) if len(above) else float("inf")
    return float(R0_GRID[i]), float(c[0] - c[i]), upper


if __name__ == "__main__":
    out = {"M_omega_220": [W0.real, W0.imag], "D": [D.real, D.imag], "per_unit_reflectivity": {}, "limits": {}}
    print(f"M omega_220 = {W0:.6f},  D = {D:.6f}")
    print("\nshift per unit R0:   tau/M     df      dtau")
    for tau in (0, 1, 2, 4, 8, 12, 20):
        df, dt = shifts(1.0, tau)
        out["per_unit_reflectivity"][str(tau)] = {"df": df, "dtau": dt}
        print(f"                    {tau:5.0f}  {df:+.4f}  {dt:+.4f}")

    taus = np.linspace(0.0, 20.0, 201)
    curves = {}
    for name, d in DATA.items():
        curves[name] = np.array([limit(t, d)[2] for t in taus])
        rows = {str(t): dict(zip(("best_R0", "chi2_penalty_of_R0_zero", "R0_upper_90"), limit(t, d)))
                for t in (0, 1, 2, 4, 8, 12, 20)}
        out["limits"][name] = {"source": d["source"], "median_minus_plus": {"df": d["df"], "dtau": d["dtau"]},
                               "by_tau": rows}
        print(f"\n{name}\n   tau/M   best R0   chi2(R0=0) - chi2(best)   90% upper limit on R0")
        for t, r in rows.items():
            print(f"   {t:>5s}   {r['best_R0']:7.3f}   {r['chi2_penalty_of_R0_zero']:23.2f}   {r['R0_upper_90']:21.3f}")
    (HERE / "results.json").write_text(json.dumps(out, indent=2))

    plt.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
        "font.family": "DejaVu Sans", "font.size": 10.5, "text.color": INK, "axes.edgecolor": GRID,
        "axes.labelcolor": INK2, "axes.titlesize": 11.5, "axes.titleweight": "bold",
        "axes.titlelocation": "left", "axes.titlepad": 10, "axes.spines.top": False,
        "axes.spines.right": False, "xtick.color": INK2, "ytick.color": INK2,
        "xtick.major.size": 0, "ytick.major.size": 0, "axes.grid": True, "grid.color": GRID,
        "grid.linewidth": 0.8, "lines.linewidth": 2, "lines.solid_capstyle": "round", "legend.frameon": False})
    fig, ax = plt.subplots(figsize=(7.8, 4.6))
    for (name, c), col in zip(curves.items(), (BLUE, ORANGE)):
        ax.plot(taus, c, color=col, label=name)
    ax.axhline(0.14, color=INK2, lw=1)
    ax.annotate("first-order map accurate to about 12% below this line", (20, 0.14), xytext=(19.8, 0.155),
                ha="right", color=INK, fontsize=9)
    ax.set(xlim=(0, 20), ylim=(0, 1.0), xlabel="memory time τ, in units of GM/c³",
           ylabel="90% upper limit on reflectivity R₀",
           title="Horizon reflectivity allowed by published ringdown tests")
    ax.legend(loc="upper left", fontsize=9.5)
    fig.tight_layout()
    fig.savefig(HERE / "figures" / "reflectivity_limit.png", dpi=170)
