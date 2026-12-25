"""Horizon-reflectivity limits for spinning remnants.

Uses the Kerr response coefficient D(a) of kerr_response.py (reflectivity defined on the
Sasaki-Nakamura function) with the published 220-mode constraints.  Two readings:

  1. Any complex reflectivity R = |R| e^{i phase}: the 90% limit on |R| as a function of phase.
  2. The Revision 14.7 kernel R = R0 / (1 - i k tau), R0 >= 0, with k the mode frequency in the
     horizon's co-rotating frame, k = omega - m Omega_H: the 90% limit on R0 against tau.

Each published 90% interval is treated as an independent split Gaussian, as in bound.py.

Run with:  uv run python kerr_bound.py
"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from kerr_response import response

HERE = Path(__file__).parent
SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e7e6e2"
BLUE, ORANGE = "#2a78d6", "#eb6834"

DATA = {
    "GW250114 (single event)": {"spin": 0.68, "df": (0.02, 0.02, 0.02), "dtau": (-0.01, 0.09, 0.10)},
    "GWTC-4.0 hierarchical (17 events)": {"spin": 0.70, "df": (0.00, 0.06, 0.06), "dtau": (0.16, 0.16, 0.18)},
}
MAG = np.linspace(0.0, 3.0, 6001)


def chi2(dw, w0, d):
    pred = (dw.real / w0.real, dw.imag / abs(w0.imag))
    total = 0.0
    for p, (med, minus, plus) in zip(pred, (d["df"], d["dtau"])):
        total = total + ((p - med) / (np.where(p > med, plus, minus) / 1.645)) ** 2
    return total


def upper_limit(unit_shift, w0, d):
    """90% limit on the amplitude multiplying unit_shift (chi-square 2.71 above its minimum)."""
    c = chi2(MAG * unit_shift, w0, d)
    i = int(c.argmin())
    above = np.where((MAG > MAG[i]) & (c > c[i] + 2.71))[0]
    return (float(MAG[above[0]]) if len(above) else float("inf")), float(MAG[i]), float(c[0] - c[i])


if __name__ == "__main__":
    spins = np.round(np.arange(0.0, 0.951, 0.05), 2)
    table = {float(a): response(float(a)) for a in sorted(set(spins) | {0.68})}
    out = {"convention": "Sasaki-Nakamura reflectivity; M = 1; mode 220",
           "response": {str(a): {"omega": [w.real, w.imag], "D": [d.real, d.imag], "abs_D": abs(d),
                                 "arg_D_deg": float(np.degrees(np.angle(d))), "k_horizon_frame": [k.real, k.imag]}
                        for a, (w, d, _, k) in table.items()},
           "limits": {}}
    print("spin   M omega_220              D                         |D|     arg D")
    for a, (w, d, _, k) in table.items():
        print(f"{a:4.2f}   {w.real:.6f}{w.imag:+.6f}i   {d.real:+.6f}{d.imag:+.6f}i   {abs(d):.5f}  {np.degrees(np.angle(d)):+7.2f}")

    phases = np.linspace(0.0, 2 * np.pi, 361)
    curves = {}
    for name, d in DATA.items():
        w0, dd, _, k = table[d["spin"]]
        by_phase = np.array([upper_limit(dd * np.exp(1j * ph), w0, d)[0] for ph in phases])
        taus = [0, 1, 2, 4, 8, 12, 20]
        kern = {str(t): dict(zip(("R0_upper_90", "best_R0", "chi2_penalty_of_zero"),
                                 upper_limit(dd / (1.0 - 1j * k * t), w0, d))) for t in taus}
        kern_omega = {str(t): upper_limit(dd / (1.0 - 1j * w0 * t), w0, d)[0] for t in taus}
        w_s, d_s, _, _ = table[0.0]
        out["limits"][name] = {
            "spin": d["spin"], "abs_R_limit_min_over_phase": float(by_phase.min()),
            "abs_R_limit_max_over_phase": float(by_phase.max()),
            "phase_of_weakest_limit_deg": float(np.degrees(phases[by_phase.argmax()])),
            "kernel_horizon_frame": kern, "kernel_inertial_frame_R0_upper_90": kern_omega,
            "nonspinning_abs_R_limit_min_max": [float(v) for v in (lambda b: (b.min(), b.max()))(
                np.array([upper_limit(d_s * np.exp(1j * ph), w_s, d)[0] for ph in phases]))]}
        curves[name] = by_phase
        r = out["limits"][name]
        print(f"\n{name}, spin {d['spin']}:")
        print(f"   any phase: |R| < {r['abs_R_limit_min_over_phase']:.3f} (most constrained) to "
              f"{r['abs_R_limit_max_over_phase']:.3f} (least constrained, phase {r['phase_of_weakest_limit_deg']:.0f} deg)")
        print(f"   non-spinning coefficient would give {r['nonspinning_abs_R_limit_min_max'][0]:.3f} to "
              f"{r['nonspinning_abs_R_limit_min_max'][1]:.3f}")
        print("   memory kernel, tau/M:        " + "  ".join(f"{t:>5d}" for t in taus))
        print("   R0 limit (horizon frame k):  " + "  ".join(f"{kern[str(t)]['R0_upper_90']:5.2f}" for t in taus))
        print("   R0 limit (frequency omega):  " + "  ".join(f"{kern_omega[str(t)]:5.2f}" for t in taus))
    (HERE / "kerr_results.json").write_text(json.dumps(out, indent=1))

    plt.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
        "font.family": "DejaVu Sans", "font.size": 10.5, "text.color": INK, "axes.edgecolor": GRID,
        "axes.labelcolor": INK2, "axes.titlesize": 11, "axes.titleweight": "bold", "axes.titlelocation": "left",
        "axes.titlepad": 10, "axes.spines.top": False, "axes.spines.right": False, "xtick.color": INK2,
        "ytick.color": INK2, "xtick.major.size": 0, "ytick.major.size": 0, "axes.grid": True,
        "grid.color": GRID, "grid.linewidth": 0.8, "lines.linewidth": 2, "lines.solid_capstyle": "round",
        "legend.frameon": False})
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(14.2, 4.5))
    aa = np.array(sorted(table))
    ax1.plot(aa, [abs(table[a][1]) for a in aa], color=BLUE, marker="o", ms=5, mec=SURFACE, mew=1.1)
    ax1.set(xlim=(0, 0.96), ylim=(0, 0.1), xlabel="remnant spin a/M", ylabel="|D|",
            title="Sensitivity of the mode to reflectivity")
    ax1.axvspan(0.66, 0.72, color=GRID, lw=0)
    ax1.annotate("observed\nremnants", (0.69, 0.092), ha="center", color=INK, fontsize=9)
    ax2.plot(aa, [np.degrees(np.angle(table[a][1])) for a in aa], color=BLUE, marker="o", ms=5, mec=SURFACE, mew=1.1)
    ax2.axvspan(0.66, 0.72, color=GRID, lw=0)
    ax2.set(xlim=(0, 0.96), ylim=(-90, 10), xlabel="remnant spin a/M", ylabel="phase of D, degrees",
            title="Direction of the shift")
    ax2.annotate("0°: shifts the frequency", (0.03, 4), color=INK, fontsize=9)
    ax2.annotate("−90°: shortens the ringing", (0.03, -87), color=INK, fontsize=9)
    for (name, c), col in zip(curves.items(), (BLUE, ORANGE)):
        ax3.plot(np.degrees(phases), np.minimum(c, 3), color=col, label=name)
    ax3.set(xlim=(0, 360), ylim=(0, 1.0), xticks=[0, 90, 180, 270, 360], xlabel="phase of the reflectivity, degrees",
            ylabel="90% upper limit on |R|", title="Limit on reflectivity, any phase")
    ax3.legend(loc="upper left", fontsize=9)
    fig.suptitle("Reflective horizon on a spinning black hole: response of the dominant ringdown mode",
                 x=0.008, ha="left", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.93), w_pad=2.5)
    fig.savefig(HERE / "figures" / "kerr_reflectivity.png", dpi=170)
