"""Reflectivity limits once depth, sign and clock are declared.

kerr_bound.py limits an asymptotic reflectivity R with phases referred to r* = 0.  A layer at
depth d (r* = -d) with local reflectivity r has  R = r e^{2 i k d},  k = omega - m Omega_H, so
|R| = |r| e^{2 |Im omega| d} and the phase turns by 2 Re(k) d.  This script restates the
limits for

  1. a layer at depth d, any phase and real positive r;
  2. the single-pole kernel R0 / (1 - i k tau) with either sign of R0, including the
     surface-gravity clock tau = 1 / kappa.

The first-order map delta omega = D R is used throughout.  It degrades as 2 d |delta omega|
approaches 1 (see layer.py), so the depth table is indicative beyond d of about 10.

Run with:  uv run python layer_bound.py
"""

import json
from pathlib import Path

import numpy as np

from kerr_bound import DATA, upper_limit

HERE = Path(__file__).parent
KERR = json.loads((HERE / "kerr_results.json").read_text())["response"]


def coefficient(spin):
    r = KERR[str(spin)]
    return complex(*r["omega"]), complex(*r["D"]), complex(*r["k_horizon_frame"])


def surface_gravity(spin):
    root = np.sqrt(1.0 - spin * spin)
    return root / (2.0 * (1.0 + root))


if __name__ == "__main__":
    phases = np.linspace(0.0, 2 * np.pi, 361)
    out = {}
    for name, d in DATA.items():
        w0, dd, k = coefficient(d["spin"])
        kappa = surface_gravity(d["spin"])
        any_phase = max(upper_limit(dd * np.exp(1j * ph), w0, d)[0] for ph in phases)
        res = {"spin": d["spin"], "inverse_surface_gravity": 1.0 / kappa, "any_phase_limit_on_abs_R": any_phase,
               "phase_turn_per_unit_depth_rad": 2 * k.real, "depth": {}, "kernel": {}}
        print(f"\n{name}  (spin {d['spin']}, 1/kappa = {1 / kappa:.3f}, any-phase limit on |R| = {any_phase:.2f})")
        print("   layer at depth d:        d =    0      5     10     15")
        amp = [np.exp(-2 * abs(k.imag) * x) for x in (0, 5, 10, 15)]
        real = [upper_limit(dd * np.exp(2j * k * x), w0, d)[0] for x in (0, 5, 10, 15)]
        print("   |r|, any phase         " + "  ".join(f"{any_phase * a:5.2f}" for a in amp))
        print("   r real and positive    " + "  ".join(f"{v:5.2f}" for v in real))
        for x, a, v in zip((0, 5, 10, 15), amp, real):
            res["depth"][str(x)] = {"abs_r_any_phase": any_phase * a, "r_real_positive": v, "amplification": 1 / a}
        print("   single-pole kernel at the reference depth, 90% limit on |R0|   (best fit, chi-square penalty of zero)")
        for label, tau in (("0", 0.0), ("2", 2.0), ("4", 4.0), ("1/kappa", 1.0 / kappa), ("8", 8.0)):
            row = {}
            for sign in (+1, -1):
                lim, best, pen = upper_limit(sign * dd / (1.0 - 1j * k * tau), w0, d)
                row["positive" if sign > 0 else "negative"] = {"limit": lim, "best_fit": best, "chi2_penalty_of_zero": pen}
            res["kernel"][label] = row
            p, n = row["positive"], row["negative"]
            print(f"      tau = {label:8s}  R0 > 0: {p['limit']:5.2f} ({p['best_fit']:.2f}, {p['chi2_penalty_of_zero']:.2f})"
                  f"     R0 < 0: {n['limit']:5.2f} ({n['best_fit']:.2f}, {n['chi2_penalty_of_zero']:.2f})")
        out[name] = res
    (HERE / "layer_bound.json").write_text(json.dumps(out, indent=1))
