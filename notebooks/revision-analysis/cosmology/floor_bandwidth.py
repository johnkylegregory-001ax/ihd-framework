"""Which bandwidth belongs to the floor's quantum, and what K then is.

A mode of frequency Omega with friction coefficient gamma supplied by bath oscillators between omega_1 and omega_2 has
(hbar = 1)

    E_0 = (1 / 2 pi) int_0^inf d nu  ln[ 1 + Omega^2 / nu^2 + g(nu) / nu ],
    g(nu) = (2 gamma / pi) [ arctan(omega_2 / nu) - arctan(omega_1 / nu) ].

Run with:  uv run python floor_bandwidth.py
"""

import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

HERE = Path(__file__).parent
L_X = 73.028468 - np.log(1.221804)
K_DATA, K_ERR = 1.396, 0.007


def e0(gamma, omega, w1, w2):
    def f(t):
        nu = np.exp(t)
        g = 2 * gamma / np.pi * (np.arctan(w2 / nu) - (np.arctan(w1 / nu) if w1 > 0 else 0.0))
        return nu * np.log1p(omega**2 / nu**2 + g / nu)
    marks = sorted({np.log(omega) - 30, np.log(omega) - 6, np.log(omega), np.log(max(w1, omega * 1e-9)), np.log(w2), np.log(w2) + 8, np.log(w2) + 40,
                    np.log(omega) + 6})
    grid = [marks[0]]
    for m in marks[1:]:
        n = max(1, int(np.ceil((m - grid[-1]) / 6.0)))
        grid += list(np.linspace(grid[-1], m, n + 1)[1:])
    return sum(quad(f, a, b, epsabs=0, epsrel=1e-11, limit=200)[0] for a, b in zip(grid[:-1], grid[1:])) / (2 * np.pi)


if __name__ == "__main__":
    out = {}
    print("1. A bath lying wholly above the mode: E_0 against the bath's own log-width L = ln(omega_2 / omega_1)   (Omega = 1)")
    print(f"   {'gamma':>6s}{'omega_1':>9s}{'L':>7s}{'E_0':>12s}{'E_0 - gamma L / 2 pi':>23s}")
    rows = []
    for gamma in (0.3, 3.0):
        for w1 in (1e2, 1e4):
            vals = []
            for L in (5.0, 20.0, L_X):
                v = e0(gamma, 1.0, w1, w1 * np.exp(L))
                vals.append(v - gamma * L / (2 * np.pi))
                rows.append({"gamma": gamma, "omega_1": w1, "L": L, "E0": v})
                print(f"   {gamma:6.1f}{w1:9.0e}{L:7.2f}{v:12.6f}{vals[-1]:23.6f}")
            print(f"      spread of the last column over L: {max(vals) - min(vals):.1e}")
    out["gapped"] = rows

    print("\n2. A bath that reaches down through the mode (omega_1 = 0): the logarithm is cut at the mode's own rates")
    for gamma in (0.3, 3.0):
        a, b = e0(gamma, 1.0, 0.0, 1e4), e0(gamma, 1.0, 0.0, 1e8)
        print(f"   gamma = {gamma}: E_0 = {a:.5f} at omega_2 = 1e4, {b:.5f} at 1e8; rise per e-fold {(b - a) / np.log(1e4):.6f} (gamma / 2 pi = {gamma / (2 * np.pi):.6f})")

    print("\n3. So for a band from the sky's quantum to the Planck energy the log is the band's width.  At the one-bit crossing L_x = %.4f" % L_X)
    print("   If the floor's quantum is that shift, E_*0 = (hbar gamma / 2 pi) L_x, and E_*0 = (3 K / 2) L_x hbar H_gamma,x, then K = gamma / (3 pi H_gamma,x):")
    need = 3 * np.pi * K_DATA
    print(f"   data: K = {K_DATA} +- {K_ERR}  <=>  gamma = ({need:.2f} +- {3 * np.pi * K_ERR:.2f}) H_gamma,x = ({need / 3:.3f} +- {np.pi * K_ERR:.3f}) x 3 H_gamma,x")
    for label, g in (("3 H_gamma,x: Hubble friction if the bath alone drove the expansion", 3.0), ("4 H_gamma,x: the rate at which the bath's energy density falls", 4.0),
                     ("2 pi x 2 H_gamma,x: the dressing rate 2 H_gamma as a cycle frequency", 4 * np.pi), ("4 pi^2 / 3 H_gamma,x", 4 * np.pi**2 / 3)):
        k = g / (3 * np.pi)
        print(f"   gamma = {label}: K = {k:.4f}  ({(k - K_DATA) / K_ERR:+.1f} sigma)")
    print(f"   full Hubble friction at the crossing, gamma = 3 H_x: K = K L_x / pi, which would need L_x = pi; L_x is {L_X:.2f}")

    print("\n4. For completeness: with the full Hubble friction (gamma = 3 H, Omega = sqrt 3 H), the bandwidth at which E_0 = E_*0 = 1.5 hbar H")
    om = np.sqrt(3.0)
    top = brentq(lambda w: e0(3.0, om, 0.0, w) - 1.5, 1.0, 50.0)
    lam = brentq(lambda x: e0(3.0, om, om * np.exp(-x / 2), om * np.exp(x / 2)) - 1.5, 0.05, 8.0)
    up = brentq(lambda x: e0(3.0, om, om, om * np.exp(x)) - 1.5, 0.05, 8.0)
    print(f"   bath from zero up to {top:.3f} H;  or a band centred on the mode {lam:.3f} e-folds ({lam / np.log(2):.2f} bits) wide;  or a band starting at the mode {up:.3f} e-folds ({up / np.log(2):.2f} bits) wide")
    print(f"   for comparison: accessible band at the crossing ln 2 = 0.693; no friction gives E_0 = {om / 2:.4f}")
    out["K_from_friction"] = {"needed_gamma_over_H_gamma": need, "bath_hubble_friction_K": 1 / np.pi}
    out["full_friction_bandwidth"] = {"top_over_H": top, "centred_efolds": lam, "above_efolds": up}
    (HERE / "floor_bandwidth.json").write_text(json.dumps(out, indent=1))
