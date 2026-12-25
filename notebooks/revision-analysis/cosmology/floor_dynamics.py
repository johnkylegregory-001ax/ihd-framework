"""Dynamics of the floor: the quantum effect that adds a rate quantum per e-fold.

Author, 2026-10-11: the gain is a quantum mechanical effect; the epoch is the one-bit crossing.

A mode with friction gamma that comes from a bath of bandwidth omega_D has ground-state energy
(Ford, Lewis and O'Connell 1988; Weiss, Quantum Dissipative Systems), hbar = 1,

    E_0 = (1 / 2 pi) int_0^inf d nu  ln[ 1 + (Omega^2 + nu g(nu)) / nu^2 ],     g(nu) = gamma omega_D / (nu + omega_D),

which is in closed form (1 / 2 pi) sum_i lambda_i ln(omega_D / lambda_i) with -lambda_i the three roots of
nu^3 + omega_D nu^2 + (Omega^2 + gamma omega_D) nu + Omega^2 omega_D.  For omega_D large it rises by gamma / 2 pi
for each e-fold of omega_D.

Run with:  uv run python floor_dynamics.py
"""

import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad

HERE = Path(__file__).parent
L_X = 73.028468 - np.log(1.221804)          # band at the one-bit crossing, hbar convention
K_DATA, K_ERR = 1.396, 0.007                # H_x / (L_x H_gamma,x), DESI + Planck (closure_proof.py)


def e0_numeric(gamma, omega, omega_d):
    f = lambda nu: np.log1p((omega**2 + nu * gamma * omega_d / (nu + omega_d)) / nu**2)
    cuts = [0, omega * 1e-3, omega, 10 * omega, omega_d, 1e3 * omega_d, np.inf]
    return sum(quad(f, a, b, epsabs=0, epsrel=1e-11, limit=400)[0] for a, b in zip(cuts[:-1], cuts[1:])) / (2 * np.pi)


def e0_closed(gamma, omega, omega_d):
    lam = -np.roots([1.0, omega_d, omega**2 + gamma * omega_d, omega**2 * omega_d]).astype(complex)
    return float(np.real(np.sum(lam * np.log(omega_d / lam))) / (2 * np.pi))


if __name__ == "__main__":
    out = {"check": []}
    print("1. Ground-state energy of a mode with friction: integral against closed form (units of Omega; hbar = 1)")
    print(f"   {'gamma':>7s}{'omega_D':>10s}{'integral':>12s}{'closed form':>13s}{'rise per e-fold of omega_D':>30s}{'gamma / 2 pi':>14s}")
    for gamma in (0.1, 1.0, np.sqrt(3.0), 3.0):
        for wd in (1e2, 1e4, 1e8):
            num = e0_numeric(gamma, 1.0, wd) if wd < 1e7 else float("nan")
            cl = e0_closed(gamma, 1.0, wd)
            slope = (e0_closed(gamma, 1.0, wd * np.e) - e0_closed(gamma, 1.0, wd / np.e)) / 2
            out["check"].append({"gamma": float(gamma), "omega_D": wd, "integral": num, "closed": cl, "slope": float(slope)})
            print(f"   {gamma:7.4f}{wd:10.0e}{num:12.6f}{cl:13.6f}{slope:30.6f}{gamma / (2 * np.pi):14.6f}")
    print(f"   no friction: {e0_closed(1e-12, 1.0, 1e4):.6f} (the zero-point energy 1/2)")

    print("\n2. The corpus's map mode at the one-bit crossing: friction 3 H, frequency sqrt(3) H (Rev 10.1 eq. 49)")
    roots = -np.roots([1.0, 3.0, 3.0])
    print(f"   decay rates / H: {roots[0]:.4f}, {roots[1]:.4f}; modulus {abs(roots[0]):.4f}")
    wd = 1e7
    slope = (e0_closed(3.0, np.sqrt(3.0), wd * np.e) - e0_closed(3.0, np.sqrt(3.0), wd / np.e)) / 2
    const = e0_closed(3.0, np.sqrt(3.0), wd) - 3 / (2 * np.pi) * np.log(wd / np.sqrt(3.0))
    print(f"   E_0 / (hbar H) = (3 / 2 pi) ln(omega_D / sqrt(3) H) + {const:.4f}   ((3 + sqrt(3) pi / 6) / 2 pi = {(3 + np.sqrt(3) * np.pi / 6) / (2 * np.pi):.4f});  rise per e-fold {slope:.5f} = 3 / 2 pi = {3 / (2 * np.pi):.5f}")

    print("\n3. What the closure needs, per e-fold of the band, at the crossing")
    need = 1.5 * K_DATA
    print(f"   E_*0 = (3/2) hbar H_x and H_x = K L_x H_gamma,x with K = {K_DATA} +- {K_ERR}:  E_*0 / (L_x hbar H_gamma,x) = {need:.4f} +- {1.5 * K_ERR:.4f}")
    print(f"   in temperature form k T_eps / (L_x hbar H_gamma,x) = {need / (4 * np.pi):.5f} +- {1.5 * K_ERR / (4 * np.pi):.5f}")
    got = 3 / (2 * np.pi)
    print(f"   the friction effect with the bath's own rate as the friction, gamma = 3 H_gamma,x: {got:.4f} per e-fold")
    print(f"   ratio needed / obtained = {need / got:.3f} +- {1.5 * K_ERR / got:.3f}   (4 pi^2 / 9 = {4 * np.pi**2 / 9:.3f})")
    print(f"   friction that would be needed: gamma = {2 * np.pi * need:.2f} H_gamma,x   (4 pi^2 / 3 = {4 * np.pi**2 / 3:.2f})")
    print(f"   the same effect on the map mode itself with the band as its bandwidth: E_0 = {(3 * L_X + 3 + np.sqrt(3) * np.pi / 6) / (2 * np.pi):.2f} hbar H_x"
          f" = {(3 * L_X + 3 + np.sqrt(3) * np.pi / 6) / (2 * np.pi) * K_DATA:.1f} L_x hbar H_gamma,x per e-fold of the band,"
          f" against E_*0 = 1.5 hbar H_x: ratio {(3 * L_X + 3 + np.sqrt(3) * np.pi / 6) / (2 * np.pi) / 1.5:.2f} (L_x / pi = {L_X / np.pi:.2f})")
    out["crossing"] = {"needed_per_efold": need, "friction_per_efold": got, "ratio": need / got}
    (HERE / "floor_dynamics.json").write_text(json.dumps(out, indent=1))
