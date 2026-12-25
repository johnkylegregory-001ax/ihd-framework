"""The candidate equation  eps_I = (pi^2/4) L^2 u_gamma : where pi^2/4 arises, and tests against data.

Author, 2026-10-11: pursue the candidate; the top of the band uses hbar for the whole corpus
(L = ln(T_P / T_gamma), superseding the formula of D14.4-1).

1. Representations of pi^2/4, checked numerically.
2. The DESI fits of Rev 15.4 redone with the new L.
3. The equation against data with nothing free but H0:
     BAO shape alone;  BAO with the sound horizon from standard early-universe physics and the BBN baryon density;
     the CMB's two tightest combinations;  all together.
   Rivals (12/5, sqrt 6, 5/2 and two variants of the candidate) are run through the same likelihoods.

Run with:  uv run python candidate_tests.py
"""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize, minimize_scalar  # noqa: F401

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parent / "desi"))
import fit_bao as fb                                           # noqa: E402
from normalisation import L_H, L_HBAR, RHO_100, T_GAMMA, U_GAMMA   # noqa: E402

fb.L_LOG = L_HBAR
C_KMS, OMEGA_R = fb.C_KMS, fb.OMEGA_R
OMEGA_NU = 0.06 / 93.14                                        # one 0.06 eV neutrino
BBN = (0.02218, 0.00055)                                       # baryon density used with DESI DR2
PLANCK_OB = 0.02237
PLANCK_MH3, PLANCK_MH2 = (0.09633, 0.00030), (0.1430, 0.0011)  # Planck 2018: Omega_m h^3 and Omega_m h^2
Z_STAR = 1089.92
CATALAN = 0.915965594177219


def r_drag(omega_m_h2, omega_b):
    """Sound horizon at the drag epoch, Mpc (Aubourg et al. 2015, eq. 16)."""
    return 55.154 * np.exp(-72.3 * (OMEGA_NU + 0.0006) ** 2) / ((omega_m_h2 - OMEGA_NU) ** 0.25351 * omega_b ** 0.12807)


def omega_m_of(c, h):
    alpha = c * L_HBAR**2 * U_GAMMA / (RHO_100 * h * h)
    delta = np.sqrt(alpha / (1 + alpha))
    return 1 - OMEGA_R - alpha * (1 - (np.arctanh(delta) + delta) / L_HBAR)


BAO = fb.DATASETS["BAO, all 13"]
_shape_cache = {}


def bao_shape(om):
    key = round(om, 7)
    if key not in _shape_cache:
        _shape_cache[key] = fb.shape(fb.e_ihd(om), BAO[0], BAO[1])
    return _shape_cache[key]


CINV = np.linalg.inv(BAO[3])


def chi2_bao_free_scale(om):
    s = bao_shape(om)
    a = (s @ CINV @ BAO[2]) / (s @ CINV @ s)
    r = BAO[2] - a * s
    return float(r @ CINV @ r)


def chi2_bao_bbn(om, h, omega_b):
    a = C_KMS / (100 * h * r_drag(om * h * h, omega_b))
    r = BAO[2] - a * bao_shape(om)
    return float(r @ CINV @ r) + ((omega_b - BBN[0]) / BBN[1]) ** 2


def dm_ihd(om, h):
    e = fb.e_ihd(om)
    pieces = [quad(lambda t: 1 / e(t), lo, hi, epsabs=0, epsrel=1e-8, limit=200)[0] for lo, hi in ((0, 3), (3, 30), (30, 300), (300, Z_STAR))]
    return sum(pieces) / h


def dm_lcdm(mh2, h):
    f = lambda t: 1 / np.sqrt(mh2 * (1 + t) ** 3 + OMEGA_R * h * h * (1 + t) ** 4 + h * h - mh2 - OMEGA_R * h * h)
    return sum(quad(f, lo, hi, epsabs=0, epsrel=1e-9, limit=200)[0] for lo, hi in ((0, 3), (3, 30), (30, 300), (300, Z_STAR)))


def chi2_cmb(om, h):
    """Planck's Omega_m h^3 (the acoustic angle) and Omega_m h^2, with the IHD distance mapped to the LCDM model of equal distance."""
    mh2 = om * h * h
    target = dm_ihd(om, h)
    h_eq = brentq(lambda x: dm_lcdm(mh2, x) - target, 0.5, 0.9, xtol=1e-9)
    return ((mh2 * h_eq - PLANCK_MH3[0]) / PLANCK_MH3[1]) ** 2 + ((mh2 - PLANCK_MH2[0]) / PLANCK_MH2[1]) ** 2


def interval(f, x0, fmin, lo, hi):
    return brentq(lambda x: f(x) - fmin - 1, lo, x0), brentq(lambda x: f(x) - fmin - 1, x0, hi)


if __name__ == "__main__":
    out = {}
    print("1. pi^2/4 =", f"{np.pi**2 / 4:.12f}")
    odd = np.arange(-200000, 200000) * 2 + 1
    reps = {
        "sum over all odd integers of 1/n^2 (4e5 terms)": float(np.sum(1.0 / odd.astype(float) ** 2)),
        "zeta(2) + eta(2) = int x [1/(e^x - 1) + 1/(e^x + 1)] dx": quad(lambda x: x / np.sinh(x) if x > 0 else 1.0, 0, 60)[0],
        "(2 pi)^2 int x / sinh(2 pi x) dx = (2 pi)^2 (1/24 + 1/48)": (2 * np.pi) ** 2 * quad(lambda x: x / np.sinh(2 * np.pi * x) if x > 0 else 1 / (2 * np.pi), 0, 12)[0],
        "[int sech(2u) du]^2, the corpus's weight 2r/A": (2 * quad(lambda u: 1 / np.cosh(2 * u), 0, 40)[0]) ** 2,
        "mean of (2u)^2 under sech(2u), 2u = ln(E_u/E_g)": 2 * quad(lambda u: 4 * u * u / np.cosh(2 * u), 0, 40)[0] / (2 * quad(lambda u: 1 / np.cosh(2 * u), 0, 40)[0]),
    }
    for k, v in reps.items():
        print(f"   {k:62s} {v:.10f}")
    terms = [2 / (2 * k + 1) ** 2 for k in range(6)]
    print("   the series, pair by pair (n and -n-1): " + ", ".join(f"{t:.4f}" for t in terms) + f"; share of the first pair {terms[0] / (np.pi**2 / 4):.4f}")
    kappa_ladder = 2 * sum(1 / ((n + 0.5) ** 2) for n in range(200000)) * 0.25
    print(f"   thermal ladder (n + 1/2) kappa: (kappa/2)^2 sum 1/omega_n^2 = {kappa_ladder:.8f}")
    pi_free = (L_HBAR / 2) ** 2 * quad(lambda x: x**3 / np.expm1(x), 0, 80)[0]
    print(f"   candidate without pi: (L/2)^2 int x^3/(e^x - 1) dx = {pi_free:.3f}; (pi^2/4) L^2 (pi^2/15) = {np.pi**4 / 60 * L_HBAR**2:.3f}; int |u| du over the support = L^2/4 = {L_HBAR**2 / 4:.3f}")
    out["representations"] = reps

    print("\n2. The DESI fits with hbar at the top of the band (L = %.6f; before: %.6f)" % (L_HBAR, L_H))
    out["desi_refit"] = {}
    for name, data in fb.DATASETS.items():
        if data[0].size < 3:
            continue
        new = fb.fit(fb.e_ihd, data)
        fb.L_LOG = L_H
        old = fb.fit(fb.e_ihd, data)
        fb.L_LOG = L_HBAR
        out["desi_refit"][name] = {"omega_m_hbar": new["omega_m"], "chi2_hbar": new["chi2"], "omega_m_h": old["omega_m"], "chi2_h": old["chi2"]}
        print(f"   {name:32s} Omega_m {old['omega_m']:.8f} -> {new['omega_m']:.8f}; chi2 {old['chi2']:.6f} -> {new['chi2']:.6f}; A {old['A']:.6f} -> {new['A']:.6f}")

    print("\n3. Against data.  Reference fits with Omega_m and H0 both free (IHD background):")
    free_shape = minimize_scalar(chi2_bao_free_scale, bounds=(0.2, 0.4), method="bounded", options={"xatol": 1e-8})
    ref_bbn = minimize(lambda p: chi2_bao_bbn(p[0], p[1], p[2]), [0.297, 0.685, BBN[0]], method="Nelder-Mead", options={"xatol": 1e-6, "fatol": 1e-8, "maxiter": 4000})
    prof = lambda h: minimize(lambda p: chi2_bao_bbn(p[0], h, p[1]), [0.297, BBN[0]], method="Nelder-Mead", options={"xatol": 1e-6, "fatol": 1e-8}).fun
    lo, hi = interval(prof, ref_bbn.x[1], ref_bbn.fun, 0.65, 0.72)
    print(f"   BAO shape: Omega_m = {free_shape.x:.4f}, chi2 = {free_shape.fun:.3f}")
    print(f"   BAO + BBN: Omega_m = {ref_bbn.x[0]:.4f}, H0 = {100 * ref_bbn.x[1]:.2f} (+{100 * (hi - ref_bbn.x[1]):.2f} / -{100 * (ref_bbn.x[1] - lo):.2f}), chi2 = {ref_bbn.fun:.3f}"
          f"   [DESI DR2 + BBN, flat LCDM: 68.51 +- 0.58]")
    ref_all = minimize(lambda p: chi2_bao_bbn(p[0], p[1], PLANCK_OB) - ((PLANCK_OB - BBN[0]) / BBN[1]) ** 2 + chi2_cmb(p[0], p[1]), [0.305, 0.68], method="Nelder-Mead",
                       options={"xatol": 1e-6, "fatol": 1e-7})
    print(f"   BAO + CMB: Omega_m = {ref_all.x[0]:.4f}, H0 = {100 * ref_all.x[1]:.2f}, chi2 = {ref_all.fun:.3f}   [DESI DR2 + CMB, flat LCDM: 0.3027, 68.17]")
    out["reference"] = {"bao_shape": [float(free_shape.x), float(free_shape.fun)], "bao_bbn": [float(v) for v in ref_bbn.x] + [float(ref_bbn.fun)],
                        "bao_cmb": [float(v) for v in ref_all.x] + [float(ref_all.fun)]}

    cands = (("12/5", 2.4), ("(pi L/2 - G)^2 / L^2", (np.pi * L_HBAR / 2 - CATALAN) ** 2 / L_HBAR**2), ("sqrt(6)", np.sqrt(6)),
             ("pi^2/4 - 1/L", np.pi**2 / 4 - 1 / L_HBAR), ("pi^2/4", np.pi**2 / 4), ("5/2", 2.5))
    print("\n   With eps_I = c L^2 u_gamma, H0 is the only free number.  Columns: H0 and chi2 increase over the free fit, for")
    print("   BAO + BBN;  CMB alone (two numbers, so chi2 itself);  BAO + CMB together.")
    print(f"   {'c':22s}{'value':>8s} | {'H0':>6s} {'+-':>5s} {'d chi2':>7s} | {'H0':>6s} {'chi2':>6s} | {'H0':>6s} {'Omega_m':>8s} {'d chi2':>7s}")
    out["candidates"] = {}
    for name, c in cands:
        f1 = lambda h: minimize_scalar(lambda ob: chi2_bao_bbn(omega_m_of(c, h), h, ob), bounds=(0.019, 0.026), method="bounded").fun
        r1 = minimize_scalar(f1, bounds=(0.64, 0.72), method="bounded", options={"xatol": 1e-6})
        lo, hi = interval(f1, r1.x, r1.fun, 0.62, 0.74)
        f2 = lambda h: chi2_cmb(omega_m_of(c, h), h)
        r2 = minimize_scalar(f2, bounds=(0.64, 0.72), method="bounded", options={"xatol": 1e-6})
        f3 = lambda h: chi2_bao_bbn(omega_m_of(c, h), h, PLANCK_OB) - ((PLANCK_OB - BBN[0]) / BBN[1]) ** 2 + chi2_cmb(omega_m_of(c, h), h)
        r3 = minimize_scalar(f3, bounds=(0.64, 0.72), method="bounded", options={"xatol": 1e-6})
        out["candidates"][name] = {"c": float(c), "bao_bbn": {"H0": 100 * r1.x, "sigma": 50 * (hi - lo), "dchi2": r1.fun - ref_bbn.fun},
                                   "cmb": {"H0": 100 * r2.x, "chi2": r2.fun},
                                   "bao_cmb": {"H0": 100 * r3.x, "omega_m": omega_m_of(c, r3.x), "dchi2": r3.fun - ref_all.fun}}
        print(f"   {name:22s}{c:8.4f} | {100 * r1.x:6.2f} {50 * (hi - lo):5.2f} {r1.fun - ref_bbn.fun:7.2f} | {100 * r2.x:6.2f} {r2.fun:6.2f} | {100 * r3.x:6.2f} {omega_m_of(c, r3.x):8.4f} {r3.fun - ref_all.fun:7.2f}")

    print("\n4. Read the other way: the temperature of the background the equation needs, for a given eps_I")
    for label, om, h in (("Planck 2018", 0.3153, 0.6736), ("DESI DR2 + CMB", 0.3027, 0.6817), ("registry", 0.307715, 0.678134755)):
        eps = (1 - om - OMEGA_R) / 0.9807 * RHO_100 * h * h
        t = T_GAMMA * (eps / (np.pi**2 / 4 * L_HBAR**2 * U_GAMMA)) ** 0.25
        print(f"   {label:16s}: T_gamma = {t:.4f} K   (measured 2.72548 +- 0.00057)")
    (HERE / "candidate_tests.json").write_text(json.dumps(out, indent=1, default=float))
