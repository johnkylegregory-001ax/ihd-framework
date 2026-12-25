"""Fit flat LCDM and the IHD background to the same DESI DR2 distance data.

Reproduces the IHD-conditioned fits of Revision 15 / 15.4 and runs flat LCDM
through the identical likelihood, so the chi-square difference is like for like.
Both models have the same two free parameters: Omega_m and the ruler scale
A = c / (H0 r_d), which is profiled analytically.

Run with:  uv run python fit_bao.py
"""

import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar

HERE = Path(__file__).parent
OMEGA_R = 9.0e-5            # radiation density used throughout the corpus
L_LOG = 73.94740646         # Revision 14.4, ln[sqrt(2 pi) T_P / T_gamma]
C_KMS = 299792.458

# -- data ---------------------------------------------------------------------
rows = [ln.split() for ln in (HERE / "data/desi_gaussian_bao_ALL_GCcomb_mean.txt").read_text().splitlines()
        if ln.strip() and not ln.startswith("#")]
Z_BAO = np.array([float(r[0]) for r in rows])
D_BAO = np.array([float(r[1]) for r in rows])
Q_BAO = [r[2].split("_")[0] for r in rows]          # DV, DM or DH
C_BAO = np.loadtxt(HERE / "data/desi_gaussian_bao_ALL_GCcomb_cov.txt")

# DESI DR2 Lyman-alpha full-shape / Alcock-Paczynski measurement at z_eff = 2.33
# (values as quoted in Revision 15, section 9.3)
Z_LYA, Q_LYA = np.array([2.33, 2.33]), ["DM", "DH"]
D_LYA = np.array([39.32, 8.600])
_s, _rho = np.array([0.33, 0.066]), 0.225
C_LYA = np.array([[_s[0]**2, _rho * _s[0] * _s[1]], [_rho * _s[0] * _s[1], _s[1]**2]])

low = Z_BAO < 2.0
DATASETS = {
    "BAO, all 13": (Z_BAO, Q_BAO, D_BAO, C_BAO),
    "Low-z BAO, 11": (Z_BAO[low], [q for q, k in zip(Q_BAO, low) if k], D_BAO[low], C_BAO[np.ix_(low, low)]),
    "Lya full-shape, 2": (Z_LYA, Q_LYA, D_LYA, C_LYA),
    "Low-z BAO + Lya full-shape, 13": (
        np.concatenate([Z_BAO[low], Z_LYA]),
        [q for q, k in zip(Q_BAO, low) if k] + Q_LYA,
        np.concatenate([D_BAO[low], D_LYA]),
        np.block([[C_BAO[np.ix_(low, low)], np.zeros((low.sum(), 2))],
                  [np.zeros((2, low.sum())), C_LYA]]),
    ),
}


# -- expansion laws -----------------------------------------------------------
def e_lcdm(om):
    return lambda z: np.sqrt(om * (1 + z)**3 + OMEGA_R * (1 + z)**4 + 1.0 - om - OMEGA_R)


def f_i(delta):
    return 1.0 - (np.arctanh(delta) + delta) / L_LOG


def ihd_alpha(om):
    """Present-day normalisation: 1 - Om - Or = alpha F_I(sqrt(alpha / (1 + alpha)))."""
    g = lambda a: a * f_i(np.sqrt(a / (1.0 + a))) - (1.0 - om - OMEGA_R)
    return brentq(g, 1e-6, 5.0, xtol=1e-14)


def e_ihd(om):
    """Implicit IHD background (Revision 15.4, bridge-corrected)."""
    alpha = ihd_alpha(om)

    def e(z):
        base = om * (1 + z)**3 + OMEGA_R * (1 + z)**4
        g = lambda e2: base + alpha * f_i(np.sqrt(alpha / (alpha + e2))) - e2
        return np.sqrt(brentq(g, base, base + 2.0 * alpha + 1.0, xtol=1e-13))

    return e


# -- likelihood ---------------------------------------------------------------
def shape(efunc, z, q):
    """Model vector divided by the ruler scale A."""
    chi = {zz: quad(lambda t: 1.0 / efunc(t), 0.0, zz, epsabs=1e-11, epsrel=1e-11)[0] for zz in set(z)}
    out = []
    for zz, qq in zip(z, q):
        e = efunc(zz)
        out.append({"DM": chi[zz], "DH": 1.0 / e, "DV": (zz * chi[zz]**2 / e) ** (1.0 / 3.0)}[qq])
    return np.array(out)


def profiled_chi2(efunc, data):
    z, q, d, cov = data
    s = shape(efunc, z, q)
    ci = np.linalg.inv(cov)
    a = (s @ ci @ d) / (s @ ci @ s)
    r = d - a * s
    return r @ ci @ r, a


def fit(model, data):
    f = lambda om: profiled_chi2(model(om), data)[0]
    res = minimize_scalar(f, bounds=(0.15, 0.50), method="bounded", options={"xatol": 1e-11})
    om, chi2 = res.x, res.fun
    lo = brentq(lambda v: f(v) - chi2 - 1.0, 0.15, om)
    hi = brentq(lambda v: f(v) - chi2 - 1.0, om, 0.50)
    a = profiled_chi2(model(om), data)[1]
    return {"omega_m": om, "interval": [lo, hi], "chi2": chi2, "A": a, "h_rd_Mpc": C_KMS / (100.0 * a)}


if __name__ == "__main__":
    out = {}
    for name, data in DATASETS.items():
        ihd, lcdm = fit(e_ihd, data), fit(e_lcdm, data)
        out[name] = {"n_points": len(data[0]), "IHD": ihd, "LCDM": lcdm,
                     "delta_chi2_IHD_minus_LCDM": ihd["chi2"] - lcdm["chi2"]}
        print(f"\n{name}")
        for tag, r in (("IHD ", ihd), ("LCDM", lcdm)):
            print(f"  {tag}  Om = {r['omega_m']:.8f}  [{r['interval'][0]:.8f}, {r['interval'][1]:.8f}]"
                  f"  chi2 = {r['chi2']:.8f}  A = {r['A']:.8f}  h r_d = {r['h_rd_Mpc']:.4f}")
        print(f"  chi2(IHD) - chi2(LCDM) = {ihd['chi2'] - lcdm['chi2']:+.5f}")

    # how different are the two backgrounds at the same Omega_m?
    om = out["Low-z BAO + Lya full-shape, 13"]["IHD"]["omega_m"]
    zs = np.linspace(0.0, 3.0, 301)
    ei, el = e_ihd(om), e_lcdm(om)
    dev = np.array([ei(z) / el(z) - 1.0 for z in zs])
    alpha = ihd_alpha(om)
    out["background_difference"] = {
        "omega_m": om, "alpha_I": alpha, "delta_0": float(np.sqrt(alpha / (1 + alpha))),
        "max_abs_fractional_H_difference_0_to_3": float(np.abs(dev).max()),
        "at_z": float(zs[np.abs(dev).argmax()]),
    }
    print("\nbackground:", json.dumps(out["background_difference"], indent=2))
    (HERE / "results.json").write_text(json.dumps(out, indent=2))
