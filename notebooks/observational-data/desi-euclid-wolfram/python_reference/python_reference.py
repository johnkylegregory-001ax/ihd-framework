"""Python side of the Python-Mathematica cross-validation.

No paper-specific Python notebook exists yet for the DESI-Euclid archive (registry rows are
UNASSIGNED), so the Python reference is the repository's existing, frozen IHD code:
analysis/desi/fit_bao.py (Rev 15.4 bridge-corrected reproducer), analysis/cosmology/pb0_observables.py
(P-B0 growth) and the supernova likelihood of analysis/desi/de_fit.py.  This script only calls
those functions on an agreed set of inputs and writes python_reference.json; it changes nothing.

Run from the repository root:  uv run python Literature/DESI_Euclid_2026/Mathematica_Supplements/python_reference/python_reference.py
"""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize_scalar

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT / "analysis" / "desi"))
import fit_bao  # noqa: E402

OUT = Path(__file__).with_name("python_reference.json")
Z_GRID = [0.295, 0.51, 0.706, 0.934, 1.0, 1.321, 1.484, 2.0, 2.33]
H0_HIST = 67.777941
BRANCHES = {
    "hist": (0.307511457, 73.94740646),
    "bf154": (0.30138452, 73.94740646),
    "bf154_L161": (0.30138452, 73.028468),
}


def with_l(l):
    fit_bao.L_LOG = l


def background(om, l):
    with_l(l)
    e = fit_bao.e_ihd(om)
    rows = {}
    for z in Z_GRID:
        chi = fit_bao.shape(e, [z], ["DM"])[0]
        ez = e(z)
        rows[str(z)] = {"E": ez, "H_kms_Mpc": H0_HIST * ez, "chi": chi, "DH_over_cH0": 1.0 / ez,
                        "DM_Mpc": fit_bao.C_KMS / H0_HIST * chi, "DH_Mpc": fit_bao.C_KMS / H0_HIST / ez,
                        "FAP": chi * ez}
    return {"alpha_I": fit_bao.ihd_alpha(om), "rows": rows}


def lcdm_background(om):
    e = fit_bao.e_lcdm(om)
    return {str(z): {"E": e(z), "chi": fit_bao.shape(e, [z], ["DM"])[0]} for z in Z_GRID}


def chi2_sets(om, l):
    with_l(l)
    out = {}
    for name, data in fit_bao.DATASETS.items():
        c2, a = fit_bao.profiled_chi2(fit_bao.e_ihd(om), data)
        out[name] = {"chi2": c2, "A": a}
    return out


def fits(l):
    with_l(l)
    return {name: fit_bao.fit(fit_bao.e_ihd, data) for name, data in fit_bao.DATASETS.items()}


# -- supernovae (same estimator as analysis/desi/de_fit.py, Supernovae.chi2) ---------------------
def dovekie():
    sn = ROOT / "analysis/desi/data/sn/DES-Dovekie"
    t = np.genfromtxt(sn / "DES-Dovekie_HD.csv", names=True, delimiter=",")
    with np.load(sn / "covtot_inv_000.npz") as f:
        n, packed = int(f["nsn"][0]), f["cov"].astype(float)
    icov = np.zeros((n, n))
    icov[np.triu_indices(n)] = packed
    icov = icov + icov.T - np.diag(np.diag(icov))
    return t, icov


def sn_chi2(t, icov, keep, om, l):
    with_l(l)
    e = fit_bao.e_ihd(om)
    z, zh, mu = t["zHD"][keep], t["zHEL"][keep], t["MU"][keep]
    zs = np.unique(z)
    from scipy.integrate import quad
    chi = {}
    order = np.sort(zs)
    acc, prev = 0.0, 0.0
    for zz in order:
        acc += quad(lambda x: 1.0 / e(x), prev, zz, epsabs=1e-12, epsrel=1e-12)[0]
        chi[zz] = acc
        prev = zz
    dm = np.array([chi[v] for v in z])
    d = mu - (5.0 * np.log10((1.0 + zh) * dm) + 25.0)
    one = icov.sum(axis=1)
    return float(d @ icov @ d - (one @ d) ** 2 / one.sum())


def main():
    out = {"source_code": {"fit_bao": "analysis/desi/fit_bao.py", "growth": "analysis/cosmology/pb0_observables.py",
                           "sn": "analysis/desi/de_fit.py (Supernovae.chi2)"},
           "z_grid": Z_GRID, "H0_hist": H0_HIST, "background": {}, "chi2": {}, "fits": {}}
    for k, (om, l) in BRANCHES.items():
        out["background"][k] = background(om, l)
        out["chi2"][k] = chi2_sets(om, l)
    out["lcdm_background_bf154"] = lcdm_background(0.30138452)
    out["fits"]["L_hist"] = fits(73.94740646)
    out["fits"]["L_rev161"] = fits(73.028468)
    with_l(73.94740646)

    t, icov = dovekie()
    des = t["IDSURVEY"] == 10
    cov = np.linalg.inv(icov)
    icov_des = np.linalg.inv(cov[np.ix_(des, des)])
    full = np.ones(len(t), bool)
    sn = {"n_full": int(full.sum()), "n_des": int(des.sum())}
    for tag, (keep, ic) in {"full": (full, icov), "des_only": (des, icov_des)}.items():
        sn[tag] = {"chi2_at_hist": sn_chi2(t, ic, keep, 0.307511457, 73.94740646)}
        f = lambda om: sn_chi2(t, ic, keep, om, 73.94740646)
        r = minimize_scalar(f, bounds=(0.1, 0.6), method="bounded", options={"xatol": 1e-7})
        lo = brentq(lambda v: f(v) - r.fun - 1.0, 0.05, r.x)
        hi = brentq(lambda v: f(v) - r.fun - 1.0, r.x, 0.8)
        sn[tag].update({"omega_m": r.x, "chi2_min": r.fun, "interval": [lo, hi]})
    out["supernovae_dovekie"] = sn

    sys.path.insert(0, str(ROOT / "analysis" / "cosmology"))
    import pb0_observables as pb0  # noqa: E402  (runs its module-level computation at OM = 0.30138452)
    zg = pb0.z_grid
    out["growth_pb0"] = {"omega_m": pb0.OM, "rows": {str(z): {
        "D": float(np.interp(z, zg[::-1], pb0.d_i[::-1])), "f": float(np.interp(z, zg[::-1], pb0.f_i_growth[::-1])),
        "D_over_DLCDM": float(np.interp(z, zg[::-1], (pb0.d_i / pb0.d_l)[::-1]))} for z in (0.0, 0.3, 0.5, 1.0, 2.0)}}
    OUT.write_text(json.dumps(out, indent=1))
    print("wrote", OUT)


if __name__ == "__main__":
    main()
