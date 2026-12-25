"""Diagnostic fit of the coherent T-B1 response to published data.

Governed by LIKELIHOOD_CONTRACT.md, which was committed before this script was first run
on observed values.  For each closure and data combination it profiles chi-square over
phi_i (baseline parameters re-minimised at every point), and reports the likelihood-ratio
statistic against s = 0, its boundary-corrected p-value, and the 95% upper limit.

Run with:  uv run python fit_response.py            (profiles)
           uv run python fit_response.py --bootstrap (null calibration, DESI + CMB, closure S)
"""

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"

import json
import multiprocessing as mp
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.stats import chi2 as chi2_dist

import model as M

D = M.D
HERE = Path(__file__).parent
COMBOS = [("DESI + CMB", None), ("DESI + CMB + Pantheon+", "pantheonplus"), ("DESI + CMB + Union3", "union3"),
          ("DESI + CMB + DES-SN5YR", "desy5"), ("DESI + CMB + DES-Dovekie", "dovekie")]
PHI = np.round(np.arange(0.0, 2.0001, 0.05), 2)
STEP = np.array([0.0003, 0.002, 0.01])
X0 = np.array([0.02242, 0.1173, 0.6828])


def total(x, phi, closure, sn, extension, data=None):
    wb, wc, h = x
    if not (0.015 < wb < 0.03 and 0.05 < wc < 0.2 and 0.5 < h < 0.9):
        return 1e30
    p = M.Prediction(wb, wc, h, s=phi * phi, closure=closure, extension=extension)
    if data is None:
        return sum(M.chi2_parts(p, sn).values())
    rb, rc = data[0] - p.bao(), data[1] - p.cmb()          # mock BAO and CMB vectors
    return float(rb @ D.BAO_ICOV @ rb + rc @ D.CMB_ICOV @ rc)


def baseline_fit(phi, closure, sn, extension, x0=X0, data=None, tol=1e-5):
    f = lambda v: total(v, phi, closure, sn, extension, data)
    simplex = np.vstack([x0] + [x0 + 0.5 * STEP[i] * np.eye(3)[i] for i in range(3)])
    r = minimize(f, x0, method="Nelder-Mead", options={"initial_simplex": simplex, "xatol": tol, "fatol": tol,
                                                        "maxiter": 3000})
    return r.x, r.fun


def profile_point(task):
    label, sn, closure, extension, phi = task
    x, c = baseline_fit(phi, closure, sn, extension)
    p = M.Prediction(*x, s=phi * phi, closure=closure, extension=extension)
    return {"combination": label, "closure": closure, "extension": extension, "phi_i": float(phi),
            "chi2": float(c), "x": x.tolist(), "H0_true": float(p.h0_true),
            "omega_m": float((x[0] + x[1] + M.OMNU_H2) / x[2] ** 2)}


def summarise(points):
    phi = np.array([p["phi_i"] for p in points])
    chi = np.array([p["chi2"] for p in points])
    i = int(chi.argmin())
    t = float(chi[0] - chi[i])
    p_value = 1.0 if t <= 0 else 0.5 * float(chi2_dist.sf(t, 1))        # Chernoff mixture at the boundary
    above = np.where((phi > phi[i]) & (chi > chi[i] + 2.71))[0]
    if len(above):
        j = above[0]
        limit = float(np.interp(chi[i] + 2.71, chi[j - 1:j + 1], phi[j - 1:j + 1]))
    else:
        limit = float("inf")
    return {"best_phi_i": float(phi[i]), "T": t, "p_boundary": p_value, "phi_i_95": limit,
            "s_95": limit**2, "chi2_null": float(chi[0]), "chi2_best": float(chi[i]),
            "H0_null": points[0]["H0_true"], "H0_at_best": points[i]["H0_true"],
            "H0_at_limit": float(np.interp(limit, phi, [p["H0_true"] for p in points])) if np.isfinite(limit) else None}


def bootstrap_one(seed):
    """One null mock (DESI + CMB, closure S): statistic T from the same profile procedure."""
    rng = np.random.default_rng(seed)
    x_null, _ = baseline_fit(0.0, "S", None, "frozen")
    p0 = M.Prediction(*x_null)
    mock = (rng.multivariate_normal(p0.bao(), np.linalg.inv(D.BAO_ICOV)),
            rng.multivariate_normal(p0.cmb(), np.linalg.inv(D.CMB_ICOV)))
    chi = [baseline_fit(phi, "S", None, "frozen", x0=x_null, data=mock, tol=1e-4)[1] for phi in PHI[::2]]
    return float(chi[0] - min(chi))


if __name__ == "__main__":
    workers = max(1, mp.cpu_count() - 1)
    with mp.Pool(workers) as pool:
        if "--bootstrap" in sys.argv:
            t = np.array(pool.map(bootstrap_one, range(1000, 1220), chunksize=1))
            out = {"n": len(t), "fraction_T_below_0.01": float((t < 0.01).mean()),
                   "quantiles": {q: float(np.quantile(t, q)) for q in (0.5, 0.9, 0.95, 0.99)},
                   "chernoff_expectation": {"fraction_zero": 0.5, "0.9": 1.642, "0.95": 2.706, "0.99": 5.412},
                   "T": t.tolist()}
            (HERE / "bootstrap_null.json").write_text(json.dumps(out, indent=1))
            print(json.dumps({k: v for k, v in out.items() if k != "T"}, indent=1))
        else:
            tasks = [(label, sn, c, "frozen", phi) for label, sn in COMBOS for c in "SAN" for phi in PHI]
            tasks += [(label, sn, c, "off", phi) for label, sn in (COMBOS[0], COMBOS[3]) for c in "SAN" for phi in PHI]
            pts = pool.map(profile_point, tasks, chunksize=2)
            groups = {}
            for p in pts:
                groups.setdefault((p["combination"], p["closure"], p["extension"]), []).append(p)
            out = []
            print(f"{'combination':26s} cl ext     chi2(s=0)  best phi_i     T     p    phi_i_95  s_95   H0: null  at limit")
            for (label, c, ext), g in groups.items():
                g.sort(key=lambda p: p["phi_i"])
                s = summarise(g)
                out.append({"combination": label, "closure": c, "extension": ext, **s, "profile": g})
                h_lim = f"{s['H0_at_limit']:.2f}" if s["H0_at_limit"] else "  -  "
                print(f"{label:26s} {c}  {ext:7s} {s['chi2_null']:9.3f}   {s['best_phi_i']:5.2f}    {s['T']:6.3f}  "
                      f"{s['p_boundary']:.3f}   {s['phi_i_95']:5.3f}   {s['s_95']:5.3f}   {s['H0_null']:.2f}    {h_lim}")
            (HERE / "fit_results.json").write_text(json.dumps(out, indent=1))
