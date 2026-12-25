"""Fit LCDM, the IHD background and w0wa to DESI BAO + CMB prior + supernovae.

Step 1 fits the three models to each data combination.
Step 2 profiles chi-square over the (w0, wa) plane for the supernova combinations.
Uses all but one CPU core.  Run with:  uv run python run_de_fit.py
"""

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"          # one thread per worker process; parallelism comes from the pool

import json
import multiprocessing as mp
import sys
import time
from pathlib import Path

import numpy as np

import de_fit as D

HERE = Path(__file__).parent
COMBOS = [("DESI + CMB", None), ("DESI + CMB + Pantheon+", "pantheonplus"),
          ("DESI + CMB + Union3", "union3"), ("DESI + CMB + DES-SN5YR", "desy5"),
          ("DESI + CMB + DES-Dovekie", "dovekie")]
W0 = np.linspace(-1.20, -0.30, 31)
WA = np.linspace(-2.40, 0.60, 31)
OMNU_H2 = 0.06 / 93.14


def _fit(task):
    model, sn = task
    x, c = D.fit(model, sn)
    return model, sn, x.tolist(), c, D.chi2_parts(model, x, sn)


def _profile(task):
    sn, w0, wa, x0 = task
    if w0 + wa >= 0:
        return np.nan
    return D.fit("w0wa", sn, x0=x0, fixed=np.array([w0, wa]), quick=True)[1]


def ihd_cpl(x):
    """Least-squares w0 + wa (1 - a) description of the IHD sector over 0 < z < 2.33."""
    lna, w, _, alpha = D.ihd_sector(*x[:3])
    a = np.exp(lna)
    m = a > 1.0 / 3.33
    coef = np.polyfit(1.0 - a[m], w[m], 1)
    return float(coef[1]), float(coef[0]), float(w[-1]), float(alpha)


if __name__ == "__main__":
    t0 = time.time()
    workers = max(1, mp.cpu_count() - 1)
    out = {"combinations": {}, "grid": {"w0": W0.tolist(), "wa": WA.tolist()}}
    saved = HERE / "de_results.json"
    with mp.Pool(workers) as pool:
        if "--grid-only" in sys.argv and saved.exists():
            prev = json.loads(saved.read_text())["combinations"]
            fits = [(m, sn, prev[label][k]["x"], prev[label][k]["chi2"], prev[label][k]["parts"])
                    for label, sn in COMBOS for m, k in (("lcdm", "LCDM"), ("ihd", "IHD"), ("w0wa", "w0wa"))]
        else:
            fits = pool.map(_fit, [(m, sn) for _, sn in COMBOS for m in ("lcdm", "ihd", "w0wa")], chunksize=1)
        best = {(m, sn): (x, c, parts) for m, sn, x, c, parts in fits}
        for label, sn in COMBOS:
            (xl, cl, pl), (xi, ci, pi), (xw, cw, pw) = (best[(m, sn)] for m in ("lcdm", "ihd", "w0wa"))
            om = lambda x: (x[0] + x[1] + OMNU_H2) / x[2] ** 2
            w0i, wai, wi0, alpha = ihd_cpl(xi)
            out["combinations"][label] = {
                "LCDM": {"x": list(xl), "chi2": cl, "parts": pl, "omega_m": om(xl), "H0": 100 * xl[2]},
                "IHD": {"x": list(xi), "chi2": ci, "parts": pi, "omega_m": om(xi), "H0": 100 * xi[2], "alpha_I": alpha,
                        "w_today": wi0, "cpl_equivalent": [w0i, wai]},
                "w0wa": {"x": list(xw), "chi2": cw, "parts": pw, "omega_m": om(xw), "H0": 100 * xw[2], "w0": xw[3], "wa": xw[4]},
                "chi2_IHD_minus_LCDM": ci - cl,
                "chi2_w0wa_minus_LCDM": cw - cl,
                "chi2_w0wa_minus_IHD": cw - ci,
                "sigma_w0wa_over_LCDM": D.n_sigma(cl - cw),
                "sigma_w0wa_over_IHD": D.n_sigma(ci - cw),
            }
            r = out["combinations"][label]
            print(f"{label:28s} chi2  LCDM {cl:10.3f}  IHD {ci:10.3f}  w0wa {cw:10.3f} | IHD-LCDM {ci - cl:+.3f} | "
                  f"w0wa-LCDM {cw - cl:+.2f} ({r['sigma_w0wa_over_LCDM']:.2f}s)  w0wa-IHD {cw - ci:+.2f} "
                  f"({r['sigma_w0wa_over_IHD']:.2f}s) | w0 {xw[3]:+.3f} wa {xw[4]:+.3f}", flush=True)
        (HERE / "de_results.json").write_text(json.dumps(out, indent=2))
        print(f"fits done in {time.time() - t0:.0f}s", flush=True)

        if "--no-grid" not in sys.argv:
            for label, sn in COMBOS[1:]:
                x0 = best[("lcdm", sn)][0]
                tasks = [(sn, w0, wa, x0) for wa in WA for w0 in W0]
                chi = np.array(pool.map(_profile, tasks, chunksize=8)).reshape(len(WA), len(W0))
                out["combinations"][label]["profile_chi2"] = chi.tolist()
                (HERE / "de_results.json").write_text(json.dumps(out, indent=2))
                print(f"profile {label} done at {time.time() - t0:.0f}s; grid min {np.nanmin(chi):.3f}", flush=True)
