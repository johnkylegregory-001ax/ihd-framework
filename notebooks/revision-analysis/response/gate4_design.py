"""Gate 4 (Revision 14.9 section 5): conditional identifiability of the T-B1 response, before data.

Uses survey covariances and redshifts only; no observed central values are read.  For each
closure and data combination it reports, under LCDM and IHD design fiducials:

    sigma(s)   conditional Fisher error on s = phi_i^2 after projecting out the baseline
               parameters (omega_b, omega_c, h) and the supernova magnitude
    s_95       the s at which the projected chi-square of the response direction reaches 2.71
               (expected one-sided 95% limit if the data follow the baseline)
    dH0        change in today's expansion rate at s_95, after the baseline re-adjusts

Run with:  uv run python gate4_design.py
"""

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"

import json
import multiprocessing as mp
from pathlib import Path

import numpy as np

import model as M

D = M.D
HERE = Path(__file__).parent

# Design fiducial: active registry of Revision 14.10 (H0, Omega_m0) with omega_b = 0.0224
H_FID = 0.678134755
WB_FID = 0.0224
WC_FID = 0.307546469 * H_FID**2 - WB_FID - M.OMNU_H2
FID = np.array([WB_FID, WC_FID, H_FID])
STEPS = np.array([2e-5, 2e-4, 1e-3])
S_GRID = np.concatenate([[0.01, 0.02, 0.05], np.arange(0.1, 4.01, 0.1)])
COMBOS = [("DESI + CMB", None), ("DESI + CMB + Pantheon+", "pantheonplus"), ("DESI + CMB + Union3", "union3"),
          ("DESI + CMB + DES-SN5YR", "desy5"), ("DESI + CMB + DES-Dovekie", "dovekie")]


def vector(theta, s, closure, base, sn, extension="frozen"):
    p = M.Prediction(*theta, s=s, closure=closure, base=base, extension=extension)
    parts = [p.bao(), p.cmb()]
    if sn:
        parts.append(p.sn_mu(D.supernovae(sn)))
    return np.concatenate(parts), p.h0_true


def weight(sn):
    blocks = [D.BAO_ICOV, D.CMB_ICOV]
    if sn:
        s = D.supernovae(sn)
        blocks.append(s.icov - np.outer(s.icov_one, s.icov_one) / s.norm)   # magnitude marginalised
    n = sum(b.shape[0] for b in blocks)
    w = np.zeros((n, n))
    i = 0
    for b in blocks:
        w[i:i + len(b), i:i + len(b)] = b
        i += len(b)
    return w


def design(task):
    label, sn, closure, base, extension = task
    w = weight(sn)
    m0, h0 = vector(FID, 0.0, closure, base, sn)
    jb = np.column_stack([(vector(FID + d, 0.0, closure, base, sn)[0] - vector(FID - d, 0.0, closure, base, sn)[0])
                          / (2 * d[i]) for i, d in enumerate(np.diag(STEPS))])
    fbb = jb.T @ w @ jb
    proj = lambda dm: float(dm @ w @ dm - (jb.T @ w @ dm) @ np.linalg.solve(fbb, jb.T @ w @ dm))
    shift = lambda dm: np.linalg.solve(fbb, jb.T @ w @ dm)        # baseline shift that absorbs dm

    eps = 0.01
    js = (vector(FID, eps, closure, base, sn, extension)[0] - m0) / eps
    sigma = 1.0 / np.sqrt(proj(js))
    rank = np.linalg.matrix_rank(fbb)

    chi, dh0 = [], []
    for s in S_GRID:
        ms, _ = vector(FID, s, closure, base, sn, extension)
        chi.append(proj(ms - m0))
        b_fit = FID + shift(m0 - ms)                              # baseline that best mimics the fiducial data
        dh0.append(M.Prediction(*b_fit, s=s, closure=closure, base=base, extension=extension).h0_true - h0)
    chi, dh0 = np.array(chi), np.array(dh0)
    s95 = float(np.interp(2.71, chi, S_GRID)) if chi.max() > 2.71 else float("inf")
    return {"combination": label, "closure": closure, "fiducial": base, "extension": extension,
            "baseline_rank": int(rank), "sigma_s": float(sigma), "s_95": s95,
            "phi_i_95": float(np.sqrt(s95)), "dH0_at_s95": float(np.interp(s95, S_GRID, dh0)),
            "projected_chi2": chi.tolist(), "dH0": dh0.tolist()}


if __name__ == "__main__":
    tasks = [(label, sn, c, base, "frozen") for label, sn in COMBOS for c in "SAN" for base in ("ihd", "lcdm")]
    tasks += [(label, sn, c, "ihd", "off") for label, sn in COMBOS[:1] + COMBOS[3:4] for c in "SAN"]
    with mp.Pool(max(1, mp.cpu_count() - 1)) as pool:
        rows = pool.map(design, tasks, chunksize=1)
    (HERE / "gate4_design.json").write_text(json.dumps({"fiducial": FID.tolist(), "s_grid": S_GRID.tolist(),
                                                        "rows": rows}, indent=1))
    print(f"{'combination':26s} cl fid   ext     rank  sigma(s)   s_95   phi_i_95  dH0(s_95) km/s/Mpc")
    for r in rows:
        print(f"{r['combination']:26s} {r['closure']}  {r['fiducial']:5s} {r['extension']:7s} {r['baseline_rank']}   "
              f"{r['sigma_s']:8.4f}  {r['s_95']:6.3f}   {r['phi_i_95']:6.3f}   {r['dH0_at_s95']:+8.3f}")
