import json, sys, numpy as np
sys.path.insert(0, "src")
import pandas as pd
from gate4 import (PRIMARY_DOMAIN, load_fig2e, load_n1d_mapping, K_of_y, y_from_K)
from wei_replication import RECOIL_ENERGY_NK

def data(T):
    f = pd.read_csv(f"data/processed/wei_2026/fig2b_epsilon_ntotal__t_{T}nk.csv").sort_values("n_avg")
    nt = f["n_avg"].to_numpy()
    fe = load_fig2e()
    if T in fe and len(fe[T]) == len(nt):
        n = fe[T]
    else:
        g, c = load_n1d_mapping(); n = np.interp(nt, g, c)
    return n, f["ε_avg"].to_numpy(), f["ε_err"].to_numpy()

def wquad(x, y, w):
    A = np.vstack([np.ones_like(x), x, x*x]).T
    W = np.diag(w)
    return np.linalg.solve(A.T@W@A, A.T@W@y)

def K_tangent(n, e, sig, T):
    w = 1.0/sig**2
    c0, c1, c2 = wquad(n, e, w)
    ep = c1 + 2*c2*n                 # local derivative
    tang = e - n*ep                  # tangent intercept AT each point
    return 2.0*tang*RECOIL_ENERGY_NK/T, (c0, c1, c2)

def K_secant(n, e, sig, T):
    w = 1.0/sig**2
    A = np.vstack([np.ones_like(n), n]).T
    W = np.diag(w)
    a, b = np.linalg.solve(A.T@W@A, A.T@W@e)
    return 2.0*a*RECOIL_ENERGY_NK/T

rng = np.random.default_rng(20260904)
NDRAW = 2000
rows = []
print(f"{'T':>6} {'Ksec':>7} {'Ktan_lo':>8} {'Ktan_hi':>8} {'sigK':>7} {'mono?':>6} {'Nrange':>16}")
for T in PRIMARY_DOMAIN:
    n, e, s = data(T)
    Ks = K_secant(n, e, s, T)
    Kt, _ = K_tangent(n, e, s, T)
    mono = bool(np.all(np.diff(Kt) < 0))
    draws = np.empty((NDRAW, len(n)))
    for i in range(NDRAW):
        draws[i] = K_tangent(n, e + rng.normal(0, s), s, T)[0]
    sig = float(np.median(draws.std(axis=0)))
    rows.append(dict(T=int(T), K_secant=round(float(Ks),4),
                     K_tangent_min=round(float(Kt.min()),4),
                     K_tangent_max=round(float(Kt.max()),4),
                     sigma_K=round(sig,4),
                     monotone_decreasing=mono,
                     N_1D_range=[round(float(n.min()),2), round(float(n.max()),2)]))
    print(f"{T:>6} {Ks:>7.4f} {Kt.min():>8.4f} {Kt.max():>8.4f} {sig:>7.4f} {str(mono):>6} "
          f"[{n.min():>6.2f},{n.max():>6.2f}]")

# ---- model-side: how big is the secant-tangent bias, with no noise at all?
print()
print("MODEL-SIDE BIAS (noise-free): eps(y) = (a/4)y + F(y)/2, fitted over the")
print("data's own y-window, secant intercept vs true tangent K at y_mid")
from gate4 import _F, _F_prime
def bias(y_lo, y_hi, alpha, npts=8):
    y = np.linspace(y_lo, y_hi, npts)
    f = (alpha/4)*y + np.array([_F(v) for v in y])/2
    A = np.vstack([np.ones_like(y), y]).T
    a, b = np.linalg.lstsq(A, f, rcond=None)[0]
    ymid = 0.5*(y_lo+y_hi)
    return 2*a, K_of_y(ymid), 2*a - K_of_y(ymid)
print(f"{'y window':>18} {'2a(secant)':>11} {'K(y_mid)':>9} {'bias':>8}")
for (lo,hi) in [(0.5,3.0),(1.0,6.0),(2.0,12.0),(5.0,30.0),(0.05,0.3)]:
    s_, k_, d_ = bias(lo, hi, 0.5)
    print(f"[{lo:>6.2f},{hi:>6.2f}] {s_:>11.4f} {k_:>9.4f} {d_:>8.4f}")

json.dump(rows, open("/tmp/tangent_rows.json","w"), indent=2)
