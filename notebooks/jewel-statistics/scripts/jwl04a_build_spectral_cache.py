"""Build Omega_J(u;T) and the saddle diagnostics on a T sweep. Writes an npz cache."""
import sys, json, time
sys.path.insert(0, "src")
import numpy as np, pandas as pd
from spectral_saddle import (spectral_density, canonical_weights, log_omega_derivative,
                             find_saddles, accessible_fractions, level_set_geometry)
from gate4 import PRIMARY_DOMAIN, load_fig2e, load_n1d_mapping

def n1d_mean(T):
    f = pd.read_csv(f"data/processed/wei_2026/fig2b_epsilon_ntotal__t_{T}nk.csv")
    nt = np.sort(f["n_avg"].to_numpy()); fe = load_fig2e()
    if T in fe and len(fe[T]) == len(nt): return float(np.mean(fe[T]))
    g, c = load_n1d_mapping(); return float(np.mean(np.interp(nt, g, c)))

ANCHOR_T = np.array(PRIMARY_DOMAIN, float)
ANCHOR_N = np.array([n1d_mean(int(T)) for T in ANCHOR_T])
# Dense sweep 600-1800 nK as requested. N_1D for interpolated temperatures comes
# from a linear interpolation of the measured series means -- stated, not fitted.
DENSE = np.arange(600.0, 1801.0, 50.0)
T_ALL = np.unique(np.concatenate([ANCHOR_T, DENSE]))
N_ALL = np.interp(T_ALL, ANCHOR_T, ANCHOR_N)

U = np.geomspace(1e-3, 30.0, 700)   # log-spaced: the small-u limit is where the action is decided
rows, omega_occ, omega_dos = [], [], []
t0 = time.time()
for T, N in zip(T_ALL, N_ALL):
    sd = spectral_density(T, N, U)
    P, Z = canonical_weights(U, sd.omega_occ)
    ly, d1, d2 = log_omega_derivative(U, sd.omega_occ)
    saddles = find_saddles(U, d1, d2, ly)
    frac = accessible_fractions(U, sd.omega_occ, P)
    geo = level_set_geometry(T, N)

    from spectral_saddle import omega_is_monotone_decreasing
    peaks = [float(U[i]) for i in range(1, len(U) - 1)
             if P[i] > P[i - 1] and P[i] > P[i + 1]]
    omega_occ.append(sd.omega_occ); omega_dos.append(sd.omega_dos)
    rows.append({
        "T_nK": float(T), "n_1d": float(N), "mu": sd.mu, "T_reduced": sd.T_reduced,
        "is_anchor": bool(T in ANCHOR_T),
        "u_star": float(U[int(np.argmax(P))]),
        "P_max": float(P.max()),
        "secondary_maxima": peaks,
        "n_saddles": len(saddles), "saddles": saddles,
        "d_lnOmega_du_min": float(d1.min()), "d_lnOmega_du_max": float(d1.max()),
        "omega_monotone_decreasing": omega_is_monotone_decreasing(sd.omega_occ),
        "Phi_2nd_min": float(min([s["Phi_2nd"] for s in saddles])) if saddles else None,
        **frac, **{f"geo_{k}": v for k, v in geo.items() if k != "T_nK"},
    })
    print(f"  T={T:>6.0f}  u*={rows[-1]['u_star']:.3f}  f_acc={frac['f_acc_geometric']:.4f} "
          f"f_u<1={frac['f_u_below_1']:.4f}  d1 in [{d1.min():.3f},{d1.max():.3f}]  "
          f"saddles={len(saddles)}", flush=True)

np.savez_compressed("outputs/tables/JWL_04A_spectral_cache.npz",
                    u=U, T=T_ALL, n_1d=N_ALL,
                    omega_occ=np.array(omega_occ), omega_dos=np.array(omega_dos))
pd.DataFrame([{k: v for k, v in r.items() if not isinstance(v, list)} for r in rows]) \
  .to_csv("outputs/tables/JWL_04A_saddle_sweep.csv", index=False)
json.dump(rows, open("outputs/logs/JWL_04A_saddle_sweep.json", "w"), indent=2, default=str)
print(f"\n{len(T_ALL)} temperatures in {time.time()-t0:.0f}s")
print("total saddles found across the sweep:", sum(r["n_saddles"] for r in rows))
