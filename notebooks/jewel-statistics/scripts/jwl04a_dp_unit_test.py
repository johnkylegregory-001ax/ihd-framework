"""Unit test gate for the exclusion DP: Omega_1,DP must reproduce the continuum.

Both resolutions are refined TOGETHER. Refining the energy binning alone stalls
at a floor set by the underlying TBA momentum grid -- and because eps_D is a
DERIVATIVE test, a stalled floor differentiated on an ever finer grid makes
eps_D get WORSE with refinement, which is what the first sweep showed.
"""
import sys, json
sys.path.insert(0, "src")
import numpy as np, pandas as pd
import multipair_counting as mc
from spectral_saddle import spectral_density, local_exponent
from gate4 import load_fig2e, load_n1d_mapping

def n1d(T):
    f = pd.read_csv(f"data/processed/wei_2026/fig2b_epsilon_ntotal__t_{T}nk.csv")
    nt = np.sort(f["n_avg"].to_numpy()); fe = load_fig2e()
    return (float(np.mean(fe[T])) if (T in fe and len(fe[T]) == len(nt))
            else float(np.mean(np.interp(nt, *load_n1d_mapping()))))

T, u = 840, np.linspace(0.10, 10.0, 300)
N = n1d(T)
cont = spectral_density(T, N, u).omega_occ
Dc = 2.0 * (1.0 + local_exponent(u, cont))
orig = mc.build_yang_yang_state
rows = []
print(f"{'mom_pts':>8} {'de/T':>8} {'eps_Omega':>11} {'eps_D':>9}  gate")
print("-" * 50)
for mp, frac in ((2001, 0.1), (4001, 0.05), (8001, 0.025)):
    mc.build_yang_yang_state = (lambda a, b, momentum_points=None, _o=orig, _m=mp:
                                _o(a, b, momentum_points=_m))
    s = mc.orbital_spectrum(T, N, n_bins=int(round(26.0 / frac)))
    dp = mc.omega1_discrete(s, u)
    ok = (dp > 0) & (cont > 0)
    eps_O = float(np.std(np.log(dp[ok]) - np.log(cont[ok])))
    Dd = 2.0 * (1.0 + local_exponent(u, dp))
    eps_D = float(np.nanmax(np.abs(Dd[ok] - Dc[ok])))
    passed = (eps_O < 1e-3) and (eps_D < 0.05)
    rows.append({"momentum_points": mp, "de_over_T": frac, "eps_Omega": eps_O,
                 "eps_D": eps_D, "gate_passed": passed})
    print(f"{mp:>8} {frac:>8.4f} {eps_O:>11.3e} {eps_D:>9.4f}  "
          + ("PASS" if passed else "fail"), flush=True)
mc.build_yang_yang_state = orig
json.dump(rows, open("outputs/logs/JWL_04A_dp_unit_test.json", "w"), indent=2)
print(f"\ngate = (eps_Omega < 1e-3) AND (eps_D < 0.05);  cleared: "
      f"{any(r['gate_passed'] for r in rows)}")
