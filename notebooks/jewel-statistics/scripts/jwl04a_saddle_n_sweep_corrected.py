"""Does the saddle appear at ANY pair number? Corrected DP, 6 Sep 2026.

The pre-correction result read a saddle at n=3 (u_* ~ 0.40-0.50). That was the
floor(N_j) bin cap, which discarded 62-85% of the occupied orbital inventory.
With the inventory restored (A_1 sum rule exact to 1e-16), this sweeps n to the
hard cap direction and asks whether d lnOmega/du ever reaches 1.
"""
import sys, json, time
sys.path.insert(0, "src")
import numpy as np, pandas as pd
import multipair_counting as mc
from multipair_counting import _choose_n_spectrum
from spectral_saddle import saddle_exponent
from gate4 import load_fig2e, load_n1d_mapping

def n1d(T):
    f = pd.read_csv(f"data/processed/wei_2026/fig2b_epsilon_ntotal__t_{T}nk.csv")
    nt = np.sort(f["n_avg"].to_numpy()); fe = load_fig2e()
    return (float(np.mean(fe[T])) if (T in fe and len(fe[T]) == len(nt))
            else float(np.mean(np.interp(nt, *load_n1d_mapping()))))

FRAC, NMAX = 0.025, 7
orig = mc.build_yang_yang_state
mc.build_yang_yang_state = (lambda a,b,momentum_points=None,_o=orig: _o(a,b,momentum_points=8001))
U = np.arange(FRAC, 26.0, FRAC/2.0)
rows, t0 = [], time.time()
print(f"{'T':>6} {'N_1D':>6} {'cap':>4} {'g':>5} {'n':>3} {'max dlnOm/du':>13} "
      f"{'need':>5} {'saddle':>7} {'A1 sum-rule':>12}")
print('-'*74)
for T in (260, 840, 3911):
    N = n1d(T); spec = mc.orbital_spectrum(T, N, n_bins=int(round(26.0/FRAC)))
    nb, de, Tr = spec["n_bins"], spec["de"], spec["T_reduced"]
    for gval in (1.0, 0.75, 0.5, 0.0):
        A = _choose_n_spectrum(spec["orbitals_occupied"], NMAX, nb, g=gval)
        B = _choose_n_spectrum(spec["orbitals_empty"],    NMAX, nb, g=gval)
        sr = abs(A[1].sum()/spec["n_occupied_total"] - 1.0)
        for n in range(1, NMAX+1):
            om = np.zeros(U.size)
            for i, uu in enumerate(U):
                sh = uu*Tr/de; lo = int(np.floor(sh)); w = sh-lo
                if lo+1 >= nb: continue
                om[i] = float(np.sum(A[n,:nb-lo-1]*((1-w)*B[n,lo:nb-1]+w*B[n,lo+1:nb])))/de
            r = saddle_exponent(U, om, u_min=0.06)
            rows.append({"T_nK": T, "n_1d": N, "max_pairs_allowed": spec["max_pairs_allowed"],
                         "g": gval, "n": n, "A1_sum_rule_rel_err": sr,
                         **{k: r[k] for k in ("has_saddle","u_star","D_eff_at_saddle",
                            "max_dlnOmega_du","alpha_max_envelope","support_points")}})
            if gval in (1.0, 0.0):
                print(f"{T:>6} {N:>6.2f} {spec['max_pairs_allowed']:>4} {gval:>5.2f} {n:>3} "
                      f"{r['max_dlnOmega_du']:>13.4f} {'1.0':>5} "
                      f"{('YES' if r['has_saddle'] else 'no'):>7} {sr:>12.2e}")
mc.build_yang_yang_state = orig
df = pd.DataFrame(rows)
df.to_csv("outputs/tables/JWL_04A_saddle_n_sweep_corrected.csv", index=False)
json.dump(rows, open("outputs/logs/JWL_04A_saddle_n_sweep_corrected.json","w"), indent=2, default=str)
print(f"\n[{time.time()-t0:.1f}s]  saddles found: {int(df.has_saddle.sum())} of {len(df)} sectors")
print(f"  max over ALL sectors of max(dlnOmega/du) = {df.max_dlnOmega_du.max():.4f}   (needs 1.0)")
print(f"  A_1 sum-rule worst relative error        = {df.A1_sum_rule_rel_err.max():.2e}")
