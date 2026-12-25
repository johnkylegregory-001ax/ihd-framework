"""Does an ENERGY-DEPENDENT g -- IHD's case once D_I is geometry-supplied -- change
the saddle bound?  Spec rev6 5g.3 route (c).

sec 5b predicts NO: g enters the per-bin weight W_g(N_j,m), while the bound is set by
the admissibility factor and the DOS growth rate. g(eps) is neither. This tests it on
the real spectrum with strongly varying profiles.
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

FRAC, NMAX = 0.025, 4
orig = mc.build_yang_yang_state
mc.build_yang_yang_state = (lambda a,b,momentum_points=None,_o=orig: _o(a,b,momentum_points=8001))
U = np.arange(FRAC, 26.0, FRAC/2.0)
rows, t0 = [], time.time()
print(f"{'T':>6} {'g profile':>26} {'g range':>16} {'n':>2} {'max dlnOm/du':>13} {'saddle':>7}")
print('-'*88)
for T in (260, 840, 3911):
    N = n1d(T); spec = mc.orbital_spectrum(T, N, n_bins=int(round(26.0/FRAC)))
    nb, de, Tr = spec["n_bins"], spec["de"], spec["T_reduced"]
    x = spec["centres"] / Tr                       # energy in units of k_B T
    PROFILES = [
        ("constant g = 1 (Fermi)",      np.full(nb, 1.0)),
        ("constant g = 0 (Bose)",       np.full(nb, 0.0)),
        ("g = 1 - exp(-x)   rising",    1.0 - np.exp(-x)),
        ("g = exp(-x)       falling",   np.exp(-x)),
        ("g = 1 - exp(-5x)  sharp",     1.0 - np.exp(-5*x)),
        ("g = 0.5(1+tanh(x-3))",        0.5*(1.0 + np.tanh(x - 3.0))),
    ]
    for label, gj in PROFILES:
        gj = np.clip(gj, 0.0, 1.0)
        A = _choose_n_spectrum(spec["orbitals_occupied"], NMAX, nb, g=gj)
        B = _choose_n_spectrum(spec["orbitals_empty"],    NMAX, nb, g=gj)
        for n in (2, 4):
            om = np.zeros(U.size)
            for i, uu in enumerate(U):
                sh = uu*Tr/de; lo = int(np.floor(sh)); w = sh-lo
                if lo+1 >= nb: continue
                om[i] = float(np.sum(A[n,:nb-lo-1]*((1-w)*B[n,lo:nb-1]+w*B[n,lo+1:nb])))/de
            r = saddle_exponent(U, om, u_min=0.06)
            rows.append({"T_nK": T, "profile": label, "g_min": float(gj.min()),
                         "g_max": float(gj.max()), "n": n,
                         "max_dlnOmega_du": r["max_dlnOmega_du"],
                         "has_saddle": r["has_saddle"]})
            print(f"{T:>6} {label:>26} {f'[{gj.min():.2f},{gj.max():.2f}]':>16} {n:>2} "
                  f"{r['max_dlnOmega_du']:>13.4f} {('YES' if r['has_saddle'] else 'no'):>7}")
mc.build_yang_yang_state = orig
df = pd.DataFrame(rows)
df.to_csv("outputs/tables/JWL_04B_energy_dependent_g.csv", index=False)
json.dump(rows, open("outputs/logs/JWL_04B_energy_dependent_g.json","w"), indent=2, default=str)
print(f"\n[{time.time()-t0:.1f}s]  saddles: {int(df.has_saddle.sum())} of {len(df)}")
print(f"  max over ALL g(eps) profiles of max_u dlnOmega/du = {df.max_dlnOmega_du.max():.4f}"
      f"   (needs 1.0)")
