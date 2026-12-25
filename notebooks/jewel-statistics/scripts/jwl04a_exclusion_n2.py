"""Exclusion-corrected two- and three-pair sectors, at the resolution the unit
test cleared (momentum_points 8001, de = 0.025 T).

The DP works directly with SUBSETS: A_n(E) counts choices of n DISTINCT occupied
orbitals via C(N_j, m) per bin. Indistinguishability is therefore already in the
combinatorics -- the (n!)^-2 divisor must NOT be applied again here. It belongs
only to the ordered-integral construction it was invented to repair.
"""
import sys, json
sys.path.insert(0, "src")
import numpy as np, pandas as pd
import multipair_counting as mc
from multipair_counting import _choose_n_spectrum
from spectral_saddle import local_exponent, log_omega_derivative, find_saddles
from gate4 import PRIMARY_DOMAIN, load_fig2e, load_n1d_mapping

def n1d(T):
    f = pd.read_csv(f"data/processed/wei_2026/fig2b_epsilon_ntotal__t_{T}nk.csv")
    nt = np.sort(f["n_avg"].to_numpy()); fe = load_fig2e()
    return (float(np.mean(fe[T])) if (T in fe and len(fe[T]) == len(nt))
            else float(np.mean(np.interp(nt, *load_n1d_mapping()))))

MOM, FRAC, NMAX = 8001, 0.025, 3
U = np.linspace(0.05, 12.0, 400)
orig = mc.build_yang_yang_state
mc.build_yang_yang_state = (lambda a, b, momentum_points=None, _o=orig:
                            _o(a, b, momentum_points=MOM))

rows = []
print(f"{'T':>6} {'n':>3} | {'alpha (excl)':>13} {'alpha (uncon)':>14} | "
      f"{'D_eff excl':>11} {'D_eff unc':>10} | {'u* excl':>8} {'u* unc':>8}")
print("-" * 94)
for T in (260, 840, 3911):
    N = n1d(T)
    spec = mc.orbital_spectrum(T, N, n_bins=int(round(26.0 / FRAC)))
    nb, de, Tr = spec["n_bins"], spec["de"], spec["T_reduced"]
    res = {}
    for excl in (True, False):
        A = _choose_n_spectrum(spec["orbitals_occupied"], NMAX, nb, excl)
        B = _choose_n_spectrum(spec["orbitals_empty"], NMAX, nb, excl)
        om = np.zeros((NMAX + 1, U.size))
        for n in range(1, NMAX + 1):
            for i, uu in enumerate(U):
                sh = uu * Tr / de
                lo = int(np.floor(sh)); w = sh - lo
                if lo + 1 >= nb: continue
                a1 = A[n, : nb - lo - 1]
                om[n, i] = float(np.sum(a1 * ((1 - w) * B[n, lo:nb - 1]
                                              + w * B[n, lo + 1:nb]))) / de
        res[excl] = om
    for n in (1, 2, 3):
        vals = {}
        for excl in (True, False):
            om = res[excl][n]
            good = om > 0
            if good.sum() < 20:
                vals[excl] = (np.nan, np.nan, None); continue
            a = float(np.nanmax(local_exponent(U[good], om[good])))
            ly, d1, d2 = log_omega_derivative(U[good], om[good])
            s = find_saddles(U[good], d1, d2, ly, u_min=0.06)
            vals[excl] = (a, 2 * (1 + a), s[0]["u_s"] if s else None)
        ae, de_, ue = vals[True]; au, du_, uu_ = vals[False]
        rows.append({"T_nK": T, "n": n, "alpha_excl": ae, "alpha_uncon": au,
                     "D_eff_excl": de_, "D_eff_uncon": du_,
                     "u_star_excl": ue, "u_star_uncon": uu_,
                     "D_eff_excl_gt_2": bool(de_ > 2) if np.isfinite(de_) else None})
        print(f"{T:>6} {n:>3} | {ae:>13.4f} {au:>14.4f} | {de_:>11.4f} {du_:>10.4f} | "
              f"{(('%.4f' % ue) if ue else '—'):>8} {(('%.4f' % uu_) if uu_ else '—'):>8}")
mc.build_yang_yang_state = orig
pd.DataFrame(rows).to_csv("outputs/tables/JWL_04A_exclusion_n2.csv", index=False)
json.dump(rows, open("outputs/logs/JWL_04A_exclusion_n2.json", "w"), indent=2, default=str)
print("\nwrote outputs/tables/JWL_04A_exclusion_n2.csv")
