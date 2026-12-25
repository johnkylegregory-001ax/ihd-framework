"""JWL_04A exclusion sectors, CORRECTED 6 Sep 2026. Supersedes jwl04a_exclusion_n2.py.

Four corrections, each independently verified (tests/test_exclusion_and_saddle.py):

  C1  Bin cap. floor(N_j) discarded every fractionally occupied bin and with it
      62-85% of the occupied inventory; A_1 now satisfies its sum rule exactly.
  C2  D_eff is evaluated AT the saddle, not as 2(1 + max_u alpha). At the saddle
      alpha(u_*) = u_* identically, so D_eff(u_*) = 2(1+u_*) and the criterion
      "D_eff > 2" reduces to "u_* > 0": it is not an independent test.
  C3  "alpha > 0 somewhere" does not imply a saddle. Saddle existence is now
      decided by d lnOmega/du reaching 1, and reported separately.
  C4  Baselines. g=1 Fermi, g=0 Bose (= C(N+m-1,m)), MB (= N^m/m!) labelled as
      the Boltzmann reference it is, not as the g=0 endpoint.

Sealed files (Fig3b1, Fig3b2) are not read here.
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

MOM, FRAC, NMAX = 8001, 0.025, 3
TEMPS = (260, 840, 3911)
VARIANTS = [("fermi_g1", dict(g=1.0)), ("bose_g0", dict(g=0.0)),
            ("mb_reference", dict(statistics="mb")),
            ("haldane_g050", dict(g=0.50)), ("haldane_g075", dict(g=0.75))]
orig = mc.build_yang_yang_state
mc.build_yang_yang_state = (lambda a,b,momentum_points=None,_o=orig: _o(a,b,momentum_points=MOM))

def omega_n(A, B, n, U, Tr, de, nb):
    om = np.zeros(U.size)
    for i, uu in enumerate(U):
        sh = uu*Tr/de; lo = int(np.floor(sh)); w = sh-lo
        if lo+1 >= nb: continue
        om[i] = float(np.sum(A[n,:nb-lo-1]*((1-w)*B[n,lo:nb-1]+w*B[n,lo+1:nb])))/de
    return om

rows, t0 = [], time.time()
print(f"{'T':>6} {'variant':>14} {'n':>2} {'supp':>5} {'u range':>15} {'saddle':>6} "
      f"{'u_*':>8} {'D_eff(u_*)':>11} {'2(1+u_*)':>9} {'max dlnO/du':>11} {'envelope':>9}")
print("-"*118)
for T in TEMPS:
    N = n1d(T)
    spec = mc.orbital_spectrum(T, N, n_bins=int(round(26.0/FRAC)))
    nb, de, Tr = spec["n_bins"], spec["de"], spec["T_reduced"]
    # u-grid resolved to the bin scale (de/Tr = FRAC), spanning the full window
    U = np.arange(FRAC, 26.0, FRAC/2.0)
    for vname, kw in VARIANTS:
        A = _choose_n_spectrum(spec["orbitals_occupied"], NMAX, nb, **kw)
        B = _choose_n_spectrum(spec["orbitals_empty"],    NMAX, nb, **kw)
        sr = abs(A[1].sum()/spec["n_occupied_total"] - 1.0) if "mb" not in vname else float("nan")
        for n in range(1, NMAX+1):
            r = saddle_exponent(U, omega_n(A,B,n,U,Tr,de,nb), u_min=0.06)
            rows.append({"T_nK": T, "variant": vname, "n": n, "A1_sum_rule_rel_err": sr,
                         **{k: r[k] for k in ("support_points","enough_support","has_saddle",
                            "u_star","alpha_at_saddle","D_eff_at_saddle",
                            "identity_2_1_plus_u_star","identity_abs_error",
                            "max_dlnOmega_du","alpha_max_envelope","u_support_range")}})
            ur = (f"[{r['u_support_range'][0]:.2f},{r['u_support_range'][1]:.2f}]"
                  if r["u_support_range"] else "—")
            if r["has_saddle"]:
                print(f"{T:>6} {vname:>14} {n:>2} {r['support_points']:>5} {ur:>15} {'YES':>6} "
                      f"{r['u_star']:>8.4f} {r['D_eff_at_saddle']:>11.4f} "
                      f"{r['identity_2_1_plus_u_star']:>9.4f} {r['max_dlnOmega_du']:>11.4f} "
                      f"{2*(1+r['alpha_max_envelope']):>9.4f}")
            else:
                env = (f"{2*(1+r['alpha_max_envelope']):.4f}" if r["enough_support"] else "—")
                mx  = (f"{r['max_dlnOmega_du']:.4f}" if r["enough_support"] else "—")
                tag = 'no' if r["enough_support"] else 'THIN'
                print(f"{T:>6} {vname:>14} {n:>2} {r['support_points']:>5} {ur:>15} {tag:>6} "
                      f"{'—':>8} {'—':>11} {'—':>9} {mx:>11} {env:>9}")
mc.build_yang_yang_state = orig
df = pd.DataFrame(rows)
df.to_csv("outputs/tables/JWL_04A_exclusion_corrected.csv", index=False)
json.dump(rows, open("outputs/logs/JWL_04A_exclusion_corrected.json","w"), indent=2, default=str)
print(f"\n[{time.time()-t0:.1f}s] wrote outputs/tables/JWL_04A_exclusion_corrected.csv")
sr = df[df.variant!="mb_reference"]["A1_sum_rule_rel_err"].max()
print(f"A_1 sum-rule worst relative error across all runs: {sr:.3e}")
