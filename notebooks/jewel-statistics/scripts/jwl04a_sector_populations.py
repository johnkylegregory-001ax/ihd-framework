"""P(n;T), u_*(n,T), R_21(T), D_eff^(2)(T).  Sectors run to the physical cap n <= N_1D.

TWO NORMALISATION FIXES, both of which change the answer:

1. ABSOLUTE COUNT. Omega_1 from spectral_saddle is a per-unit-length DENSITY, so
   Omega_n = Omega_1^{*n} carries L^{2n} and Z_n/Z_1 ~ L^{2(n-1)} is not scale
   free. Converted to a state count before convolving, with L_eff = N_1D/n(0)
   from the LDA central density. This also makes Z_0 = 1 commensurate, so
   P(n;T) = Z_n/SUM_m Z_m is defined.

2. ADMISSIBILITY vs BOLTZMANN. theta(k_h)[1-theta(k_p)] is an ADMISSIBILITY
   factor -- a hole needs an occupied rapidity, a particle an empty one. It
   belongs in the state count (it is part of X_g), not in the thermal weight.
   Using the pure DOS instead counts holes at empty rapidities and overcounts
   without bound. The Boltzmann factor e^{-u} is applied separately and once.

Both conventions are reported so the difference is visible rather than assumed.
"""
import sys, math, json
sys.path.insert(0, "src")
import numpy as np, pandas as pd
from spectral_saddle import (spectral_density, local_exponent, direct_partition,
                             log_omega_derivative, find_saddles, normalise_to_reference)
from multipair_counting import orbital_spectrum
from gate4 import PRIMARY_DOMAIN, load_fig2e, load_n1d_mapping

def n1d(T):
    f = pd.read_csv(f"data/processed/wei_2026/fig2b_epsilon_ntotal__t_{int(T)}nk.csv")
    nt = np.sort(f["n_avg"].to_numpy()); fe = load_fig2e()
    return (float(np.mean(fe[int(T)])) if (int(T) in fe and len(fe[int(T)]) == len(nt))
            else float(np.mean(np.interp(nt, *load_n1d_mapping()))))

U = np.linspace(1e-4, 60.0, 6000)
DU = U[1] - U[0]

def sector_sweep(om1, cap, p_fact):
    """Incremental convolution to the cap; returns Z_n, u_*(n), alpha_n."""
    Z, ust, al = {0: 1.0}, {}, {}
    cur = np.array(om1, float)
    for n in range(1, cap + 1):
        if n > 1:
            cur = np.convolve(cur, om1)[:U.size] * DU
        with np.errstate(over="ignore"):
            zr = direct_partition(U, cur)
            Z[n] = zr / math.factorial(n) ** p_fact
        ly, d1, d2 = log_omega_derivative(U, cur)
        s = find_saddles(U, d1, d2, ly, u_min=0.02)
        ust[n] = s[0]["u_s"] if s else None
        # ENVELOPE, not a D_eff. u_star above is the real saddle. See rev2 5b.
        al[n] = float(np.nanmax(local_exponent(U, cur)))
        if not np.isfinite(Z[n]) or Z[n] == 0.0:
            break
    return Z, ust, al

rows = []
print(f"{'T':>6} {'N1D':>6} {'cap':>4} | {'ADMISSIBILITY-WEIGHTED (theta factors)':^46} | {'DOS-ONLY':^20}")
print(f"{'':>6} {'':>6} {'':>4} | {'Z2/Z1':>11} {'u*(2)':>7} {'Deff2-2':>9} {'n*':>4} {'P(n*)':>9} | {'n*':>5} {'Z2/Z1':>12}")
print("-" * 108)
for T in PRIMARY_DOMAIN:
    N = n1d(T); spec = orbital_spectrum(T, N)
    L, cap = spec["L_eff"], spec["max_pairs_allowed"]
    sd = spectral_density(T, N, U)
    om_adm = normalise_to_reference(sd.omega_occ) * L ** 2
    om_dos = normalise_to_reference(sd.omega_dos) * L ** 2

    Za, ua, aa = sector_sweep(om_adm, cap, 2)
    Zd, ud, ad = sector_sweep(om_dos, cap, 2)
    tot = sum(v for v in Za.values() if np.isfinite(v))
    Pa = {n: (v / tot if np.isfinite(v) else 0.0) for n, v in Za.items()}
    ns_a = max((n for n in Za if np.isfinite(Za[n])), key=lambda n: Za[n])
    ns_d = max((n for n in Zd if np.isfinite(Zd[n])), key=lambda n: Zd[n])
    d2 = 2.0 * (1.0 + aa.get(2, np.nan))
    r21 = Za[2] / Za[1] if Za.get(1) else float("nan")

    rows.append({"T_nK": T, "n_1d": N, "L_eff": L, "cap": cap,
                 "R21_adm": r21, "u_star_2": ua.get(2), "D_eff_2": d2,
                 "n_star_adm": ns_a, "P_n_star": Pa[ns_a], "P1": Pa.get(1),
                 "P2": Pa.get(2), "n_star_dos": ns_d,
                 "R21_dos": Zd[2] / Zd[1] if Zd.get(1) else None,
                 **{f"ustar{n}": ua.get(n) for n in range(1, 6)},
                 **{f"P{n}": Pa.get(n, 0.0) for n in range(0, 8)}})
    print(f"{T:>6} {N:>6.2f} {cap:>4} | {r21:>11.3e} "
          f"{(('%.4f' % ua[2]) if ua.get(2) else '—'):>7} {d2-2:>+9.4f} {ns_a:>4} "
          f"{Pa[ns_a]:>9.4f} | {ns_d:>5} {(Zd[2]/Zd[1]):>12.3e}")

df = pd.DataFrame(rows)
df.to_csv("outputs/tables/JWL_04A_sector_populations.csv", index=False)
json.dump(rows, open("outputs/logs/JWL_04A_sector_populations.json", "w"), indent=2, default=str)
print()
print("u_*(n,T), admissibility-weighted:")
print(f"{'T':>6} " + " ".join(f"{f'n={n}':>9}" for n in range(1, 6)))
for r in rows:
    print(f"{r['T_nK']:>6} " + " ".join(
        f"{(('%.4f' % r[f'ustar{n}']) if r.get(f'ustar{n}') else '—'):>9}" for n in range(1, 6)))
print()
print(f"n* hits the cap at every T: {bool((df['n_star_adm'] == df['cap']).all())}")
print(f"u_*(2) < 1 at every T:      {bool(df['u_star_2'].max() < 1.0)}")
print(f"R21 range:                  {df['R21_adm'].min():.3e} to {df['R21_adm'].max():.3e}")
