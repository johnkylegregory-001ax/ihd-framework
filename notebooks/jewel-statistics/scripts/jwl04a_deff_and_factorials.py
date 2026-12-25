"""D_eff(u) running exponent, and the factorial-normalised n-sector competition."""
import sys, math, json
sys.path.insert(0, "src")
import numpy as np, pandas as pd
from spectral_saddle import (spectral_density, multi_pair_omega, local_exponent,
                             direct_partition, normalise_to_reference)
from multipair_counting import orbital_spectrum
from gate4 import PRIMARY_DOMAIN, load_fig2e, load_n1d_mapping

def n1d(T):
    f = pd.read_csv(f"data/processed/wei_2026/fig2b_epsilon_ntotal__t_{T}nk.csv")
    nt = np.sort(f["n_avg"].to_numpy()); fe = load_fig2e()
    return (float(np.mean(fe[T])) if (T in fe and len(fe[T]) == len(nt))
            else float(np.mean(np.interp(nt, *load_n1d_mapping()))))

U = np.linspace(1e-4, 60.0, 6000)
SHOW = [260, 840, 3911]

print("=" * 76)
print("A · the exponent RUNS.  D_eff(u) = 2[1 + d lnOmega/d ln u]")
print("=" * 76)
print("  A single free particle in d dimensions has Omega ~ u^{d/2-1}, i.e.")
print("  D_eff = d exactly. For the pair object D_eff is a function of u.\n")
print(f"{'T':>6} " + " ".join(f"{f'D_eff(u={v})':>13}" for v in (0.05, 0.5, 1.0, 5.0, 20.0)))
print("-" * 76)
deff_rows = []
for T in SHOW:
    sd = spectral_density(T, n1d(T), U)
    a = local_exponent(U, normalise_to_reference(sd.omega_dos))
    d_eff = 2.0 * (1.0 + a)
    vals = [float(np.interp(v, U, d_eff)) for v in (0.05, 0.5, 1.0, 5.0, 20.0)]
    deff_rows.append({"T_nK": T, **{f"D_eff_u{v}": w for v, w in
                                    zip((0.05, 0.5, 1.0, 5.0, 20.0), vals)}})
    print(f"{T:>6} " + " ".join(f"{v:>13.4f}" for v in vals))
print("\n  D_eff -> 1 at large u: the pair object recovers the 1D single-particle")
print("  exponent there. At small u the hole-leg integration lifts it toward 2,")
print("  but it does not cross. The criterion D_eff > 2 is never met at n = 1.\n")

print("=" * 76)
print("B · factorial normalisation: which n sector dominates")
print("=" * 76)
T = 840
sd = spectral_density(T, n1d(T), U)
spec = orbital_spectrum(T, n1d(T))
cap = spec["max_pairs_allowed"]
print(f"  T = {T} nK,  N_1D = {n1d(T):.2f},  occupied rapidity states = "
      f"{spec['n_occupied_total']:.2f}")
print(f"  HARD CAP: n <= {cap}. A sector with more pairs than particles does not exist.\n")
NP = [1, 2, 3, 5, 12, 40]
rows = []
print(f"{'n':>4} {'alpha_n':>9} {'u*':>8} {'Z_raw':>12} {'Z/n!':>12} {'Z/(n!)^2':>12} "
      f"{'Z_n/Z_1 (n!)^2':>15} {'allowed?':>9}")
print("-" * 90)
for n in NP:
    om = normalise_to_reference(multi_pair_omega(U, sd.omega_dos, n))
    alpha = float(np.nanmax(local_exponent(U, om)))
    z_raw = direct_partition(U, om)
    z1 = z_raw / math.factorial(n)
    z2 = z_raw / math.factorial(n) ** 2
    rows.append({"n": n, "alpha_n": alpha, "u_star": alpha if alpha > 0 else None,
                 "Z_raw": z_raw, "Z_over_nfact": z1, "Z_over_nfact_sq": z2,
                 "allowed": n <= cap})
    print(f"{n:>4} {alpha:>9.4f} {(('%.4f' % alpha) if alpha > 0 else '—'):>8} "
          f"{z_raw:>12.4e} {z1:>12.4e} {z2:>12.4e} "
          f"{z2 / rows[0]['Z_over_nfact_sq']:>15.4e} {str(n <= cap):>9}")

for p, name in ((1, "1/n!"), (2, "1/(n!)^2")):
    zs = [r["Z_raw"] / math.factorial(r["n"]) ** p for r in rows if r["allowed"]]
    ns = [r["n"] for r in rows if r["allowed"]]
    print(f"\n  {name:>10}: dominant sector n* = {ns[int(np.argmax(zs))]} "
          f"(of the allowed sectors {ns})")

json.dump({"D_eff": deff_rows, "sectors": rows, "max_pairs_allowed": cap,
           "note": ("The factorial divisor is u-independent, so it cannot move u_* at "
                    "fixed n; it only reweights sectors. n <= N_1D is a hard cap.")},
          open("outputs/logs/JWL_04A_deff_and_factorials.json", "w"), indent=2, default=str)
pd.DataFrame(rows).to_csv("outputs/tables/JWL_04A_factorial_sectors.csv", index=False)
print("\nwrote outputs/tables/JWL_04A_factorial_sectors.csv")
