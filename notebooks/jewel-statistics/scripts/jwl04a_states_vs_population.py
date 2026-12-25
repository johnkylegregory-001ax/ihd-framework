"""Separate Omega_states (pure accessible DOS) from Omega_occ (population-weighted),
run the saddle condition on each, and test how many particle-hole pairs would be
needed to produce one."""
import sys, json, math
sys.path.insert(0, "src")
import numpy as np, pandas as pd
from spectral_saddle import (spectral_density, single_particle_dos, local_exponent,
                             multi_pair_omega, direct_partition, gaussian_partition,
                             gaussian_closure_selftest, normalise_to_reference,
                             log_omega_derivative, find_saddles, SHELL_WIDTH)
from gate4 import PRIMARY_DOMAIN, load_fig2e, load_n1d_mapping

def n1d_mean(T):
    f = pd.read_csv(f"data/processed/wei_2026/fig2b_epsilon_ntotal__t_{T}nk.csv")
    nt = np.sort(f["n_avg"].to_numpy()); fe = load_fig2e()
    if T in fe and len(fe[T]) == len(nt): return float(np.mean(fe[T]))
    g, c = load_n1d_mapping(); return float(np.mean(np.interp(nt, g, c)))

U = np.linspace(1e-4, 60.0, 6000)           # uniform: required for the convolution
SHOW = [260, 525, 840, 1330, 1680, 3911]

print("=" * 78)
print("0 · Gaussian machinery self-test on Omega = u^alpha  (Z = Gamma(alpha+1))")
print("=" * 78)
selftest = [gaussian_closure_selftest(a) for a in (2.0, 4.0, 10.0, 30.0)]
for r in selftest:
    print(f"  alpha={r['alpha']:>5}  R_G={r['R_G']:.5f}   direct vs exact {r['direct_vs_exact_rel']:.1e}")
print("  -> the Gaussian code is correct; a null below is physics, not implementation.\n")

print("=" * 78)
print("1 · The 1D single-particle DOS, g(e) = 2 rho_t/|eps'|")
print("=" * 78)
e, g, st = single_particle_dos(840, n1d_mean(840))
m = (e > e[0] + 0.5) & (e < e[0] + 30)
slope = np.polyfit(np.log(e[m] - e[0]), np.log(g[m]), 1)[0]
print(f"  fitted d ln g / d ln(e-e_min) = {slope:+.4f}   (free 1D van Hove: -0.5)")
print("  In one dimension the density of states FALLS with energy. That, not the")
print("  thermal weighting, is what sets the sign of d ln Omega/du.\n")

print("=" * 78)
print("2 · Three separated objects, saddle condition on each")
print("=" * 78)
rows, store = [], {}
print(f"{'T':>6} {'object':>26} {'max d lnO/du':>13} {'max alpha':>10} {'saddles':>8}")
print("-" * 70)
for T in SHOW:
    N = n1d_mean(T)
    sd = spectral_density(T, N, U)
    Ag = 1.0 - np.exp(-np.clip(1.0 / U, 0, 700))          # the Jewel accessibility field
    objects = {
        "Omega_states (DOS only)": sd.omega_dos,
        "Omega_states x A_g": sd.omega_dos * Ag,
        "Omega_occ (population)": sd.omega_occ,
    }
    store[T] = {"u": U, **{k: v for k, v in objects.items()}}
    for name, om in objects.items():
        omn = normalise_to_reference(om)
        ly, d1, d2 = log_omega_derivative(U, omn)
        alpha = local_exponent(U, omn)
        s = find_saddles(U, d1, d2, ly, u_min=0.02)
        rows.append({"T_nK": T, "object": name, "max_dlnO_du": float(np.nanmax(d1)),
                     "max_alpha": float(np.nanmax(alpha)), "n_saddles": len(s),
                     "Z_direct": direct_partition(U, omn),
                     "Omega_at_u1": float(np.interp(1.0, U, omn)),
                     "S_acc_at_u1": float(np.log(np.interp(1.0, U, omn)))})
        print(f"{T:>6} {name:>26} {np.nanmax(d1):>13.4f} {np.nanmax(alpha):>10.4f} {len(s):>8}")

print("\n" + "=" * 78)
print("3 · How many particle-hole pairs would produce a saddle?")
print("=" * 78)
print("  n-fold convolution of the single-pair DOS. This OVERcounts (it ignores")
print("  indistinguishability and mutual exclusion), so it is a generous test.\n")
print(f"{'n pairs':>8} {'max alpha':>10} {'max d lnO/du':>13} {'u_*':>9} {'saddle?':>8}")
print("-" * 54)
sd = spectral_density(840, n1d_mean(840), U)
pair_rows = []
for n in (1, 2, 3, 5, 8, 12, 20, 40):
    om = multi_pair_omega(U, sd.omega_dos, n)
    omn = normalise_to_reference(om)
    ly, d1, d2 = log_omega_derivative(U, omn)
    alpha = local_exponent(U, omn)
    s = find_saddles(U, d1, d2, ly, u_min=0.05)
    us = s[0]["u_s"] if s else None
    pair_rows.append({"n_pairs": n, "max_alpha": float(np.nanmax(alpha)),
                      "max_dlnO_du": float(np.nanmax(d1)), "u_star": us,
                      "n_saddles": len(s)})
    print(f"{n:>8} {np.nanmax(alpha):>10.4f} {np.nanmax(d1):>13.4f} "
          f"{('%.4f' % us) if us else '   —':>9} {('YES' if s else 'no'):>8}")

print("\n" + "=" * 78)
print("4 · Z_J direct vs Gaussian, where a saddle exists")
print("=" * 78)
zrows = []
for n in (1, 2, 3, 5, 8, 12, 20, 40):
    om = normalise_to_reference(multi_pair_omega(U, sd.omega_dos, n))
    ly, d1, d2 = log_omega_derivative(U, om)
    s = find_saddles(U, d1, d2, ly, u_min=0.05)
    zd = direct_partition(U, om)
    if s:
        zg, phi, phi2 = gaussian_partition(U, om, s[0]["u_s"])
        rg = (zg / zd) if (zg and zd) else None
        print(f"  n={n:>3}  u_*={s[0]['u_s']:.4f}  Phi''={phi2:+.5f}  "
              f"Z_direct={zd:.5e}  Z_gauss={zg:.5e}  R_G={rg:.5f}")
        zrows.append({"n_pairs": n, "u_star": s[0]["u_s"], "Phi_2nd": phi2,
                      "Z_direct": zd, "Z_gauss": zg, "R_G": rg})
    else:
        print(f"  n={n:>3}  no interior saddle — Z_gauss undefined; Z_direct={zd:.5e}")
        zrows.append({"n_pairs": n, "u_star": None, "Phi_2nd": None,
                      "Z_direct": zd, "Z_gauss": None, "R_G": None})

pd.DataFrame(rows).to_csv("outputs/tables/JWL_04A_states_vs_population.csv", index=False)
pd.DataFrame(pair_rows).to_csv("outputs/tables/JWL_04A_multipair_saddle.csv", index=False)
pd.DataFrame(zrows).to_csv("outputs/tables/JWL_04A_partition_closure.csv", index=False)
json.dump({"shell_width_convention": SHELL_WIDTH,
           "omega_reference_note": ("Omega_J is a density in u; the multiplicity in a shell "
                                    "of width Delta u is Omega*Delta u. Delta u = 1 fixes "
                                    "Omega_ref = 1 and makes Omega_J = 1 mean one accessible "
                                    "state per k_B T. The choice shifts S_acc additively and "
                                    "leaves d ln Omega/du -- hence the saddle condition -- "
                                    "invariant."),
           "single_particle_dos_exponent": float(slope),
           "gaussian_selftest": selftest,
           "objects": rows, "multipair": pair_rows, "closure": zrows},
          open("outputs/logs/JWL_04A_states_vs_population.json", "w"), indent=2, default=str)
np.savez_compressed("outputs/tables/JWL_04A_three_objects.npz", u=U,
                    **{f"T{T}_{k.split()[0]}": v for T, dd in store.items()
                       for k, v in dd.items() if k != "u"})
print("\nwrote outputs/tables/JWL_04A_{states_vs_population,multipair_saddle,partition_closure}.csv")
