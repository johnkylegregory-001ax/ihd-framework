"""JWL_04B -- the statistical-mechanics chain, end to end, cached for the notebook.

    dispersion -> FES counting -> weighted accessible phase space -> product
    kernels -> Z and its sectors -> F, U, S, C_V -> E_acc fixed point -> Jewel
    channels

Writes, under outputs/:
    tables/JWL_04B_sectors.csv               per-(T, n) sector decomposition
    tables/JWL_04B_thermodynamics.csv        F, U, S, C_V over the T grid
    tables/JWL_04B_phase_space.csv           weighted accessible phase space
    tables/JWL_04B_fixed_point_map.csv       F(g) against g
    logs/JWL_04B_chain.json                  summary, fixed points, open gates
"""
import sys, json, time
sys.path.insert(0, "src")
import numpy as np, pandas as pd
np.seterr(all="ignore")

import jewel_partition as jp
from jwl04b_common import (GATE4_TEMPERATURES_NK, REFERENCE_TEMPERATURES_NK,
                           n1d_for, temperature_grid)
from multipair_counting import orbital_spectrum

N_BINS = 1040
U_GRID = np.arange(0.025, 26.0, 0.0125)

if __name__ == "__main__":
    t_start = time.time()
    summary = {"open_gates": jp.OPEN_GATES, "n_bins": N_BINS,
               "u_grid": {"min": float(U_GRID[0]), "max": float(U_GRID[-1]),
                          "step": float(U_GRID[1] - U_GRID[0])}}

    # ---- 1. weighted accessible phase space, discrete and continuum ---------
    print("1. WEIGHTED ACCESSIBLE PHASE SPACE   (a measure, not a cutoff count)")
    print(f"   {'T':>6} {'pairs':>9} {'discrete f_acc':>15} {'continuum f_acc':>16} {'rel diff':>10}")
    ps_rows = []
    for T in REFERENCE_TEMPERATURES_NK:
        N = n1d_for(T)
        ps = jp.weighted_accessible_phase_space(T, N)
        d = ps.metadata["discrete_accessible_fraction"]
        c = ps.metadata["continuum_accessible_fraction"]
        print(f"   {T:>6} {ps.metadata['pairs_valid']:>9} {d:>15.6f} {c:>16.6f} "
              f"{abs(c - d) / d:>10.2e}")
        for uu, w, a in zip(ps.u, ps.weight, ps.accessibility):
            ps_rows.append({"T_nK": T, "u": uu, "weight": w, "accessibility": a,
                            "weighted": w * a})
        summary.setdefault("phase_space", {})[str(T)] = {
            "discrete_accessible_fraction": d, "continuum_accessible_fraction": c,
            "pairs_valid": ps.metadata["pairs_valid"]}
    pd.DataFrame(ps_rows).to_csv("outputs/tables/JWL_04B_phase_space.csv", index=False)

    # ---- 2. sectors -------------------------------------------------------
    print("\n2. PHYSICAL SECTOR DECOMPOSITION   Z = SUM_n Z_n, n = pair number")
    print("   (the pair-number sectors are the ones this system HAS; there is no")
    print("    phonon/roton split in a 1D Lieb-Liniger continuum -- see open gates)")
    sector_rows = []
    for T in REFERENCE_TEMPERATURES_NK:
        N = n1d_for(T)
        spec = orbital_spectrum(T, N, n_bins=N_BINS)
        cap = spec["max_pairs_allowed"]
        build = jp.build_partition(T, N, 1.0, 1.0, n_max=cap, u_grid=U_GRID, spec=spec)
        ch = jp.jewel_channels(build)
        print(f"   T = {T:>4} nK   N_1D = {N:6.3f}   hard cap n <= {cap:>2}   "
              f"Z_0 = {build.Z_0:.4e}   f_acc = {build.f_acc:.5f}")
        print(f"      {'n':>3} {'Z_n':>13} {'share':>8} {'f_acc_n':>8} {'<u>':>7} "
              f"{'max dlnOm/du':>13} {'saddle':>7}")
        for s in build.sectors:
            s2 = dict(s); s2["T_nK"] = T; s2["share"] = s["Z_n"] / build.Z_0
            sector_rows.append(s2)
            if s["n"] in (1, 2, 3, cap // 2, cap):
                print(f"      {s['n']:>3} {s['Z_n']:>13.4e} {s2['share']:>8.4f} "
                      f"{s['f_acc_n']:>8.4f} {s['mean_u']:>7.4f} "
                      f"{s['max_dlnOmega_du']:>13.4f} "
                      f"{('YES' if s['has_saddle'] else 'no'):>7}")
        summary.setdefault("sectors", {})[str(T)] = {
            "hard_cap": cap, "Z_0": build.Z_0, "Z_acc": build.Z_acc,
            "f_acc": build.f_acc,
            "top_sector_share": build.sectors[-1]["Z_n"] / build.Z_0,
            "any_saddle": any(s["has_saddle"] for s in build.sectors),
            "max_dlnOmega_du": max(s["max_dlnOmega_du"] for s in build.sectors
                                   if s["max_dlnOmega_du"] is not None),
            "channels": ch}
    pd.DataFrame(sector_rows).to_csv("outputs/tables/JWL_04B_sectors.csv", index=False)

    # ---- 3. thermodynamics -------------------------------------------------
    print("\n3. THERMODYNAMICS from the accessible Z")
    print("   Two paths, because C_V = (dU/dT) at FIXED N and the eight Gate-4")
    print("   temperatures are eight different N_1D. Only the fixed-N path is a")
    print("   thermodynamic derivative; the experimental path is a path derivative.")
    N_REF = n1d_for(840)
    fixed_grid = temperature_grid()
    rows = jp.thermodynamic_curve(fixed_grid, N_REF, g=1.0, n_max=8,
                                  n_bins=N_BINS, u_grid=U_GRID, accessible=True)
    exp_rows = jp.thermodynamic_curve(GATE4_TEMPERATURES_NK, n1d_for, g=1.0, n_max=8,
                                      n_bins=N_BINS, u_grid=U_GRID, accessible=True)
    frame = pd.concat([pd.DataFrame(rows), pd.DataFrame(exp_rows)], ignore_index=True)
    frame.to_csv("outputs/tables/JWL_04B_thermodynamics.csv", index=False)

    print(f"\n   fixed-N path, N_1D = {N_REF:.4f}")
    print(f"   {'T_nK':>8} {'lnZ':>9} {'F (nK)':>11} {'U (nK)':>9} {'S/kB':>8} "
          f"{'C_V/kB':>9} {'U gap':>8}")
    for r in rows:
        if float(r["T_nK"]) in [float(t) for t in GATE4_TEMPERATURES_NK]:
            print(f"   {r['T_nK']:>8.0f} {r['lnZ']:>9.4f} {r['F_nK']:>11.1f} "
                  f"{r['U_direct_nK']:>9.2f} {r['S_over_kB']:>8.4f} "
                  f"{r['C_V_over_kB']:>9.4f} {r['U_gap_relative']:>8.3f}")
    interior = rows[1:-1]
    worst_gap = max(abs(r["U_gap_relative"]) for r in interior)
    summary["thermodynamics"] = {
        "fixed_N_reference": N_REF,
        "temperatures_fixed_N": len(rows),
        "temperatures_experimental": len(exp_rows),
        "worst_U_gap_relative_fixed_N": worst_gap,
        "C_V_over_kB_range": [min(r["C_V_over_kB"] for r in interior),
                              max(r["C_V_over_kB"] for r in interior)],
        "min_S_over_kB": min(r["S_over_kB"] for r in rows),
        "promotion_gate_G3": {
            "closes_thermodynamically": bool(worst_gap <= 0.5),
            "verdict": ("U_thermo = -dlnZ/dbeta and U_direct = <E> differ by a "
                        f"factor of about {1.0 + worst_gap:.1f}. Omega_J(u;T) is "
                        "itself T-dependent -- at fixed N the occupied inventory "
                        "is fixed but the EMPTY inventory grows with T, so lnZ "
                        "rises faster than a fixed-spectrum partition function "
                        "would. The accessible object therefore does NOT satisfy "
                        "the thermodynamic identity, and by falsifier G3 that is "
                        "reported rather than promoted. U_direct is the "
                        "meaningful internal energy here; U_thermo is not."),
        },
    }
    print(f"\n   G3 PROMOTION GATE: worst |U_thermo - U_direct|/|U_direct| = "
          f"{worst_gap:.3f}")
    print(f"   -> Z_J does NOT close thermodynamically. Reported, not promoted.")

    # ---- 4. the E_acc fixed point -----------------------------------------
    print("\n4. E_acc FIXED POINT   g = 1 - Tr[rho_eq(g) E_acc],  E_acc(u) = e^{-1/u}")
    print("   zero free parameters: E_acc is fixed by the corpus definition and")
    print("   the 4A accessibility field, and nothing here is fitted")
    fp_rows, fp_summary = [], {}
    anchors = {260: 0.54136, 525: 0.79278, 840: 0.91941, 1330: 0.98145,
               1680: 0.99351, 2607: 0.99960, 3102: 0.99991, 3911: 0.99999}
    print(f"   {'T':>6} {'g*':>9} {'residual':>11} {'D_I':>8} {'Gate-4 g_perp':>14} {'delta':>9}")
    for T in GATE4_TEMPERATURES_NK:
        N = n1d_for(T)
        spec = orbital_spectrum(T, N, n_bins=N_BINS)
        cap = spec["max_pairs_allowed"]
        r = jp.solve_g_fixed_point(T, N, n_max=cap, u_grid=U_GRID, spec=spec)
        anchor = anchors[T]
        r["gate4_g_perp"] = anchor
        r["delta_vs_anchor"] = r["g_star"] - anchor
        fp_summary[str(T)] = r
        print(f"   {T:>6} {r['g_star']:>9.6f} {r['residual']:>11.2e} "
              f"{r.get('D_I', float('nan')):>8.5f} {anchor:>14.5f} "
              f"{r['delta_vs_anchor']:>+9.4f}")
        if T in REFERENCE_TEMPERATURES_NK:
            for row in jp.g_fixed_point_map(T, N, np.linspace(0.02, 0.98, 25),
                                            n_max=cap, u_grid=U_GRID, spec=spec):
                row["T_nK"] = T
                fp_rows.append(row)
    pd.DataFrame(fp_rows).to_csv("outputs/tables/JWL_04B_fixed_point_map.csv", index=False)
    summary["fixed_point"] = fp_summary

    json.dump(summary, open("outputs/logs/JWL_04B_chain.json", "w"),
              indent=2, default=str)
    print(f"\n[{time.time() - t_start:.0f}s] wrote 4 tables and outputs/logs/JWL_04B_chain.json")
    print("\nOPEN GATES (not computed, dependency named):")
    for k, v in jp.OPEN_GATES.items():
        print(f"   - {k}: {v.split('.')[0]}.")
