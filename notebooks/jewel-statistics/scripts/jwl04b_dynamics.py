"""JWL_04B -- the transition layer, and the kinematics/dynamics diagnosis.

Statistical availability is not dynamical reachability. This script measures the
two separately and never combines them:

    KINEMATIC   sup_u dlnOmega/du against the 1 a saddle needs
    DYNAMIC     c' = dln|M|^2/d[(eps_h+eps_p)/2k_BT] against the 2 of G4/S14

and it locates the c' at which the state count would acquire a saddle on the
REAL Lieb-Liniger spectrum -- rev 8 section 5e.1 gives that threshold as 2 on a
flat density of states, which has not previously been checked here.

Writes outputs/tables/JWL_04B_transition_*.csv and outputs/logs/JWL_04B_dynamics.json
"""
import sys, json, time
sys.path.insert(0, "src")
import numpy as np, pandas as pd
np.seterr(all="ignore")

import transition_dynamics as td
from jwl04b_common import REFERENCE_TEMPERATURES_NK, n1d_for

U_GRID = np.arange(0.005, 16.0, 0.005)
K_POINTS = 6001

if __name__ == "__main__":
    t0 = time.time()
    out = {}

    print("1. MICROREVERSIBILITY IS A THEOREM, NOT A TEST")
    rng = np.random.default_rng(5)
    A = rng.standard_normal((40, 40)) + 1j * rng.standard_normal((40, 40))
    V = (A + A.conj().T) / 2
    herm = td.assert_hermitian(V)
    M2 = td.matrix_element_squared(V)
    asym = float(np.max(np.abs(M2 - M2.T)))
    B = rng.standard_normal((40, 40)) + 1j * rng.standard_normal((40, 40))
    control = float(np.max(np.abs(np.abs(B) ** 2 - np.abs(B.T) ** 2)))
    print(f"   Hermitian V:  max|V - V^dag| = {herm['residual']:.2e}")
    print(f"   |M_hp|^2 vs |M_ph|^2:  max diff = {asym:.2e}   (identically zero)")
    print(f"   non-Hermitian control: max diff = {control:.2e}   (fails, as it must)")
    print("   => assert Hermiticity; do NOT 'test' the symmetry (rule S14)")
    out["microreversibility"] = {"hermitian_residual": herm["residual"],
                                 "M2_asymmetry": asym,
                                 "non_hermitian_control": control}

    print("\n2. KMS ON THE REAL SPECTRUM   Omega_rev(u)/Omega_fwd(u) == e^{-u}")
    print("   forward carries theta_h(1-theta_p), reverse carries theta_p(1-theta_h);")
    print("   the two are integrated independently, so this test can fail")
    kms_rows = []
    for T in REFERENCE_TEMPERATURES_NK:
        spec = td.build_transition_spectrum(T, n1d_for(T), c_prime=0.0,
                                            u_grid=U_GRID, k_points=K_POINTS)
        print(f"   T = {T:>4} nK   max rel error = {spec.kms_residual_max:.3e}")
        for r in spec.kms_table:
            r2 = dict(r); r2["T_nK"] = T; kms_rows.append(r2)
    pd.DataFrame(kms_rows).to_csv("outputs/tables/JWL_04B_transition_kms.csv", index=False)
    out["kms"] = kms_rows

    print("\n3. G4 / S14 -- the c' threshold on the REAL spectrum")
    print("   rev 8 section 5e.1 gives c' = 2 for a FLAT DOS. The 1D DOS falls as")
    print("   E^{-1/2}, so it works against the coupling and the threshold should sit")
    print("   slightly above 2.")
    thr_rows, thresholds = [], {}
    for T in REFERENCE_TEMPERATURES_NK:
        r = td.find_saddle_threshold(T, n1d_for(T),
                                     c_grid=np.arange(0.0, 3.01, 0.25),
                                     u_grid=U_GRID, k_points=K_POINTS)
        thresholds[str(T)] = r["c_prime_threshold"]
        print(f"\n   T = {T} nK")
        print(f"      {'c_prime':>8} {'growth/kBT':>11} {'sup dlnOm/du':>13} "
              f"{'saddle':>7} {'KMS':>9}")
        for row in r["table"]:
            row2 = dict(row); row2["T_nK"] = T; thr_rows.append(row2)
            print(f"      {row['c_prime']:>8.2f} {row['growth_per_kBT']:>11.3f} "
                  f"{row['sup_dlnOmega_du']:>13.4f} "
                  f"{('YES' if row['saddle'] else 'no'):>7} "
                  f"{row['kms_residual']:>9.2e}")
        th = r["c_prime_threshold"]
        print(f"      threshold c' = {'none in range' if th is None else f'{th:.4f}'}"
              f"   (flat-DOS reference 2.0)")
    pd.DataFrame(thr_rows).to_csv("outputs/tables/JWL_04B_transition_threshold.csv",
                                  index=False)
    out["c_prime_threshold"] = thresholds

    print("\n4. THE TWO DIAGNOSTICS, KEPT APART")
    diag = {}
    for T in REFERENCE_TEMPERATURES_NK:
        spec = td.build_transition_spectrum(T, n1d_for(T), c_prime=0.0,
                                            u_grid=U_GRID, k_points=K_POINTS)
        kin = td.kinematic_diagnostic(spec.u, spec.omega_weighted)
        dyn = td.dynamic_diagnostic(spec.c_prime_requested)
        verdict = td.classify_failure(kin, dyn)
        diag[str(T)] = {"kinematic": kin, "dynamic": dyn, "verdict": verdict,
                        "delta_E_mean_nK": spec.delta_E_mean_nK,
                        "delta_E2_nK2": spec.delta_E2_nK2,
                        "delta_E_rms_nK": float(np.sqrt(spec.delta_E2_nK2))}
        print(f"   T = {T:>4} nK   kinematic margin {kin['margin']:>+8.4f}   "
              f"dynamic margin {dyn['margin']:>+6.2f}   "
              f"<dE> = {spec.delta_E_mean_nK:>7.1f} nK   "
              f"rms dE = {np.sqrt(spec.delta_E2_nK2):>7.1f} nK")
        print(f"        {verdict['verdict']}")
    out["diagnostics"] = diag

    json.dump(out, open("outputs/logs/JWL_04B_dynamics.json", "w"),
              indent=2, default=str)
    print(f"\n[{time.time() - t0:.0f}s] wrote 2 tables and outputs/logs/JWL_04B_dynamics.json")
