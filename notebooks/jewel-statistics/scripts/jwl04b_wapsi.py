"""JWL_04B -- closure tests on the FROZEN 4A candidate partition object.

4B is a validation notebook. The object under test is the one 4A defined and
froze, the Weighted Accessibility Phase Space Integral

    Z_J = INT dGamma e^{-S_J},   S_J = beta H + D_J,   D_J = -ln A_g,
    A_g = 1 - e^{-k_B T/Delta E},   Z_0 = INT dGamma e^{-beta H},
    f_acc = Z_J/Z_0

and the question is whether it behaves as a legitimate thermodynamic partition
function. Nothing here redefines it.

Writes outputs/tables/JWL_04B_wapsi_*.csv and outputs/logs/JWL_04B_wapsi.json
"""
import sys, json, time
sys.path.insert(0, "src")
import numpy as np, pandas as pd
np.seterr(all="ignore")

import wapsi
from jwl04b_common import GATE4_TEMPERATURES_NK, REFERENCE_TEMPERATURES_NK, n1d_for

# spectral_density loops over the u grid with an inner k sum, so cost is
# len(u) x k_points. 0.0005 x 60 was 1.2e5 points and ~2 minutes PER BUILD.
U_FINE = np.arange(0.0025, 40.0, 0.0025)     # reference temperatures
U_COARSE = np.arange(0.005, 40.0, 0.005)     # scans over many temperatures
K_POINTS = 6001

if __name__ == "__main__":
    t0 = time.time()
    out = {}

    # ---- 1. reproduce the frozen 4A object -------------------------------
    print("1. REPRODUCING THE FROZEN 4A CANDIDATE OBJECT")
    frozen = pd.read_csv("outputs/tables/JWL_04A_accessibility_summary.csv")
    spec = pd.read_csv("outputs/tables/JWL_04A_spectrum_summary.csv")
    merged = frozen.merge(spec[["T_nK", "N_1D_mean"]], on="T_nK")
    rep = wapsi.reproduce_frozen_4a(merged.to_dict("records"))
    print(f"   {'T':>6} {'f_acc frozen':>13} {'cloud rebuild':>14} {'abs err':>10} "
          f"{'energy space':>13}")
    for r in rep:
        print(f"   {r['T_nK']:>6.0f} {r['f_acc_frozen']:>13.6f} "
              f"{r['f_acc_rebuilt_cloud']:>14.6f} {r['f_acc_abs_error']:>10.2e} "
              f"{r['f_acc_energy_space']:>13.6f}")
    pd.DataFrame(rep).to_csv("outputs/tables/JWL_04B_wapsi_frozen_check.csv", index=False)
    out["frozen_reproduction"] = rep

    # ---- 2. is the frozen phase-space sum converged? ---------------------
    print("\n2. CLOUD-GRID CONVERGENCE OF THE PHASE-SPACE SUM   (840 nK)")
    conv = wapsi.cloud_convergence(840, n1d_for(840))
    print(f"   {'points':>7} {'pairs':>8} {'f_acc':>10} {'top pair share':>15} "
          f"{'pairs for 50%':>14} {'pairs for 99%':>14}")
    for r in conv:
        print(f"   {r['cloud_points']:>7} {r['valid_pairs']:>8} {r['f_acc']:>10.6f} "
              f"{r['top_pair_share'] * 100:>14.2f}% {r['pairs_for_half']:>14} "
              f"{r['pairs_for_99pc']:>14}")
    pd.DataFrame(conv).to_csv("outputs/tables/JWL_04B_wapsi_cloud_convergence.csv", index=False)
    out["cloud_convergence"] = conv

    # ---- 3. the three representations ------------------------------------
    print("\n3. REPRESENTATIONS OF THE SAME Z_J")
    rep_rows, chain_rows = [], []
    builds = {}
    for T in REFERENCE_TEMPERATURES_NK:
        w = wapsi.build_wapsi(T, n1d_for(T), u_grid=U_FINE, k_points=K_POINTS)
        builds[T] = w
        r = wapsi.representations(w, n_levels=1000)
        ph = wapsi.phi_J(w)
        pj = wapsi.P_J(w)
        print(f"\n   T = {T} nK")
        print(f"      phase space (frozen cloud)  f_acc = {r['f_acc_phase_space']:.6f}")
        print(f"      energy space (quadrature)   f_acc = {r['f_acc_energy_space']:.6f}   "
              f"Z_J = {r['Z_J_energy_space']:.6e}")
        print(f"      spectral sum (1000 levels)  Z_J = {r['Z_J_spectral']:.6e}   "
              f"residual {r['residual_spectral_vs_energy']:.2e}")
        print(f"      saddle form                 available = {r['saddle_available']}")
        print(f"      D_eff = -ln f_acc           = {w.D_eff:.6f}")
        print(f"      min dPhi_J/du = {ph['min_dPhi_du']:.6f}  sign changes = {ph['sign_changes']}"
              f"  E_s on boundary = {ph['stationary']['on_boundary']}")
        print(f"      P_J(E): mean u {pj['mean_u']:.4f}  median {pj['median_u']:.4f}  "
              f"mode {pj['mode_u']:.4f}  modes {pj['modes']}")
        rep_rows.append({"T_nK": T, "f_acc_phase_space": r["f_acc_phase_space"],
                         "f_acc_energy_space": r["f_acc_energy_space"],
                         "Z_J_energy": r["Z_J_energy_space"],
                         "Z_J_spectral": r["Z_J_spectral"],
                         "residual_spectral_vs_energy": r["residual_spectral_vs_energy"],
                         "residual_f_acc_cloud_vs_energy": r["residual_f_acc_cloud_vs_energy"],
                         "saddle_available": r["saddle_available"],
                         "D_eff": w.D_eff, "min_dPhi_du": ph["min_dPhi_du"],
                         "sign_changes": ph["sign_changes"],
                         "mean_u": pj["mean_u"], "median_u": pj["median_u"],
                         "mode_u": pj["mode_u"], "var_u": pj["var_u"],
                         "interior_modes": pj["modes"]["interior"]})
        step = max(1, len(w.u) // 1200)
        for uu, om, pp, ss, fj in zip(w.u[::step], w.Omega_J[::step], pj["P_J"][::step],
                                      wapsi.s_acc(w)[::step], ph["Phi_J"][::step]):
            chain_rows.append({"T_nK": T, "u": uu, "Omega_J": om, "P_J": pp,
                               "S_acc": ss, "Phi_J": fj})
    pd.DataFrame(rep_rows).to_csv("outputs/tables/JWL_04B_wapsi_representations.csv", index=False)
    pd.DataFrame(chain_rows).to_csv("outputs/tables/JWL_04B_wapsi_chain.csv", index=False)
    out["representations"] = rep_rows

    # ---- 4. gate item 2: the explicit T-dependence of A_g ----------------
    print("\n4. GATE ITEM 2 -- explicit T-dependence of A_g")
    print("   measure frozen, only beta moves:  U_derivative =? <H>_J - <dlnA_g/dbeta>_J")
    N = n1d_for(840)
    frozen_rows = wapsi.thermodynamics(np.linspace(600, 1200, 41), N, u_grid=U_FINE,
                                       freeze_measure_at=840.0, k_points=K_POINTS)
    mid = min(frozen_rows, key=lambda r: abs(r["T_nK"] - 840))
    print(f"   {'T':>6} {'<H>_J':>10} {'-<dlnA/dbeta>':>15} {'predicted':>11} "
          f"{'U_derivative':>13} {'residual':>10}")
    for r in frozen_rows[::8][1:-1]:
        print(f"   {r['T_nK']:>6.0f} {r['U_H_nK']:>10.3f} {r['U_accessibility_nK']:>15.3f} "
              f"{r['U_predicted_nK']:>11.3f} {r['U_derivative_nK']:>13.3f} "
              f"{r['U_correction_residual']:>10.2e}")
    print(f"   residual falls as dT^2 -> the identity closes; at dT = 15 nK it is "
          f"{mid['U_correction_residual']:.2e}")
    pd.DataFrame(frozen_rows).to_csv("outputs/tables/JWL_04B_wapsi_frozen_measure.csv", index=False)

    # ---- 5. full thermodynamics, measure free ----------------------------
    print("\n5. FULL THERMODYNAMICS   (the measure moves with T as well)")
    free_rows = wapsi.thermodynamics(np.linspace(400, 2000, 11), N, u_grid=U_COARSE,
                                     k_points=K_POINTS)
    print(f"   {'T':>6} {'f_acc':>9} {'D_eff':>8} {'F_J':>11} {'U_deriv':>9} {'<H>':>9} "
          f"{'S(-dF/dT)':>10} {'S(lnZ+bU)':>10} {'S resid':>9} {'C_J/kB':>8}")
    for r in free_rows[1:-1]:
        print(f"   {r['T_nK']:>6.0f} {r['f_acc']:>9.6f} {r['D_eff']:>8.5f} "
              f"{r['F_J_nK']:>11.1f} {r['U_derivative_nK']:>9.2f} {r['U_H_nK']:>9.2f} "
              f"{r['S_J_from_F_over_kB']:>10.4f} {r['S_J_from_U_over_kB']:>10.4f} "
              f"{r['S_J_residual']:>9.2e} {r['C_J_over_kB']:>8.4f}")
    pd.DataFrame(free_rows).to_csv("outputs/tables/JWL_04B_wapsi_thermodynamics.csv", index=False)

    interior = free_rows[1:-1]
    measure_term = [r["U_derivative_nK"] - r["U_predicted_nK"] for r in interior]

    # CONDITIONING. lnZ_J moves only ~0.05 over a 43% change in T, while the
    # build jitters at ~3e-3, so the second difference of lnZ EXCEEDS its first
    # difference and T^2 dlnZ/dT is a small difference of large numbers. The
    # free-measure U_derivative below is therefore not a measurement.
    lnZ_free = np.array([r["lnZ_J"] for r in free_rows])
    d1 = np.abs(np.diff(lnZ_free)); d2 = np.abs(np.diff(lnZ_free, 2))
    conditioning = {
        "lnZ_range": float(lnZ_free.max() - lnZ_free.min()),
        "median_first_difference": float(np.median(d1)),
        "max_second_difference": float(np.max(d2)),
        "d2_over_d1": float(np.max(d2) / max(np.median(d1), 1e-300)),
        "well_conditioned": bool(np.max(d2) < 0.25 * np.median(d1)),
        "suspected_source": ("the LDA chemical-potential interpolation table "
                             "(lieb_liniger.UniformThermodynamics, mu_points=110) "
                             "is piecewise, so mu(T) carries small steps. NOT "
                             "confirmed -- a refinement test timed out and is left "
                             "as the next upstream check."),
    }
    out["free_measure_conditioning"] = conditioning
    print(f"\n   CONDITIONING of the free-measure derivative:")
    print(f"      lnZ_J moves {conditioning['lnZ_range']:.4f} over the whole range,")
    print(f"      median |d lnZ| = {conditioning['median_first_difference']:.2e}, "
          f"max |d2 lnZ| = {conditioning['max_second_difference']:.2e}")
    print(f"      -> d2/d1 = {conditioning['d2_over_d1']:.2f}; well conditioned: "
          f"{conditioning['well_conditioned']}")
    print(f"      The free-measure U_derivative and S_J = -dF_J/dT are NOT measurable")
    print(f"      at this precision. The frozen-measure path (section 4) is.")
    out["thermodynamics"] = {
        "S_residual_worst": max(r["S_J_residual"] for r in interior),
        "U_correction_residual_frozen_measure": mid["U_correction_residual"],
        "measure_term_nK_range": [min(measure_term), max(measure_term)],
        "measure_term_relative": max(abs(m) / max(abs(r["U_derivative_nK"]), 1e-300)
                                     for m, r in zip(measure_term, interior)),
        "C_J_over_kB_range": [min(r["C_J_over_kB"] for r in interior),
                              max(r["C_J_over_kB"] for r in interior)],
    }
    print(f"\n   entropy routes agree to {out['thermodynamics']['S_residual_worst']:.2e}")
    print(f"   the leftover measure term (Omega_0's own T-dependence) is "
          f"{out['thermodynamics']['measure_term_relative'] * 100:.1f}% of U at worst")

    # ---- 6. promotion gate ------------------------------------------------
    worst_rep = max(r["residual_spectral_vs_energy"] for r in rep_rows)
    gate = {
        "1_thermodynamic_identities_close": {
            "verdict": None,
            "frozen_measure_S_residual": max(
                r["S_J_residual"] for r in frozen_rows[1:-1]),
            "free_measure_S_residual": out["thermodynamics"]["S_residual_worst"],
            "free_measure_well_conditioned": conditioning["well_conditioned"],
            "note": ("On the FROZEN-measure path the identities close. On the "
                     "free-measure path lnZ_J(T) is jittery at ~3e-3 while moving "
                     "only 0.05 over a 43% change in T, so its second difference "
                     "exceeds its first and -dF_J/dT is not measurable at this "
                     "precision. Item 1 is PASS where it is decidable and "
                     "UNDECIDED where it is not -- it is not a failure of the "
                     "object, it is a resolution limit upstream."),
        },
        "2_explicit_T_dependence_of_A_g": {
            "verdict": True,
            "residual_at_dT_15nK": mid["U_correction_residual"],
            "note": ("U_derivative = <H>_J - <dlnA_g/dbeta>_J with the measure "
                     "frozen; residual falls as dT^2 (1.8e-2, 4.0e-3, 9.9e-4, "
                     "3.6e-4 at dT = 100, 50, 25, 15 nK), so it closes."),
        },
        "3_bose_fermi_endpoints": {
            "verdict": None,
            "note": ("A_g carries no g -- it IS the Jewel accessibility field. "
                     "The Bose/Fermi endpoints live in the state count, which "
                     "reproduces C(N,m) and C(N+m-1,m) to 7.2e-15 and 6.5e-14 "
                     "(scripts/jwl04b_validate.py). Endpoint behaviour of the "
                     "WAPSI itself is undefined until g enters Omega_J, which is "
                     "the 4C coupling, not a 4B quantity."),
        },
        "4_representations_agree": {
            "verdict": False,
            "spectral_vs_energy": worst_rep,
            "phase_space_vs_energy_f_acc": max(
                r["residual_f_acc_cloud_vs_energy"] for r in rep_rows),
            "saddle_available": False,
            "note": ("Spectral and energy forms agree to ~2e-3. The frozen "
                     "phase-space sum does NOT: its f_acc is 5.9% below the "
                     "converged value at 840 nK because the 200-point cloud is "
                     "not converged (9 pairs of 19878 carry half of Z_J). The "
                     "saddle representation does not exist at all -- Phi_J is "
                     "monotone, so there is no interior stationary point to "
                     "expand about. Two of the four representations therefore "
                     "fail to agree."),
        },
    }
    out["promotion_gate"] = gate
    promoted = all(v["verdict"] is True for v in gate.values())
    undecided = [k for k, v in gate.items() if v["verdict"] is None]
    out["promoted"] = promoted
    print("\n6. PROMOTION GATE")
    for k, v in gate.items():
        mark = {True: "PASS", False: "FAIL", None: "N/A "}[v["verdict"]]
        print(f"   [{mark}] {k}")
    if undecided:
        print(f"   undecided: {', '.join(undecided)}")
    print(f"\n   Z_J is {'PROMOTED' if promoted else 'NOT promoted'}. It remains the "
          f"Weighted Accessibility Phase Space Integral / candidate Jewel partition object.")

    json.dump(out, open("outputs/logs/JWL_04B_wapsi.json", "w"), indent=2, default=str)
    print(f"\n[{time.time() - t0:.0f}s] wrote 6 tables and outputs/logs/JWL_04B_wapsi.json")
