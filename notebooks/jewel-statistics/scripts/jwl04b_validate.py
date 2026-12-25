"""JWL_04B validation -- explicit physical invariants, with their numbers.

Not a wall of asserts. Every check reports its measured value, its threshold and
its units, so a failure says what went wrong and by how much, and a pass leaves
an auditable number behind.

Some checks are EXPECTED to fail on this system, and their failure is the
finding rather than a fault:

    thermo.U_identity_gap        Z_J does not satisfy U = -dlnZ/dbeta (G3)
    diagnostic.kinematic_margin  the state count cannot reach the saddle (5b)
    diagnostic.dynamic_margin    a flat coupling cannot supply it (G4)

Writes outputs/logs/JWL_04B_validation.json
"""
import sys, json, time
sys.path.insert(0, "src")
import numpy as np, pandas as pd
np.seterr(all="ignore")

import jewel_partition as jp
import transition_dynamics as td
import validation_4b as v
from jwl04b_common import n1d_for
from multipair_counting import orbital_spectrum

EXPECTED_FAILURES = {
    "thermo.U_identity_gap":
        "G3: the accessible partition object does not close thermodynamically.",
    "diagnostic.kinematic_margin":
        "sec 5b: the particle-hole state count cannot meet the saddle condition.",
    "diagnostic.dynamic_margin":
        "G4: a flat |M|^2 cannot supply it; the threshold is c' ~ 2.02.",
}

if __name__ == "__main__":
    t0 = time.time()
    T = 840
    N = n1d_for(T)
    spec = orbital_spectrum(T, N, n_bins=1040)
    cap = spec["max_pairs_allowed"]
    u_grid = np.arange(0.025, 26.0, 0.0125)
    build = jp.build_partition(T, N, 1.0, 1.0, n_max=cap, u_grid=u_grid, spec=spec)

    checks = []
    checks += v.check_kernel_agreement()
    checks += v.check_counting(spec)
    checks += v.check_occupation_bounds()
    checks += v.check_partition(build)

    thermo = jp.thermodynamic_curve(np.linspace(400, 2000, 9), N, g=1.0, n_max=8,
                                    n_bins=1040, u_grid=u_grid)
    checks += v.check_thermodynamics(thermo)

    tspec = td.build_transition_spectrum(T, N, c_prime=0.0,
                                         u_grid=np.arange(0.005, 16.0, 0.005),
                                         k_points=6001)
    checks += v.check_transition(tspec)
    kin = td.kinematic_diagnostic(tspec.u, tspec.omega_weighted, build.f_acc)
    dyn = td.dynamic_diagnostic(tspec.c_prime_requested)
    checks += v.check_diagnostics_separate(kin, dyn)

    # grid-refinement stability, read off the convergence gate if it has run
    try:
        conv = pd.read_csv("outputs/tables/JWL_04B_dp_convergence.csv")
        joint = conv[conv["ladder"].str.startswith("JOINT")]
        checks.append(v.check_grid_stability(
            list(joint["max_dlnOmega_du"]), tolerance=2e-2,
            detail="joint momentum+bin+du refinement of max_u dlnOmega/du"))
        checks.append(v.check_grid_stability(
            list(conv[conv["ladder"].str.startswith("MOMENTUM")]["max_dlnOmega_du"]),
            tolerance=1e-3,
            name="grid.momentum_stability",
            detail="momentum axis alone -- converges fast, but to a WRONG limit "
                   "(0.4735 against the analytic 0.5); stability on one axis is "
                   "not convergence"))
    except FileNotFoundError:
        print("(convergence table missing; run scripts/jwl04b_dp_convergence.py)")

    summary = v.summarise(checks)
    summary["expected_failures"] = EXPECTED_FAILURES
    unexpected = [c for c in summary["failures"]
                  if c["name"] not in EXPECTED_FAILURES]
    summary["unexpected_failures"] = unexpected
    summary["clean"] = not unexpected

    print(f"JWL_04B validation -- {summary['passed']}/{summary['total']} passed\n")
    for c in checks:
        mark = "PASS" if c.passed else ("FAIL*" if c.name in EXPECTED_FAILURES else "FAIL")
        print(f"  [{mark:<5}] {c.name:<38} {c.value:>12.4e} {c.comparison} "
              f"{c.threshold:<8g} {c.units}")
    if summary["failures"]:
        print("\n  * = expected, and the finding rather than a fault:")
        for c in summary["failures"]:
            if c["name"] in EXPECTED_FAILURES:
                print(f"      {c['name']}: {EXPECTED_FAILURES[c['name']]}")
    if unexpected:
        print("\n  UNEXPECTED FAILURES:")
        for c in unexpected:
            print(f"      {c['name']}  value {c['value']} {c['comparison']} "
                  f"{c['threshold']}\n         {c['detail']}")
    else:
        print("\n  No unexpected failures.")

    json.dump(summary, open("outputs/logs/JWL_04B_validation.json", "w"),
              indent=2, default=str)
    print(f"\n[{time.time() - t0:.0f}s] wrote outputs/logs/JWL_04B_validation.json")
