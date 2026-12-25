"""Does the exclusion DP converge, and WHICH grid is the binding one?

The earlier finding was that refining the energy/bin discretisation alone does
not converge eps_D, because the TBA momentum grid sets a floor underneath it.
Since eps_D is a DERIVATIVE-sensitive comparison, differentiating a stalled
discretisation makes the apparent error worse rather than better. So momentum
and bin resolution have to be refined TOGETHER.

Until now they could not be. build_yang_yang_state formed the TBA kernel as a
dense M x M matrix and solved it by factorisation: O(M^2) memory, O(M^3) time,
and an OOM kill at M = 16001 on this machine. src/toeplitz_kernel.py replaced
that with an FFT-Toeplitz matvec and a matrix-free fixed point, which reproduces
the dense answer to ~1e-13 and is flat in memory, so the momentum axis is now
refinable and this script can separate the two effects.

Three ladders are run:
    BINS ONLY       momentum fixed, bins refined
    MOMENTUM ONLY   bins fixed, momentum refined
    JOINT           both refined together

eps_D is the change in the derivative-sensitive quantity between successive
levels:   eps_D = | max_u dlnOmega/du (level L) - (level L-1) |.

Writes outputs/tables/JWL_04B_dp_convergence.csv and outputs/logs/...json
"""
import sys, json, time
sys.path.insert(0, "src")
import numpy as np, pandas as pd
np.seterr(all="ignore")
import multipair_counting as mc
from spectral_saddle import saddle_exponent
from gate4 import load_fig2e, load_n1d_mapping

T_NK = 840
N_PAIRS = 4


def n1d(T):
    f = pd.read_csv(f"data/processed/wei_2026/fig2b_epsilon_ntotal__t_{T}nk.csv")
    nt = np.sort(f["n_avg"].to_numpy()); fe = load_fig2e()
    return (float(np.mean(fe[T])) if (T in fe and len(fe[T]) == len(nt))
            else float(np.mean(np.interp(nt, *load_n1d_mapping()))))


def run_level(T, N, momentum_points, n_bins, du, n=N_PAIRS):
    orig = mc.build_yang_yang_state
    mc.build_yang_yang_state = (
        lambda a, b, momentum_points=None, _o=orig, _m=momentum_points: _o(a, b, momentum_points=_m))
    try:
        t0 = time.time()
        spec = mc.orbital_spectrum(T, N, n_bins=n_bins)
        u_grid = np.arange(du, 26.0, du)
        u, om = mc.constrained_omega(spec, n_max=n, u_grid=u_grid, g_h=1.0, g_p=1.0)
        r = saddle_exponent(u, om[n] / (spec["de"] / spec["T_reduced"]), u_min=float(u[0]))
        # the sum rule is the independent invariant: it must hold at every level
        A = mc._choose_n_spectrum(spec["orbitals_occupied"], 1, spec["centres"].size, g=1.0)
        sum_rule = abs(float(A[1].sum()) / spec["n_occupied_total"] - 1.0)
        return {"momentum_points": momentum_points, "n_bins": n_bins, "du": du,
                "max_dlnOmega_du": r["max_dlnOmega_du"],
                "has_saddle": r["has_saddle"],
                "occupied_inventory": spec["n_occupied_total"],
                "sum_rule_error": sum_rule,
                "seconds": time.time() - t0}
    finally:
        mc.build_yang_yang_state = orig


def ladder(label, levels, T, N):
    rows = []
    prev = None
    print(f"\n{label}")
    print(f"  {'momentum':>9} {'bins':>6} {'du':>8} {'max dlnOm/du':>13} "
          f"{'eps_D':>11} {'sum rule':>10} {'time':>7}")
    for mp, nb, du in levels:
        r = run_level(T, N, mp, nb, du)
        r["ladder"] = label
        r["eps_D"] = abs(r["max_dlnOmega_du"] - prev) if prev is not None else float("nan")
        prev = r["max_dlnOmega_du"]
        rows.append(r)
        eps = "  --" if not np.isfinite(r["eps_D"]) else f"{r['eps_D']:.3e}"
        print(f"  {mp:>9} {nb:>6} {du:>8.4f} {r['max_dlnOmega_du']:>13.6f} "
              f"{eps:>11} {r['sum_rule_error']:>10.1e} {r['seconds']:>6.1f}s")
    return rows


if __name__ == "__main__":
    N = n1d(T_NK)
    print(f"DP convergence gate -- T = {T_NK} nK, N_1D = {N:.4f}, n = {N_PAIRS} pairs")
    print("eps_D = |max_u dlnOmega/du(level) - max_u dlnOmega/du(level-1)|")

    rows = []
    rows += ladder("MOMENTUM ONLY  (bins 1040, du 0.0125 fixed)",
                   [(2001, 1040, 0.0125), (4001, 1040, 0.0125),
                    (8001, 1040, 0.0125), (16001, 1040, 0.0125)], T_NK, N)
    rows += ladder("BINS ONLY  (momentum 2001, du 0.0125 fixed)",
                   [(520, 0, 0)] and [(2001, 520, 0.0125), (2001, 1040, 0.0125),
                    (2001, 2080, 0.0125), (2001, 4160, 0.0125)], T_NK, N)
    rows += ladder("DU ONLY  (momentum 2001, bins 1040 fixed)",
                   [(2001, 1040, 0.0250), (2001, 1040, 0.0125),
                    (2001, 1040, 0.0063), (2001, 1040, 0.0031)], T_NK, N)
    rows += ladder("JOINT  (all three refined together)",
                   [(2001, 520, 0.0250), (4001, 1040, 0.0125),
                    (8001, 2080, 0.0063), (16001, 4160, 0.0031)], T_NK, N)

    df = pd.DataFrame(rows)
    df.to_csv("outputs/tables/JWL_04B_dp_convergence.csv", index=False)

    def richardson(values):
        """Linear-in-h extrapolation: with e ~ h, halving h gives x_inf ~ 2x2 - x1."""
        if len(values) < 2:
            return None
        return float(2.0 * values[-1] - values[-2])

    summary = {}
    for label, group in df.groupby("ladder"):
        g = group.dropna(subset=["eps_D"])
        summary[label] = {
            "final_value": float(group["max_dlnOmega_du"].iloc[-1]),
            "final_eps_D": float(g["eps_D"].iloc[-1]) if len(g) else None,
            "eps_D_decreasing": bool(len(g) > 1 and g["eps_D"].iloc[-1] < g["eps_D"].iloc[0]),
            "max_sum_rule_error": float(group["sum_rule_error"].max()),
            "total_seconds": float(group["seconds"].sum()),
            "richardson_limit": richardson(list(group["max_dlnOmega_du"])),
            "analytic_bound": 0.5,
        }
    print("\nSUMMARY")
    for label, s in summary.items():
        print(f"  {label}")
        rl = s["richardson_limit"]
        print(f"     final value {s['final_value']:.6f}   final eps_D "
              f"{s['final_eps_D']:.3e}   eps_D falling: {s['eps_D_decreasing']}")
        print(f"     Richardson limit {rl:.6f}   vs the analytic 1/2 of sec 5b/5c "
              f"(gap {abs(rl - 0.5):.4f})")
    json.dump({"T_nK": T_NK, "n_1d": N, "n_pairs": N_PAIRS,
               "rows": rows, "summary": summary},
              open("outputs/logs/JWL_04B_dp_convergence.json", "w"),
              indent=2, default=str)
    print("\nwrote outputs/tables/JWL_04B_dp_convergence.csv "
          "and outputs/logs/JWL_04B_dp_convergence.json")
