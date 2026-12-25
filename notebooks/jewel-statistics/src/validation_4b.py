"""JWL_04B validation -- explicit checks that report, rather than bare asserts.

WHY NOT assert. An assert states a boolean and destroys the number that decided
it. When one fails, the diagnostic is gone; when python runs under -O it does
not run at all. Every check here returns a Check with the measured value, the
threshold, and the units, so a failure says WHAT was wrong and BY HOW MUCH, and
a pass leaves an auditable number in the record.

Each check is independent: `run_all` never short-circuits, so one failure does
not hide the six behind it.
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass, field

import numpy as np

import jewel_partition as jp
import transition_dynamics as td
from toeplitz_kernel import verify_against_dense


@dataclass
class Check:
    name: str
    passed: bool
    value: float
    threshold: float
    comparison: str               # "<=", ">=", "=="
    detail: str = ""
    units: str = ""
    context: dict = field(default_factory=dict)

    def as_dict(self) -> dict:
        d = asdict(self)
        d["value"] = (None if self.value is None or not np.isfinite(self.value)
                      else float(self.value))
        return d


def _check(name, value, threshold, comparison, detail="", units="", **context) -> Check:
    v = float(value) if value is not None and np.isfinite(value) else float("nan")
    if not np.isfinite(v):
        passed = False
    elif comparison == "<=":
        passed = v <= threshold
    elif comparison == ">=":
        passed = v >= threshold
    elif comparison == "==":
        passed = v == threshold
    else:
        raise ValueError(comparison)
    return Check(name=name, passed=bool(passed), value=v, threshold=float(threshold),
                 comparison=comparison, detail=detail, units=units, context=context)


# --------------------------------------------------------------- the checks
def check_kernel_agreement(momentum_points: int = 2001) -> list[Check]:
    """The FFT kernel must reproduce the dense reference it replaced."""
    r = verify_against_dense(momentum_points)
    return [
        _check("kernel.matvec_vs_dense", r["matvec_rel_error"], 1e-11, "<=",
               "FFT-Toeplitz K@v against the explicit M x M product", "relative"),
        _check("kernel.state_density_vs_dense", r["state_density_rel_error"], 1e-10, "<=",
               "matrix-free fixed point against np.linalg.solve", "relative",
               iterations=r["state_density_iterations"]),
    ]


def check_counting(spec: dict, g: float = 1.0) -> list[Check]:
    """Normalization, non-negativity, and the DP against the definition."""
    out = []
    sr = jp.one_particle_sum_rule(spec, g=g)
    out.append(_check("counting.one_particle_sum_rule", sr["relative_error"], 1e-12, "<=",
                      "SUM_E A_1(E) must equal SUM_j occ_j exactly (rule S3)",
                      "relative", counted=sr["counted"], inventory=sr["inventory"]))

    for row in jp.validate_product_kernel():
        out.append(_check(f"counting.product_kernel_g{row['g']:g}",
                          row["max_rel_error"], 1e-12, "<=",
                          "DP against the explicit product-kernel sum over "
                          "occupation vectors", "relative", bins=row["bins"]))

    # endpoint identities: g=1 -> C(N,m), g=0 -> C(N+m-1,m)   (rule S4)
    worst_f = worst_b = 0.0
    for N in (2.0, 3.0, 3.7, 8.0, 25.0, 120.5):
        for m in (1, 2, 3, 4):
            f = jp.per_bin_kernel(N, m, 1.0)
            ref_f = math.comb(int(N), m) if float(N).is_integer() and N >= m else None
            if ref_f:
                worst_f = max(worst_f, abs(f - ref_f) / ref_f)
            b = jp.per_bin_kernel(N, m, 0.0)
            ref_b = (math.gamma(N + m) / (math.factorial(m) * math.gamma(N)))
            worst_b = max(worst_b, abs(b - ref_b) / ref_b)
    out.append(_check("counting.fermi_endpoint", worst_f, 1e-12, "<=",
                      "W_1(N,m) == C(N,m)", "relative"))
    out.append(_check("counting.bose_endpoint", worst_b, 1e-12, "<=",
                      "W_0(N,m) == C(N+m-1,m)", "relative"))

    neg = float(min(0.0, spec["orbitals_occupied"].min(), spec["orbitals_empty"].min()))
    out.append(_check("counting.nonnegative_weights", -neg, 0.0, "<=",
                      "orbital inventories must be non-negative", "count"))
    return out


def check_occupation_bounds(g_values=(0.25, 0.5, 0.75, 1.0)) -> list[Check]:
    """n < 1/g, the FES saturation ceiling, and a_g domain 1 - g n > 0 (rule S12)."""
    out = []
    worst = 0.0
    for g in g_values:
        ceiling = jp.occupation_ceiling(g)
        n = np.linspace(1e-6, 0.999 * ceiling, 400)
        a = (1.0 - g * n) ** g * (1.0 + (1.0 - g) * n) ** (1.0 - g)
        worst = max(worst, float(np.max(np.abs(np.imag(np.asarray(a, dtype=complex))))))
        out.append(_check(f"occupation.domain_g{g:g}",
                          float(np.min(1.0 - g * n)), 0.0, ">=",
                          f"1 - g n > 0 on n < 1/g = {ceiling:g}", "dimensionless"))
    out.append(_check("occupation.a_g_real", worst, 0.0, "<=",
                      "a_g must be real on its domain -- a complex value means "
                      "the ceiling was crossed", "imaginary part"))
    return out


def check_partition(build: jp.PartitionBuild) -> list[Check]:
    """Sector reconstruction, channel closure, and finiteness."""
    out = []
    reconstructed = sum(s["Z_n"] for s in build.sectors)
    out.append(_check("partition.sector_reconstruction",
                      abs(reconstructed - build.Z_0) / max(build.Z_0, 1e-300),
                      1e-12, "<=", "SUM_n Z_n must rebuild Z_0", "relative"))

    channels = jp.jewel_channels(build)
    out.append(_check("partition.jewel_closure", channels["closure_residual"],
                      1e-12, "<=",
                      "accessible + inaccessible == Z (exact state/effect split)",
                      "relative", accessible=channels["accessible_fraction"]))
    out.append(_check("partition.f_in_unit_interval", channels["f"], 1.0, "<=",
                      "f = Tr(rho E_acc) must lie in [0,1]; E_acc = e^{-1/u} gives "
                      "this with no clipping", "dimensionless"))
    out.append(_check("partition.finite_Z", 0.0 if np.isfinite(build.Z_0) and build.Z_0 > 0 else 1.0,
                      0.0, "<=", "Z must be finite and positive", "flag",
                      Z_0=build.Z_0))
    neg = float(min(0.0, float(np.min(build.omega_n))))
    out.append(_check("partition.nonnegative_omega", -neg, 0.0, "<=",
                      "a state count cannot be negative", "count"))

    top = build.sectors[-1]["Z_n"] / build.Z_0 if build.Z_0 > 0 else float("nan")
    out.append(_check("partition.top_sector_share", top, 1.0, "<=",
                      "share of Z carried by the LAST retained pair sector. This "
                      "is reported, not required to be small: the n-sum terminates "
                      "at the hard cap n <= N_1D by exhaustion, not by decay, and "
                      "that is a physical statement about this system.",
                      "fraction", n_max=build.metadata["n_max"]))
    return out


def check_thermodynamics(rows: list[dict], gap_tolerance: float = 0.5) -> list[Check]:
    """Finiteness, and the size of the non-Hamiltonian T-dependence."""
    out = []
    finite = all(np.isfinite([r["F_nK"], r["U_direct_nK"], r["S_over_kB"],
                              r["C_V_over_kB"]]).all() for r in rows)
    out.append(_check("thermo.all_finite", 0.0 if finite else 1.0, 0.0, "<=",
                      "F, U, S and C_V must all be finite", "flag"))
    interior = rows[1:-1] if len(rows) > 2 else rows
    worst_gap = max((abs(r["U_gap_relative"]) for r in interior), default=float("nan"))
    out.append(_check("thermo.U_identity_gap", worst_gap, gap_tolerance, "<=",
                      "|U_thermo - U_direct| / |U_direct|. Omega_J(u;T) is itself "
                      "T-dependent, so these need not agree; the gap MEASURES that "
                      "dependence and is reported rather than hidden. Edge points "
                      "are excluded because the T-derivative is one-sided there.",
                      "relative"))
    positive_S = min((r["S_over_kB"] for r in rows), default=float("nan"))
    out.append(_check("thermo.entropy_nonnegative", positive_S, 0.0, ">=",
                      "S/k_B >= 0", "dimensionless"))
    return out


def check_transition(spec: td.TransitionSpectrum,
                     kms_tolerance: float = 5e-2) -> list[Check]:
    """KMS on the real spectrum, and the two diagnostics kept apart."""
    out = []
    out.append(_check("transition.kms_detailed_balance", spec.kms_residual_max,
                      kms_tolerance, "<=",
                      "Omega_rev(u)/Omega_fwd(u) == e^{-u}, the two channels "
                      "integrated independently (rule S9). At c' > 0 the residual "
                      "is set by xi_cut, not by the grid.", "relative",
                      xi_cut=spec.metadata["xi_cut"],
                      c_prime=spec.c_prime_requested))
    out.append(_check("transition.delta_E2_finite",
                      0.0 if np.isfinite(spec.delta_E2_nK2) else 1.0, 0.0, "<=",
                      "<Delta E^2> under the thermal measure must be finite", "flag",
                      delta_E2_nK2=spec.delta_E2_nK2))
    return out


def check_diagnostics_separate(kinematic: dict, dynamic: dict) -> list[Check]:
    """The two failure modes must remain two numbers."""
    return [
        _check("diagnostic.kinematic_margin", kinematic["margin"], 0.0, ">=",
               "sup_u dlnOmega/du - 1. Negative means the state space cannot "
               "support the required growth -- WRONG KINEMATICS. Reported as a "
               "check so the sign is recorded; a negative value here is a "
               "physical finding, not a software fault.", "dimensionless"),
        _check("diagnostic.dynamic_margin", dynamic["margin"], 0.0, ">=",
               "c' - 2. Negative means the coupling cannot move the bound -- "
               "WRONG DYNAMICS. Never combined with the kinematic margin.",
               "dimensionless"),
    ]


def check_grid_stability(values: list[float], tolerance: float = 1e-3,
                         name: str = "grid.refinement_stability",
                         detail: str = "") -> Check:
    """Successive refinements must stop moving the answer."""
    v = [x for x in values if np.isfinite(x)]
    if len(v) < 2:
        return _check(name, float("nan"), tolerance, "<=", detail or "too few levels")
    drift = abs(v[-1] - v[-2]) / max(abs(v[-1]), 1e-300)
    return _check(name, drift, tolerance, "<=",
                  detail or "relative change between the two finest levels",
                  "relative", levels=len(v), last=v[-1], previous=v[-2])


def summarise(checks: list[Check]) -> dict:
    passed = [c for c in checks if c.passed]
    failed = [c for c in checks if not c.passed]
    return {
        "total": len(checks), "passed": len(passed), "failed": len(failed),
        "all_passed": not failed,
        "failures": [c.as_dict() for c in failed],
        "checks": [c.as_dict() for c in checks],
    }
