"""Arithmetic checks for PSD_GATE_AUDIT.md; not a physical PSD model."""

from __future__ import annotations

import json
import math
from pathlib import Path


def main() -> None:
    l_log = 73.028468
    target_mz = 0.8
    k_fit = 1.396
    k_sigma = 0.007

    sech_edge = 1 / math.cosh(l_log)
    sech_two_bit_edge = 1 / math.cosh(2 * math.log(2))
    outside_bound = (1 - target_mz) / (1 - sech_two_bit_edge)
    center_weight = (target_mz - sech_edge) / (1 - sech_edge)
    gamma_ratio = 3 * math.pi * k_fit
    gamma_sigma = 3 * math.pi * k_sigma

    assert math.isclose(sech_two_bit_edge, 8 / 17, rel_tol=1e-14)
    assert math.isclose(outside_bound, 17 / 45, rel_tol=1e-14)
    assert math.isclose(center_weight + (1 - center_weight) * sech_edge, target_mz)

    result = {
        "inputs": {"L_log": l_log, "M_Z_stress_test": target_mz, "K": k_fit, "K_sigma": k_sigma},
        "shape": {
            "sech_full_support_edge": sech_edge,
            "sech_two_bit_edge": sech_two_bit_edge,
            "maximum_energy_weight_outside_two_bits": outside_bound,
            "minimum_energy_weight_inside_two_bits": 1 - outside_bound,
            "center_weight_for_full_support_counterexample": center_weight,
        },
        "friction_inferred_from_fit": {
            "gamma_over_H_gamma_cross": gamma_ratio,
            "sigma_gamma_over_H_gamma_cross": gamma_sigma,
            "gamma_over_bath_only_friction": math.pi * k_fit,
            "sigma_gamma_over_bath_only_friction": math.pi * k_sigma,
            "twice_fractional_K_uncertainty": 2 * k_sigma / k_fit,
        },
    }
    output = Path(__file__).with_suffix(".json")
    output.write_text(json.dumps(result, indent=2) + "\n")
    print(output)


if __name__ == "__main__":
    main()
