"""The Mathematica boundary track must leave auditable artifacts.

M01-M04 previously proved their results on screen and wrote nothing, so a run
left no evidence it happened. Each now has an emitter under
mathematica/scripts/. These tests validate the records when they exist and skip
when they do not, so the suite stays green on a machine with no Wolfram kernel.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import pytest

PROJECT_ROOT = Path(__file__).resolve().parents[1]
MATH_OUT = PROJECT_ROOT / "outputs" / "mathematica"
SCRIPTS = PROJECT_ROOT / "mathematica" / "scripts"

RECORDS = {
    "JWL_M01": "JWL_M01_definitions_record.json",
    "JWL_M02": "JWL_M02_corridor_validation.json",
    "JWL_M03": "JWL_M03_boundary_sensitivity.json",
    "JWL_M04": "JWL_M04_blind_gate.json",
    "JWL_M04B": "JWL_M04B_symbolic_closure.json",
}


def test_every_emitter_script_exists():
    assert (SCRIPTS / "JewelRunner.wl").is_file()
    assert (SCRIPTS / "run_M01_to_M03.wl").is_file()
    for notebook_id in RECORDS:
        assert (SCRIPTS / f"{notebook_id}_emit_record.wl").is_file()


# The notebooks carry their public names, JWL-SYM-###; the emitters keep JWL_M##.
NOTEBOOK_NUMBERS = {
    "JWL_M01": "001",
    "JWL_M02": "002",
    "JWL_M03": "003",
    "JWL_M04": "004",
    "JWL_M04B": "004B",
}
NOT_PUBLISHED = {"JWL_M04"}


@pytest.mark.parametrize("notebook_id,number", sorted(NOTEBOOK_NUMBERS.items()))
def test_notebook_calls_its_emitter(notebook_id, number):
    """A notebook run in the front end must leave the same artifact as a
    headless run, so each notebook has to invoke its own emitter."""
    folder = PROJECT_ROOT / "mathematica" / "notebooks"
    found = sorted(folder.glob(f"JWL-SYM-{number}_*.nb"))
    if not found and notebook_id in NOT_PUBLISHED:
        pytest.skip(f"JWL-SYM-{number} is not included in the public repository")
    assert len(found) == 1, f"JWL-SYM-{number}: {len(found)} notebooks found"
    assert f"{notebook_id}_emit_record.wl" in found[0].read_text(), f"{found[0].name} does not emit a record"


@pytest.mark.parametrize("notebook_id,filename", sorted(RECORDS.items()))
def test_record_passes_if_present(notebook_id, filename):
    path = MATH_OUT / notebook_id / filename
    if not path.is_file():
        pytest.skip(
            f"{notebook_id} has not been run. "
            f"wolframscript -file mathematica/scripts/run_M01_to_M03.wl"
        )
    record = json.loads(path.read_text())
    assert record.get("validation_passed") is True, record


def test_no_emitter_left_a_failure_status():
    for notebook_id in RECORDS:
        status = MATH_OUT / notebook_id / f"{notebook_id}_STATUS.txt"
        assert not status.exists(), f"{notebook_id} aborted: {status.read_text().strip()}"


def test_m04_blind_gate_contract_if_present():
    record_path = MATH_OUT / "JWL_M04" / RECORDS["JWL_M04"]
    if not record_path.is_file():
        pytest.skip("JWL_M04 has not been run")
    record = json.loads(record_path.read_text())
    assert record["sha256_matches"] is True
    assert record["calibration_cancellation_proof"] is True
    assert record["maxwell_bound_proof"] is True
    assert record["alpha_mle_proof"] is True
    assert record["hessian_positive_for_nonzero_leverage"] is True
    assert record["q1_failures"] == []
    assert record["q2_infeasible"] == ["260", "525"]
    assert record["q3_pass"] is False
    assert record["q4_alpha_out_of_bounds"] == ["840"]
    assert record["g5_trend_claim_permitted"] is False


def _iter_python_cross_checks(value, prefix="cross_check"):
    if isinstance(value, dict):
        if {"mathematica", "python_value", "tolerance"} <= set(value):
            yield prefix, value
        for key, child in value.items():
            yield from _iter_python_cross_checks(child, f"{prefix}.{key}")
    elif isinstance(value, list):
        for index, child in enumerate(value):
            yield from _iter_python_cross_checks(child, f"{prefix}[{index}]")


def test_m04b_symbolic_closure_contract_if_present():
    record_path = MATH_OUT / "JWL_M04B" / RECORDS["JWL_M04B"]
    if not record_path.is_file():
        pytest.skip("JWL_M04B has not been run")
    record = json.loads(record_path.read_text())
    cross_check = record["cross_check"]

    assert record["specification_sha256_matches"] is True
    assert cross_check["admissibility_integral"]["verified"] is True
    assert cross_check["monotonicity_proved"]["result"] is True
    assert cross_check["matrix_element_threshold"]["cprime_equals_2c"] is True
    assert cross_check["a_g_endpoints"]["verified"] is True
    assert cross_check["s_prime_identity"]["verified"] is True
    assert cross_check["wu_equivalence"]["verified"] is True
    assert cross_check["stirling_limit"]["verified_by_derivative"] is True
    assert cross_check["generating_function"]["formal_series_verified"] is True
    assert cross_check["generating_function"]["endpoints_ok"] is True
    assert cross_check["heat_kernel_func_eq"]["holds"] is None
    assert cross_check["zeta_strip"]["empty"] is True
    assert cross_check["zeta_strip"]["regulator"] is None
    assert cross_check["integrability_condition"]["route_c_external_curl_zero"] is True
    assert cross_check["anchor_g_from_D"]["relation_verified"] is True
    assert cross_check["anchor_g_from_D"]["fixed_point_derived"] is False

    checks = list(_iter_python_cross_checks(cross_check))
    assert checks, "M04B emitted no numeric Python-vs-Mathematica cross-checks"
    for name, item in checks:
        mathematica = float(item["mathematica"])
        python_value = float(item["python_value"])
        tolerance = float(item["tolerance"])
        assert math.isfinite(mathematica), name
        assert math.isfinite(python_value), name
        assert abs(mathematica - python_value) <= tolerance, (
            f"{name}: Mathematica={mathematica} Python={python_value} tolerance={tolerance}"
        )


def test_m01_symbolic_coefficients_match_the_jwl03_solver():
    """Wolfram implicit differentiation against the Python bisection solver.
    Unlike the Gate 3 recovery, this comparison is not definitional."""
    record_path = MATH_OUT / "JWL_M01" / RECORDS["JWL_M01"]
    log_path = PROJECT_ROOT / "outputs" / "logs" / "JWL_03_haldane_wu_validation.json"
    if not record_path.is_file():
        pytest.skip("JWL_M01 has not been run")
    if not log_path.is_file():
        pytest.skip("JWL_03 has not been run")

    record = json.loads(record_path.read_text())
    log = json.loads(log_path.read_text())

    for symbolic_key, numeric_key in (
        ("be_limit_coefficient_symbolic", "be_limit_coefficient"),
        ("fd_limit_coefficient_symbolic", "fd_limit_coefficient"),
    ):
        symbolic = record.get(symbolic_key)
        numeric = log.get(numeric_key)
        assert symbolic is not None and numeric is not None, (symbolic_key, numeric_key)
        assert abs(symbolic - numeric) / abs(symbolic) < 1e-3, (
            f"{symbolic_key}={symbolic} vs {numeric_key}={numeric}"
        )
