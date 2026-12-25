"""Stage 1: Wei et al. pipeline replication, up to but not including alpha."""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pytest

from wei_replication import (
    RECOIL_ENERGY_NK,
    axial_level_nk,
    linear_slope_and_intercept,
    apply_transverse_correction,
    reduced_temperature,
    reduced_variable,
    transverse_degeneracy_factor,
)

PROJECT_ROOT = Path(__file__).resolve().parents[1]
STAGE1 = PROJECT_ROOT / "outputs" / "logs" / "JWL_04_stage1_replication.json"


def test_reduction_collapses_to_a_single_variable():
    """Methods C presents two reduced parameters. For this observable the
    scattering length cancels and xi_gamma * xi_T = 1/sqrt(2 pi y)."""
    for temperature in (260.0, 1680.0, 7680.0):
        for n_1d in (6.0, 20.0, 47.0):
            y = n_1d / reduced_temperature(temperature)
            assert abs(
                abs(float(reduced_variable(n_1d, temperature))) - 1.0 / math.sqrt(2 * math.pi * y)
            ) < 1e-12


def test_constants():
    assert abs(RECOIL_ENERGY_NK - 703.06) < 0.05
    assert abs(axial_level_nk(213.0) - 10.222) < 0.005


def test_weighted_linear_fit_recovers_a_known_line():
    x = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
    slope, intercept, _ = linear_slope_and_intercept(x, 3.0 * x + 7.0)
    assert abs(slope - 3.0) < 1e-12
    assert abs(intercept - 7.0) < 1e-12


def test_transverse_correction_imposes_an_inverse_square_temperature_factor():
    """alpha~ = alpha/D_perp^2 with D_perp proportional to T. Doubling T divides
    the corrected parameter by four regardless of the data. Recorded because it
    is what a trend test on the corrected parameter would mostly be measuring."""
    a_low = float(apply_transverse_correction(1.0, 1000.0))
    a_high = float(apply_transverse_correction(1.0, 2000.0))
    assert abs(a_low / a_high - 4.0) < 1e-9
    assert float(transverse_degeneracy_factor(2000.0)) / float(transverse_degeneracy_factor(1000.0)) == pytest.approx(2.0)


def test_stage1_reproduces_the_published_slope():
    if not STAGE1.is_file():
        pytest.skip("run scripts/stage1_replication.py first")
    report = json.loads(STAGE1.read_text())
    exact = report["exact_260nk"]
    assert exact["relative_difference"] < 0.05, exact
    assert exact["relative_difference"] < 2.0 * exact["our_slope_error"] / abs(exact["paper_slope"])


def test_stage1_recovers_the_stated_trap_frequency():
    if not STAGE1.is_file():
        pytest.skip("run scripts/stage1_replication.py first")
    report = json.loads(STAGE1.read_text())
    best = report["omega_z_recovery"]["fits"]["0.3V"]["omega_z_at_260nk_hz"]
    assert abs(best - 213.0) / 213.0 < 0.05, f"recovered {best} Hz against the paper's 213 Hz"


def test_stage1_extracted_no_statistical_parameter():
    """The blind must survive stage 1."""
    if not STAGE1.is_file():
        pytest.skip("run scripts/stage1_replication.py first")
    text = STAGE1.read_text().lower()
    for forbidden in ("alpha_value", "fitted_alpha", "alpha_t", "exclusion_parameter"):
        assert forbidden not in text


BLIND_FIT = PROJECT_ROOT / "outputs" / "fits" / "JWL_04_blind_fit.json"


def test_blind_fit_is_hashed_and_unmodified():
    if not BLIND_FIT.is_file():
        pytest.skip("run scripts/run_gate4_blind_fit.py first")
    import hashlib

    digest_file = BLIND_FIT.with_suffix(".sha256")
    assert digest_file.is_file(), "the blind fit is not hashed"
    assert hashlib.sha256(BLIND_FIT.read_bytes()).hexdigest() == digest_file.read_text().split()[0], (
        "JWL_04_blind_fit.json changed after hashing; the Gate 4 result is not blind"
    )


def test_blind_fit_never_read_the_sealed_figures():
    """The record may SAY the sealed figures were not read; it must not contain
    their data. Check for the file paths and column names, not the figure name."""
    if not BLIND_FIT.is_file():
        pytest.skip("run scripts/run_gate4_blind_fit.py first")
    text = BLIND_FIT.read_text().lower()
    for forbidden in ("fig3b1_alpha_t", "fig3b2_alpha_t", "alpha_t.csv",
                      "fig3b1_alpha-t.txt", "fig3b2_alpha-t.txt", "yy_lda", "experror"):
        assert forbidden not in text, forbidden

    # Prose saying "Fig3b1 was not read" is fine; a PATH to it is not. Check
    # for the actual filenames the loaders would use, not the figure's name.
    sealed_paths = ("fig3b1_alpha_t", "fig3b2_alpha_t",
                    "fig3b1_alpha-t", "fig3b2_alpha-t")
    for name in ("scripts/run_gate4_blind_fit.py", "src/gate4.py"):
        blob = (PROJECT_ROOT / name).read_text().lower()
        for sealed in sealed_paths:
            assert sealed not in blob, f"{name} references the sealed file {sealed}"


def test_rev5_blind_fit_applies_registered_gates():
    """Rev 5 replaced the rev 4 alpha_raw/alpha_tilde route with a
    calibration-free K gate. The sealed output should record the screening
    result, not resurrect the superseded correction-identity test."""
    if not BLIND_FIT.is_file():
        pytest.skip("run notebooks/JWL_04_Blind_Occupation_Fit.ipynb first")
    import json

    report = json.loads(BLIND_FIT.read_text())
    rows = report["temperatures"]
    summary = report["summary"]

    assert "rev 5" in report["preregistration"]
    assert summary["Q1_failures"] == []
    assert summary["Q2_infeasible"] == ["260", "525"]
    assert summary["Q3_pass"] is False
    assert summary["Q4_alpha_out_of_bounds"] == ["840"]
    assert summary["survivors"] == ["1330", "1680", "2607", "3102", "3911"]
    assert summary["G5_trend_claim_permitted"] is False

    for row in rows.values():
        assert row["Q1_relative_difference"] < 0.10

    for temperature in summary["Q2_infeasible"]:
        assert rows[temperature]["Q2_feasible"] is False
        assert rows[temperature]["alpha"] is None
        assert rows[temperature]["omega_z_hz"] is None

    for temperature in summary["survivors"]:
        assert rows[temperature]["Q2_feasible"] is True
        assert 0.0 <= rows[temperature]["alpha"] <= 1.0

    for temperature in summary["Q4_alpha_out_of_bounds"]:
        assert rows[temperature]["Q2_feasible"] is True
        assert rows[temperature]["alpha"] > 1.0
