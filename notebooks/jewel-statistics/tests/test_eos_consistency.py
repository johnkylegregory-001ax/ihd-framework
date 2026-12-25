"""Equation-of-state checks for JWL_06 / JWL_M06.

The Gate 4 pre-registration requires the EOS to be derived symbolically and the
Python and Wolfram forms to agree to 1e-10 BEFORE any experimental point is
touched. These tests are that requirement, made executable.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

import pytest

from thermodynamics import (
    PI_SQUARED_OVER_SIX,
    dilogarithm,
    energy_per_particle_in_trap_quanta,
    eos_exclusion_part,
    eos_universal_part,
    level_convention_offset,
    reduced_energy_per_particle,
    statistic_sensitive_slope,
)

PROJECT_ROOT = Path(__file__).resolve().parents[1]
WOLFRAM_GRID = PROJECT_ROOT / "outputs" / "mathematica" / "JWL_M06" / "JWL_M06_eos_grid.csv"
TOLERANCE = 1e-10


# --------------------------------------------------------------------- Li2
@pytest.mark.parametrize(
    "z,expected",
    [
        (0.0, 0.0),
        (0.5, 0.5822405264650125),
        (1.0, PI_SQUARED_OVER_SIX),
        (0.25, 0.2676526390827326),
        (0.9, 1.2997147230049588),
    ],
)
def test_dilogarithm_reference_values(z, expected):
    assert abs(dilogarithm(z) - expected) < 1e-13


def test_dilogarithm_rejects_out_of_range():
    with pytest.raises(ValueError):
        dilogarithm(1.5)


# ------------------------------------------------------------- separation
@pytest.mark.parametrize("y", [0.05, 0.5, 2.0, 10.0, 60.0])
@pytest.mark.parametrize("g", [0.0, 0.2, 0.5, 0.8, 1.0])
def test_g_enters_only_through_the_linear_term(y, g):
    """The whole content of JWL_M06: E/(N kT) - F(y) must equal (g/2) y exactly."""
    residual = reduced_energy_per_particle(y, 1.0, g) - eos_universal_part(y)
    assert abs(residual - 0.5 * g * y) < 1e-14
    assert abs(eos_exclusion_part(y, g) - 0.5 * g * y) < 1e-15


def test_universal_part_carries_no_g():
    """F(y) must be identical for every g -- it is not a function of g at all."""
    for y in (0.3, 3.0, 30.0):
        values = {
            reduced_energy_per_particle(y, 1.0, g) - eos_exclusion_part(y, g)
            for g in (0.0, 0.31, 0.77, 1.0)
        }
        assert max(values) - min(values) < 1e-14


# ---------------------------------------------------------------- limits
def test_bose_degenerate_limit():
    """g = 0, deeply degenerate: E -> (pi^2/6) t kT, so y * E/(N kT) -> pi^2/6."""
    for y in (200.0, 500.0):
        assert abs(y * reduced_energy_per_particle(y, 1.0, 0.0) - PI_SQUARED_OVER_SIX) < 1e-8


def test_fermi_degenerate_limit():
    """g = 1, T -> 0: E -> N^2 hbar omega / 2, so E/(N kT) -> y/2."""
    for y in (200.0, 500.0):
        assert abs(reduced_energy_per_particle(y, 1.0, 1.0) / y - 0.5) < 1e-2
        assert reduced_energy_per_particle(y, 1.0, 1.0) > y / 2


def test_trap_quanta_form_is_consistent():
    n_total, t_reduced, g = 5000.0, 500.0, 0.4
    assert math.isclose(
        energy_per_particle_in_trap_quanta(n_total, t_reduced, g),
        t_reduced * reduced_energy_per_particle(n_total, t_reduced, g),
        rel_tol=1e-15,
    )


def test_level_convention_offset_is_g_free_and_slope_preserving():
    for t in (200.0, 1000.0):
        assert math.isclose(level_convention_offset(t), 0.5 / t, rel_tol=1e-15)


def test_slope_matches_a_numerical_derivative():
    """statistic_sensitive_slope must be d/dy of the EOS."""
    h = 1e-6
    for y in (0.5, 2.0, 10.0):
        for g in (0.0, 0.5, 1.0):
            numeric = (
                reduced_energy_per_particle(y + h, 1.0, g)
                - reduced_energy_per_particle(y - h, 1.0, g)
            ) / (2 * h)
            assert abs(statistic_sensitive_slope(y, g) - numeric) < 1e-7


def test_slope_separates_g_with_unit_leverage():
    """d(slope)/dg == 1/2 exactly, so a measured slope maps onto g directly."""
    for y in (0.5, 5.0, 40.0):
        assert abs(
            (statistic_sensitive_slope(y, 1.0) - statistic_sensitive_slope(y, 0.0)) - 0.5
        ) < 1e-12


# ------------------------------------------------- Python vs Wolfram, 1e-10
def test_python_and_wolfram_eos_agree():
    if not WOLFRAM_GRID.is_file():
        pytest.skip(
            "JWL_M06 has not been run. "
            "wolframscript -file mathematica/scripts/JWL_M06_emit_record.wl"
        )
    worst_value = worst_slope = 0.0
    with WOLFRAM_GRID.open() as handle:
        rows = list(csv.DictReader(handle))
    assert rows, "Wolfram EOS grid is empty"

    for row in rows:
        y = float(row["y_N_over_t"])
        g = float(row["g"])
        wolfram_value = float(row["E_over_NkT"])
        wolfram_slope = float(row["dE_dy"])

        python_value = reduced_energy_per_particle(y, 1.0, g)
        python_slope = statistic_sensitive_slope(y, g)

        worst_value = max(worst_value, abs(python_value - wolfram_value) / abs(wolfram_value))
        worst_slope = max(worst_slope, abs(python_slope - wolfram_slope) / max(abs(wolfram_slope), 1e-12))

    assert worst_value < TOLERANCE, f"EOS value disagreement {worst_value:.3e}"
    assert worst_slope < TOLERANCE, f"EOS slope disagreement {worst_slope:.3e}"
