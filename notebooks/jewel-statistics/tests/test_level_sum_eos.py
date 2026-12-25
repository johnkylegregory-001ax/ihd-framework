"""Level-sum EOS -- the Gate 4 fit model per GATE4_PREREGISTRATION rev 2 section 2b."""

from __future__ import annotations

import pytest

from thermodynamics import (
    RECOIL_ENERGY_OVER_KB_NK,
    level_sum_internal_energy,
    level_sum_total_energy,
    recoil_units_to_reduced,
    reduced_energy_per_particle,
    solve_beta_mu_for_number,
    transverse_degeneracy,
)


@pytest.mark.parametrize("y", [2.0, 10.0])
@pytest.mark.parametrize("g", [0.0, 1.0])
def test_level_sum_converges_to_the_closed_form(y, g):
    """The closed form is the t -> infinity limit of the level sum."""
    coarse = abs(level_sum_total_energy(y * 25.0, 25.0, g) - reduced_energy_per_particle(y * 25.0, 25.0, g))
    fine = abs(level_sum_total_energy(y * 2000.0, 2000.0, g) - reduced_energy_per_particle(y * 2000.0, 2000.0, g))
    assert fine < coarse, "level sum did not approach the closed form as t grew"
    assert fine < 1e-3


def test_fermionic_side_matches_the_closed_form_tightly():
    """With the exclusion ceiling capping level occupations, the continuum form
    is excellent: relative agreement at the 1e-10 level by t = 2000."""
    level = level_sum_total_energy(10.0 * 2000.0, 2000.0, 1.0)
    closed = reduced_energy_per_particle(10.0 * 2000.0, 2000.0, 1.0)
    assert abs(level - closed) / abs(level) < 1e-9


def test_bosonic_side_is_where_the_closed_form_fails():
    """Documented in rev 2 section 2b: this is why the fit uses the level sum."""
    t, y = 25.0, 10.0
    relative = abs(
        level_sum_total_energy(y * t, t, 0.0) - reduced_energy_per_particle(y * t, t, 0.0)
    ) / level_sum_total_energy(y * t, t, 0.0)
    assert relative > 1e-2, "expected the closed form to be inadequate here"


def test_internal_energy_is_half_the_total():
    """Virial theorem in a harmonic trap: <E_kin> = <E_pot>, any statistics.
    Fig. 2b reports the internal (kinetic) part only."""
    for g in (0.0, 0.5, 1.0):
        total = level_sum_total_energy(2000.0, 200.0, g)
        internal = level_sum_internal_energy(2000.0, 200.0, g)
        assert abs(internal - 0.5 * total) < 1e-12


def test_bose_gas_rejects_mu_above_the_ground_level():
    """No exclusion ceiling at g = 0, so mu above the lowest level is unbounded.
    Fail loudly rather than returning negative occupations."""
    from thermodynamics import level_sum_state

    ground = 0.5 / 25.0
    with pytest.raises(ValueError, match="ground level"):
        level_sum_state(25.0, ground + 0.1, 0.0)
    # just below the ground level is fine
    assert level_sum_state(25.0, ground - 1e-6, 0.0)[0] > 0.0


def test_beta_mu_solver_recovers_the_requested_number():
    for g in (0.0, 0.5, 1.0):
        for n_target in (50.0, 2000.0):
            from thermodynamics import level_sum_state

            beta_mu = solve_beta_mu_for_number(n_target, 200.0, g)
            recovered = level_sum_state(200.0, beta_mu, g)[0]
            assert abs(recovered - n_target) / n_target < 1e-6


def test_recoil_conversion():
    """Fig. 2b eps is in E_r; the model predicts E/(N k_B T)."""
    assert abs(RECOIL_ENERGY_OVER_KB_NK - 703.06) < 0.01
    assert abs(float(recoil_units_to_reduced(0.2477, 260.0)) - 0.2477 * 703.06 / 260.0) < 1e-12


def test_transverse_degeneracy_flags_the_1d_domain():
    """Only the lowest temperature has the tubes transversally frozen."""
    assert float(transverse_degeneracy(260.0)) < 1.0
    assert float(transverse_degeneracy(525.0)) > 1.0
    assert float(transverse_degeneracy(7680.0)) > 20.0
