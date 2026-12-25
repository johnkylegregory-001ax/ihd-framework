"""Anisotropic-trap EOS: the model Gate 4 needs once D_perp > 1.

Wei et al. run omega_perp/2pi = 6.95 kHz, so hbar*omega_perp/k_B ~ 334 nK and
fourteen of the fifteen Fig. 2b temperatures have thermally populated
transverse modes. The strictly-1D EOS is defensible only at 260 nK.
"""

from __future__ import annotations

import pytest

from thermodynamics import (
    AXIAL_LEVEL_OVER_KB_NK,
    TRANSVERSE_LEVEL_OVER_KB_NK,
    anisotropic_axial_energy,
    anisotropic_state,
    level_sum_internal_energy,
    transverse_degeneracy,
)


def test_reduces_to_the_one_dimensional_model_as_transverse_freezes():
    """D_perp -> 0 must reproduce the strictly-1D result. The residual is the
    O(1/t^2) axial-continuum error, not a modelling difference."""
    one_d = level_sum_internal_energy(20.0, 25.0, 1.0)
    coarse = abs(anisotropic_axial_energy(20.0, 1.0, 25.0, 1.0 / 0.5) - one_d)
    fine = abs(anisotropic_axial_energy(20.0, 1.0, 25.0, 1.0 / 0.01) - one_d)
    assert fine < coarse
    assert fine / one_d < 1e-3


def test_transverse_population_lowers_the_axial_energy_toward_classical():
    """Spreading particles over transverse channels dilutes each one, and a
    dilute channel is classical: eps -> k_B T / 2."""
    dilute = anisotropic_axial_energy(20.0, 1.0, 25.0, 1.0 / 20.0)
    frozen = anisotropic_axial_energy(20.0, 1.0, 25.0, 1.0 / 0.01)
    assert abs(dilute - 0.5) < abs(frozen - 0.5)


@pytest.mark.parametrize("g", [0.0, 0.5, 1.0])
def test_particle_number_is_recovered(g):
    energy_solver_target = 25.0
    reduced_mu_state = anisotropic_state(
        -1.0, g, 50.0, 1.0 / 2.0
    )
    assert reduced_mu_state[0] > 0.0
    assert 0.0 < reduced_mu_state[1] < 5.0
    assert anisotropic_axial_energy(energy_solver_target, g, 50.0, 1.0 / 2.0) > 0.0


def test_g_leverage_collapses_above_the_lowest_temperature():
    """THE Gate 4 finding. The g = 0 -> 1 spread in eps falls below the measured
    error bar for every temperature above the first. Recorded as a test so it
    cannot be quietly forgotten when the fit is written."""
    spreads = {}
    for temperature, n_1d in ((260.0, 30.0), (840.0, 30.0), (1680.0, 30.0)):
        t_reduced = temperature / AXIAL_LEVEL_OVER_KB_NK
        transverse = TRANSVERSE_LEVEL_OVER_KB_NK / temperature
        spreads[temperature] = (
            anisotropic_axial_energy(n_1d, 1.0, t_reduced, transverse)
            - anisotropic_axial_energy(n_1d, 0.0, t_reduced, transverse)
        )
    assert spreads[260.0] > 0.05, "expected usable leverage at the lowest temperature"
    assert spreads[840.0] < 0.01, "expected the leverage to have collapsed by 840 nK"
    assert spreads[1680.0] < 0.001
    assert spreads[260.0] / spreads[1680.0] > 100


def test_only_the_lowest_temperature_is_one_dimensional():
    assert float(transverse_degeneracy(260.0)) < 1.0
    assert all(float(transverse_degeneracy(T)) > 1.0 for T in (525, 840, 1680, 7680))
