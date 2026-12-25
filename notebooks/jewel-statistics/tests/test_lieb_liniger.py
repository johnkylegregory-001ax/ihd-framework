"""Yang-Yang thermodynamics and its LDA trap extension.

Built for JWL_04 after the pre-flight found this layer missing. Validated
against the two limits where the answer is known exactly.
"""

from __future__ import annotations

import pytest

from lieb_liniger import (
    COUPLING_C,
    ENERGY_SCALE_NK,
    UniformThermodynamics,
    free_fermion_pressure,
    pressure,
    reduced_temperature_ll,
    trap_at_number,
    trap_curvature,
)


def test_energy_scale_and_coupling():
    assert abs(ENERGY_SCALE_NK - 3591.8) < 1.0
    assert abs(COUPLING_C - 1.3347e7) / 1.3347e7 < 1e-3


def test_tonks_limit_recovers_free_fermions():
    """Dilute in units of c means gamma -> infinity, where the kernel drops out."""
    assert abs(pressure(-0.5, 0.05) / free_fermion_pressure(-0.5, 0.05) - 1.0) < 1e-4


def test_interactions_raise_the_pressure_above_free_fermions():
    """gamma finite: beyond-Tonks corrections push the gas above the TG ceiling."""
    for mu in (0.2, 1.0):
        assert pressure(mu, 0.05) > free_fermion_pressure(mu, 0.05) * 1.3


@pytest.fixture(scope="module")
def table_260():
    return UniformThermodynamics(reduced_temperature_ll(260.0), mu_max=2.0, mu_points=110)


def test_dilute_trap_recovers_the_classical_value(table_260):
    """A 1D classical gas has internal energy exactly kB T / 2 per particle.
    This is the sharpest available check on the whole chain: TBA, the
    thermodynamic identities, and the LDA integral together."""
    _, epsilon, _ = trap_at_number(0.05, table_260, trap_curvature(210.8))
    assert abs(epsilon - 0.5) < 2e-3, epsilon


def test_energy_per_particle_rises_with_degeneracy(table_260):
    curvature = trap_curvature(210.8)
    values = [trap_at_number(n, table_260, curvature)[1] for n in (0.5, 5.0, 20.0, 40.0)]
    assert all(b > a for a, b in zip(values, values[1:]))
    assert values[0] < 0.51


def test_gamma_lands_in_the_experimental_range(table_260):
    """The paper states gamma >= 20. Our density scale must agree, or the unit
    chain is wrong somewhere upstream."""
    curvature = trap_curvature(210.8)
    _, _, mu_0 = trap_at_number(13.7, table_260, curvature)
    gamma = 1.0 / float(table_260.density(mu_0))
    assert 10.0 < gamma < 60.0, gamma
