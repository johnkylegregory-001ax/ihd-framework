import numpy as np

from distributions import bose_einstein_occupation, fermi_dirac_occupation
from haldane_wu import haldane_wu_occupation


def test_endpoint_limits_are_numerically_continuous_away_from_singularity():
    beta = 1.2
    chemical_potential = 0.0
    energy = np.array([0.8, 1.5, 3.0, 6.0])

    nearly_bose = haldane_wu_occupation(energy, beta, chemical_potential, g=1e-8)
    bose = bose_einstein_occupation(energy, beta, chemical_potential)
    np.testing.assert_allclose(nearly_bose, bose, rtol=2e-7, atol=2e-8)

    nearly_fermi = haldane_wu_occupation(energy, beta, chemical_potential, g=1.0 - 1e-8)
    fermi = fermi_dirac_occupation(energy, beta, chemical_potential)
    np.testing.assert_allclose(nearly_fermi, fermi, rtol=2e-8, atol=2e-8)


def test_fractional_haldane_wu_occupation_respects_exclusion_bound():
    g = 0.4
    occupation = haldane_wu_occupation([-20.0, 0.0, 20.0], beta=1.0, chemical_potential=0.0, g=g)

    assert np.all(occupation >= 0.0)
    assert np.all(occupation <= 1.0 / g)
