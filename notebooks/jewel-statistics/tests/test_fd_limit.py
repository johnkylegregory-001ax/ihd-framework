import numpy as np

from distributions import fermi_dirac_occupation
from haldane_wu import haldane_wu_occupation


def test_haldane_wu_g_one_matches_fermi_dirac_endpoint():
    beta = 1.7
    chemical_potential = -0.25
    energy = np.array([0.15, 0.5, 1.0, 2.0, 4.0])

    expected = fermi_dirac_occupation(energy, beta, chemical_potential)
    actual = haldane_wu_occupation(energy, beta, chemical_potential, g=1.0)

    np.testing.assert_allclose(actual, expected, rtol=1e-13, atol=0.0)


def test_fermi_dirac_occupation_is_between_zero_and_one():
    occupation = fermi_dirac_occupation([-10.0, 0.0, 10.0], beta=1.0, chemical_potential=0.0)
    assert np.all(occupation > 0.0)
    assert np.all(occupation < 1.0)

