import numpy as np

from distributions import bose_einstein_occupation
from haldane_wu import haldane_wu_occupation


def test_haldane_wu_g_zero_matches_bose_einstein_endpoint():
    beta = 1.7
    chemical_potential = -0.25
    energy = np.array([0.15, 0.5, 1.0, 2.0, 4.0])

    expected = bose_einstein_occupation(energy, beta, chemical_potential)
    actual = haldane_wu_occupation(energy, beta, chemical_potential, g=0.0)

    np.testing.assert_allclose(actual, expected, rtol=1e-13, atol=0.0)


def test_bose_einstein_is_positive_away_from_singularity():
    occupation = bose_einstein_occupation([0.25, 1.0, 2.0], beta=1.0, chemical_potential=0.0)
    assert np.all(occupation > 0.0)

