import numpy as np
import pytest

from distributions import thermal_argument
from haldane_wu import haldane_wu_occupation, solve_haldane_wu_log_w


@pytest.mark.parametrize("g", [1e-8, 0.25, 0.5, 0.75, 1.0 - 1e-8])
def test_haldane_wu_solution_satisfies_defining_equation(g):
    beta = 0.8
    chemical_potential = 0.0
    energy = np.array([0.5, 1.0, 2.0, 5.0])

    occupation = haldane_wu_occupation(energy, beta, chemical_potential, g=g)
    w = 1.0 / occupation - g
    x = thermal_argument(energy, beta, chemical_potential)

    residual = g * np.log(w) + (1.0 - g) * np.log1p(w) - x
    np.testing.assert_allclose(residual, np.zeros_like(residual), atol=5e-11)
    assert np.all(w > 0.0)


def test_solver_rejects_endpoint_g_values():
    with pytest.raises(ValueError, match="0 < g < 1"):
        solve_haldane_wu_log_w([1.0], g=0.0)

