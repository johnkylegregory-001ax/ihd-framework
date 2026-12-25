"""Jewel occupation model entry points.

The current baseline Jewel recovery model is the constant-``g`` Haldane-Wu
occupation. Dynamic accessibility extensions belong in `JWL_10` and later.
"""

from __future__ import annotations

from haldane_wu import haldane_wu_occupation


def jewel_occupation(
    energy: object,
    beta: object,
    chemical_potential: object = 0.0,
    *,
    g: float,
):
    """Return the current baseline Jewel occupation model."""

    return haldane_wu_occupation(energy, beta, chemical_potential, g=g)

