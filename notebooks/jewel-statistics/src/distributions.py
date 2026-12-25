"""Bose-Einstein and Fermi-Dirac occupation distributions."""

from __future__ import annotations

import numpy as np


def as_float_array(value: object) -> np.ndarray:
    """Convert scalar or array-like input to a float ndarray."""

    return np.asarray(value, dtype=float)


def maybe_scalar(value: np.ndarray) -> float | np.ndarray:
    """Return a Python float for scalar results, otherwise return the ndarray."""

    if value.shape == ():
        return float(value)
    return value


def thermal_argument(
    energy: object,
    beta: object,
    chemical_potential: object = 0.0,
) -> np.ndarray:
    """Return ``beta * (energy - chemical_potential)`` with validation."""

    beta_array = as_float_array(beta)
    if np.any(beta_array <= 0):
        raise ValueError("beta must be positive.")

    return beta_array * (as_float_array(energy) - as_float_array(chemical_potential))


def bose_einstein_occupation(
    energy: object,
    beta: object,
    chemical_potential: object = 0.0,
) -> float | np.ndarray:
    """Return the Bose-Einstein occupation ``1 / (exp(x) - 1)``.

    The physical non-condensed domain has ``energy > chemical_potential``. At
    ``energy == chemical_potential`` the returned occupation is infinite.
    """

    x = thermal_argument(energy, beta, chemical_potential)
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        occupation = 1.0 / np.expm1(x)
    return maybe_scalar(occupation)


def fermi_dirac_occupation(
    energy: object,
    beta: object,
    chemical_potential: object = 0.0,
) -> float | np.ndarray:
    """Return the Fermi-Dirac occupation ``1 / (exp(x) + 1)``."""

    x = thermal_argument(energy, beta, chemical_potential)
    out = np.empty_like(x, dtype=float)
    positive = x > 0
    out[positive] = np.exp(-x[positive]) / (1.0 + np.exp(-x[positive]))
    out[~positive] = 1.0 / (1.0 + np.exp(x[~positive]))
    return maybe_scalar(out)

