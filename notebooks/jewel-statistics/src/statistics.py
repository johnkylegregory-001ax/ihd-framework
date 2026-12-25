"""Statistical scoring helpers for model comparison notebooks."""

from __future__ import annotations

import numpy as np


def chi_square(residuals: object, sigma: object) -> float:
    """Return chi-square for residuals with one-sigma uncertainties."""

    residuals_array = np.asarray(residuals, dtype=float)
    sigma_array = np.asarray(sigma, dtype=float)
    if np.any(sigma_array <= 0):
        raise ValueError("sigma values must be positive.")
    return float(np.sum((residuals_array / sigma_array) ** 2))


def akaike_information_criterion(log_likelihood: float, parameter_count: int) -> float:
    """Return AIC for a fitted model."""

    return 2.0 * parameter_count - 2.0 * log_likelihood


def bayesian_information_criterion(
    log_likelihood: float,
    parameter_count: int,
    observation_count: int,
) -> float:
    """Return BIC for a fitted model."""

    if observation_count <= 0:
        raise ValueError("observation_count must be positive.")
    return parameter_count * float(np.log(observation_count)) - 2.0 * log_likelihood

