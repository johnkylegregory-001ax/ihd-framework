"""Haldane-Wu fractional exclusion occupation distribution."""

from __future__ import annotations

import numpy as np

from distributions import (
    as_float_array,
    bose_einstein_occupation,
    fermi_dirac_occupation,
    maybe_scalar,
    thermal_argument,
)


def stable_softplus(x: np.ndarray) -> np.ndarray:
    """Compute ``log(1 + exp(x))`` without overflow."""

    x = as_float_array(x)
    out = np.empty_like(x, dtype=float)
    positive = x > 0
    out[positive] = x[positive] + np.log1p(np.exp(-x[positive]))
    out[~positive] = np.log1p(np.exp(x[~positive]))
    return out


def haldane_wu_residual(log_w: np.ndarray, x: np.ndarray, g: float) -> np.ndarray:
    """Return the log-space Haldane-Wu residual."""

    return g * log_w + (1.0 - g) * stable_softplus(log_w) - x


def solve_haldane_wu_log_w(
    x: object,
    g: float,
    *,
    tolerance: float = 1e-12,
    max_iterations: int = 256,
) -> float | np.ndarray:
    """Solve ``g log(w) + (1-g) log(1+w) = x`` for ``log(w)``.

    For ``0 < g < 1`` the residual is continuous and strictly increasing over
    log-space, so bisection gives a robust positive-``w`` solution.
    """

    if g <= 0.0 or g >= 1.0:
        raise ValueError("solve_haldane_wu_log_w requires 0 < g < 1.")
    if tolerance <= 0.0:
        raise ValueError("tolerance must be positive.")
    if max_iterations <= 0:
        raise ValueError("max_iterations must be positive.")

    x_array = as_float_array(x)
    solution = np.empty_like(x_array, dtype=float)

    finite = np.isfinite(x_array)
    solution[x_array == np.inf] = np.inf
    solution[x_array == -np.inf] = -np.inf
    solution[~finite & np.isnan(x_array)] = np.nan

    if not np.any(finite):
        return maybe_scalar(solution)

    x_finite = x_array[finite]
    lower = np.minimum.reduce(
        [
            x_finite / g - 2.0,
            x_finite - 2.0,
            np.full_like(x_finite, -64.0),
        ]
    )
    upper = np.maximum.reduce([x_finite + 2.0, np.full_like(x_finite, 64.0)])

    for _ in range(64):
        lower_residual = haldane_wu_residual(lower, x_finite, g)
        if np.all(lower_residual <= 0.0):
            break
        expand = lower_residual > 0.0
        lower[expand] -= 2.0 * np.maximum(1.0, np.abs(lower[expand]))

    for _ in range(64):
        upper_residual = haldane_wu_residual(upper, x_finite, g)
        if np.all(upper_residual >= 0.0):
            break
        expand = upper_residual < 0.0
        upper[expand] += 2.0 * np.maximum(1.0, np.abs(upper[expand]))

    lower_residual = haldane_wu_residual(lower, x_finite, g)
    upper_residual = haldane_wu_residual(upper, x_finite, g)
    if np.any(lower_residual > 0.0) or np.any(upper_residual < 0.0):
        raise RuntimeError("failed to bracket the Haldane-Wu root.")

    for _ in range(max_iterations):
        midpoint = (lower + upper) / 2.0
        residual = haldane_wu_residual(midpoint, x_finite, g)

        move_lower = residual < 0.0
        lower[move_lower] = midpoint[move_lower]
        upper[~move_lower] = midpoint[~move_lower]

        width = upper - lower
        scale = 1.0 + np.maximum(np.abs(lower), np.abs(upper))
        if np.all(width <= tolerance * scale):
            break

    solution[finite] = (lower + upper) / 2.0
    return maybe_scalar(solution)


def haldane_wu_occupation(
    energy: object,
    beta: object,
    chemical_potential: object = 0.0,
    *,
    g: float,
    tolerance: float = 1e-12,
    max_iterations: int = 256,
) -> float | np.ndarray:
    """Return the Haldane-Wu occupation ``n = 1 / (w + g)``.

    The auxiliary variable ``w > 0`` is defined by
    ``w**g * (1 + w)**(1 - g) = exp(beta * (energy - chemical_potential))``.
    The endpoint values recover Bose-Einstein for ``g = 0`` and Fermi-Dirac for
    ``g = 1``.
    """

    if not np.isfinite(g):
        raise ValueError("g must be finite.")
    if g < 0.0 or g > 1.0:
        raise ValueError("g must be in the interval [0, 1].")

    if g == 0.0:
        return bose_einstein_occupation(energy, beta, chemical_potential)
    if g == 1.0:
        return fermi_dirac_occupation(energy, beta, chemical_potential)

    x = thermal_argument(energy, beta, chemical_potential)
    log_w = solve_haldane_wu_log_w(
        x,
        g,
        tolerance=tolerance,
        max_iterations=max_iterations,
    )

    with np.errstate(over="ignore", invalid="ignore"):
        w = np.exp(log_w)
        occupation = 1.0 / (w + g)
    return maybe_scalar(occupation)

