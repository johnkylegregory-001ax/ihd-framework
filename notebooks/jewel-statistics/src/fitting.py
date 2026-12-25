"""Fitting interfaces for later Jewel notebooks.

Experimental fits intentionally start in `JWL_04`, after ingestion and endpoint
checks are reviewed.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class FitResult:
    """Container for future model-fit outputs."""

    model_name: str
    parameters: dict[str, float]
    log_likelihood: float
    chi_square: float
    degrees_of_freedom: int


def require_fit_stage_ready() -> None:
    """Stage gate for notebooks that would otherwise fit experimental data."""

    raise NotImplementedError(
        "Experimental fitting is staged for JWL_04 and later after JWL_01-JWL_03 validation."
    )

