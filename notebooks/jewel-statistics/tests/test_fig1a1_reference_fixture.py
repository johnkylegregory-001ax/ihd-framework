"""Fig1a1 as a Gate 3 solver fixture, not a Gate 4 experimental target.

`Fig1a1_f(epsilon)-epsilon.xlsx` contains four THEORY curves on a shared
epsilon grid -- BE (alpha=0), Anyon (alpha=0.2), Anyon (alpha=0.5),
FD (alpha=1) -- and no experimental row and no error bars. Fitting Haldane-Wu
to the anyon rows recovers the alpha printed in their own labels at machine
precision, so it cannot serve as a blind experimental test.

It is, however, an excellent independent reference for the solver: an
exact Haldane-Wu occupation table at known g, produced by someone else's code.
That is what these tests use it for.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from haldane_wu import haldane_wu_occupation

PROJECT_ROOT = Path(__file__).resolve().parents[1]
FIG1A1 = PROJECT_ROOT / "data" / "processed" / "wei_2026" / "fig1a1_f_epsilon_epsilon__sheet1.csv"

REFERENCE_ROWS = {"Anyon (α=0.2)": 0.2, "Anyon (α=0.5)": 0.5}


def _load():
    if not FIG1A1.exists():
        pytest.skip(f"missing ingested fixture: {FIG1A1}")
    frame = pd.read_csv(FIG1A1)
    labels = frame.iloc[:, 0].astype(str).tolist()
    epsilon = frame.iloc[0, 1:].astype(float).to_numpy()
    return frame, labels, epsilon


def test_fig1a1_contains_no_experimental_row():
    """Guard: if an experimental row ever appears, this fixture must be revisited."""
    _, labels, _ = _load()
    assert labels[0] == "epsilon"
    assert set(labels[1:]) == {"BE (α=0)", "Anyon (α=0.2)", "Anyon (α=0.5)", "FD (α=1)"}


@pytest.mark.parametrize("label,g_true", sorted(REFERENCE_ROWS.items()))
def test_solver_reproduces_fig1a1_reference_curve(label, g_true):
    frame, labels, epsilon = _load()
    reference = frame.iloc[labels.index(label), 1:].astype(float).to_numpy()

    keep = np.isfinite(reference) & np.isfinite(epsilon) & (reference > 1e-6)
    x, y = epsilon[keep], reference[keep]

    predicted = np.asarray(haldane_wu_occupation(x, 1.0, 0.0, g=g_true))
    log_rms = float(np.sqrt(np.mean((np.log(predicted) - np.log(y)) ** 2)))
    assert log_rms < 1e-11, f"{label}: log-RMS {log_rms:.3e}"


@pytest.mark.parametrize("label,g_true", sorted(REFERENCE_ROWS.items()))
def test_recovering_g_from_fig1a1_is_definitional_not_evidential(label, g_true):
    """Scanning g against these rows returns the label. Recorded so no later
    notebook can mistake this recovery for an experimental confirmation."""
    frame, labels, epsilon = _load()
    reference = frame.iloc[labels.index(label), 1:].astype(float).to_numpy()
    keep = np.isfinite(reference) & np.isfinite(epsilon) & (reference > 1e-6)
    x, y = epsilon[keep], reference[keep]

    grid = np.linspace(0.01, 0.99, 981)
    residuals = [
        np.sqrt(np.mean((np.log(np.asarray(haldane_wu_occupation(x, 1.0, 0.0, g=g))) - np.log(y)) ** 2))
        for g in grid
    ]
    recovered = float(grid[int(np.argmin(residuals))])
    assert abs(recovered - g_true) < 5e-3
    assert min(residuals) < 1e-11
