"""Shared inputs for the JWL_04B scripts: temperatures and the N_1D map.

Kept in one place so every 4B script uses the SAME n_1d for a given temperature.
Previously each script carried its own copy of this function.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from gate4 import load_fig2e, load_n1d_mapping

# The eight Gate-4 temperatures of Dataset 001.
GATE4_TEMPERATURES_NK = [260, 525, 840, 1330, 1680, 2607, 3102, 3911]

# The three the frozen 4A/rev-8 results quote; 260 nK is the only one the source
# certifies as deep Tonks-Girardeau.
REFERENCE_TEMPERATURES_NK = [260, 840, 3911]


def n1d_for(T_nK: int) -> float:
    """N_1D at a temperature, from fig2b where it exists and the map otherwise."""
    path = f"data/processed/wei_2026/fig2b_epsilon_ntotal__t_{int(T_nK)}nk.csv"
    try:
        frame = pd.read_csv(path)
    except FileNotFoundError:
        centres, values = load_n1d_mapping()
        return float(np.interp(float(T_nK), centres, values))
    n_total = np.sort(frame["n_avg"].to_numpy())
    fig2e = load_fig2e()
    key = int(T_nK)
    if key in fig2e and len(fig2e[key]) == len(n_total):
        return float(np.mean(fig2e[key]))
    return float(np.mean(np.interp(n_total, *load_n1d_mapping())))


def temperature_grid(refine_around: float = 840.0, width: float = 0.35,
                     extra: int = 9) -> list[float]:
    """Gate-4 temperatures plus a refined window around the 840 nK marker.

    The marker region is where a transition, if there is one, would show; a grid
    that only carries the eight Gate-4 points cannot resolve it either way.
    """
    base = [float(t) for t in GATE4_TEMPERATURES_NK]
    lo, hi = refine_around * (1.0 - width), refine_around * (1.0 + width)
    base += list(np.linspace(lo, hi, extra))
    return sorted(set(round(t, 3) for t in base))
