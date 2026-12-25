#!/usr/bin/env python3
"""Stage 1 of the Gate 4 plan: replicate Wei et al.'s pipeline through Fig2d.

This is METHOD VALIDATION, not the blind fit. It stops before any statistical
parameter is extracted, so it touches nothing behind the JWL_05 blind. It uses
only Fig2b (raw eps vs N_total), Fig2e (experimental N_1D), FigS2a (the
N_total -> N_1D mapping) and Fig2d_slope_experiment (their extracted slopes).

What it establishes:
  1. Their Fig2d slope is reproducible from Fig2b by our own weighted linear fit.
  2. The Methods C dimensional reduction collapses to a single variable:
         xi_gamma * xi_T = 1/sqrt(2 pi y),   y = N_1D/t,  t = kB T/(hbar w_z)
     so their two-argument universal function is a one-argument one, and the
     scattering length cancels out of the observable entirely.
  3. omega_z(T), which the paper never tabulates, can be recovered from the
     published slopes.

Run:  .venv/bin/python scripts/stage1_replication.py
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from wei_replication import (  # noqa: E402
    RECOIL_ENERGY_NK,
    axial_level_nk,
    linear_slope_and_intercept,
    recoil_slope_to_dimensionless,
    reduced_temperature,
    reduced_variable,
)

RAW = ROOT / "data" / "raw" / "wei_2026" / "extracted" / "origin_data"
PROCESSED = ROOT / "data" / "processed" / "wei_2026"
KB_OVER_H = 20.8366           # Hz per nK
ZERO_CROSSING_CUT = 0.15      # |slope| below this carries no calibration signal


def _bracketed(text: str, key: str) -> np.ndarray:
    return np.array([float(v) for v in re.search(rf"{key}\s*:\s*\[([^\]]*)\]", text).group(1).split(",")])


def load_mappings():
    text = (RAW / "FigS2a_N1D-Ntotal.txt").read_text()
    n_total = _bracketed(text, "Ntotal")
    return n_total, {
        "0.3V": _bracketed(text, "0.3V"),
        "0.7V": _bracketed(text, r"0\.7"),
        "3.5V": _bracketed(text, "3.5V"),
        "5.5V": _bracketed(text, "5.5V"),
    }


def load_paper_slopes():
    text = (RAW / "Fig2d_slope_experiment.txt").read_text()
    return dict(zip(_bracketed(text, "T").astype(int), _bracketed(text, "y")))


def load_fig2e_n1d():
    import openpyxl

    book = openpyxl.load_workbook(RAW / "Fig2e_tilde{epsilon}-N1D.xlsx", read_only=True)
    out = {}
    for sheet in book.sheetnames:
        for row in book[sheet].iter_rows(values_only=True):
            if row and str(row[0]).strip() == "N1D":
                out[int(sheet.replace("T=", "").replace("nK", ""))] = np.sort(
                    np.array([float(v) for v in row[1:] if v is not None])
                )
                break
    return out


def main() -> int:
    n_total_grid, mappings = load_mappings()
    paper = load_paper_slopes()
    fig2e = load_fig2e_n1d()
    report = {"stage": "wei_pipeline_replication", "blind": "no statistical parameter extracted"}

    # ---- 1. exact check at 260 nK, where Fig2b and Fig2e pair one-to-one ----
    frame = pd.read_csv(PROCESSED / "fig2b_epsilon_ntotal__t_260nk.csv").sort_values("n_avg")
    n_1d = fig2e[260]
    assert len(n_1d) == len(frame), "260 nK pairing broken"
    slope, intercept, slope_err = linear_slope_and_intercept(
        n_1d, frame["ε_avg"].to_numpy(), frame["ε_err"].to_numpy()
    )
    exact = float(recoil_slope_to_dimensionless(slope))
    exact_err = float(recoil_slope_to_dimensionless(slope_err))
    report["exact_260nk"] = {
        "our_slope_dimensionless": exact,
        "our_slope_error": exact_err,
        "paper_slope": paper[260],
        "relative_difference": abs(exact - paper[260]) / abs(paper[260]),
        "n_1d_source": "Fig2e experimental values, 9 points paired with Fig2b",
    }

    # ---- 2. the reduction identity ----------------------------------------
    mean_n = float(n_1d.mean())
    lhs = float(reduced_variable(mean_n, 260.0))
    rhs = float(1.0 / np.sqrt(2 * np.pi * mean_n / reduced_temperature(260.0)))
    report["reduction_identity"] = {
        "xi_gamma_times_xi_T": lhs,
        "one_over_sqrt_2pi_y": rhs,
        "relative_difference": abs(lhs - rhs) / abs(rhs),
        "statement": "xi_gamma * xi_T = 1/sqrt(2 pi y); the scattering length cancels",
    }

    # ---- 3. recover omega_z(T) from the published slopes -------------------
    recovered = {name: [] for name in mappings}
    temperatures = []
    for path in sorted(PROCESSED.glob("fig2b_epsilon_ntotal__t_*.csv"),
                       key=lambda q: int(q.stem.rsplit("_t_", 1)[1].replace("nk", ""))):
        temperature = int(path.stem.rsplit("_t_", 1)[1].replace("nk", ""))
        published = paper[temperature]
        if abs(published) < ZERO_CROSSING_CUT:
            continue
        frame = pd.read_csv(path).sort_values("n_avg")
        n_tot = frame["n_avg"].to_numpy()
        for name, curve in mappings.items():
            s, _, _ = linear_slope_and_intercept(
                np.interp(n_tot, n_total_grid, curve),
                frame["ε_avg"].to_numpy(),
                frame["ε_err"].to_numpy(),
            )
            recovered[name].append((s * RECOIL_ENERGY_NK / published) * KB_OVER_H)
        temperatures.append(temperature)

    temperatures = np.array(temperatures, dtype=float)
    report["omega_z_recovery"] = {"temperatures_used": temperatures.tolist(),
                                  "excluded_below_slope": ZERO_CROSSING_CUT, "fits": {}}
    for name, values in recovered.items():
        values = np.array(values)
        exponent, log_amplitude = np.polyfit(np.log(temperatures / 260.0), np.log(values), 1)
        amplitude = float(np.exp(log_amplitude))
        predicted = amplitude * (temperatures / 260.0) ** exponent
        report["omega_z_recovery"]["fits"][name] = {
            "omega_z_at_260nk_hz": amplitude,
            "exponent": float(exponent),
            "log_rms": float(np.sqrt(np.mean((np.log(values) - np.log(predicted)) ** 2))),
            "values_hz": values.tolist(),
        }

    report["notes"] = [
        "The paper states omega_z/2pi ~ 213 Hz for the setup and never tabulates it per run.",
        "An ODT with depth proportional to T gives omega proportional to sqrt(T), i.e. exponent 0.5.",
        "Amplitude and N_1D mapping are degenerate: omega_z scales with the N_1D scale, so the "
        "mapping cannot be separated from omega_z by this inversion alone.",
    ]

    out = ROOT / "outputs" / "logs" / "JWL_04_stage1_replication.json"
    out.write_text(json.dumps(report, indent=2) + "\n")

    print("Stage 1 -- Wei pipeline replication")
    e = report["exact_260nk"]
    print(f"  260 nK, exact N_1D pairing:")
    print(f"    ours  = {e['our_slope_dimensionless']:.4f} +/- {e['our_slope_error']:.4f}")
    print(f"    paper = {e['paper_slope']:.4f}        -> {e['relative_difference']:.2%}")
    print(f"  reduction identity relative difference: {report['reduction_identity']['relative_difference']:.2e}")
    print("  recovered omega_z:")
    for name, fit in report["omega_z_recovery"]["fits"].items():
        print(f"    {name:<5} omega_z(260) = {fit['omega_z_at_260nk_hz']:6.1f} Hz   "
              f"exponent = {fit['exponent']:.3f}   log-RMS = {fit['log_rms']:.3f}")
    print(f"\n  wrote {out.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
