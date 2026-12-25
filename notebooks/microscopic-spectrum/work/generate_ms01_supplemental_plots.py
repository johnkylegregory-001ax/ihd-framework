from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from ihd_fluctuation_operator import numeric_basis_overlap, numeric_spectrum  # noqa: E402


OUT = ROOT / "outputs" / "ihd_microscopic_spectrum"
FIG = OUT / "figures"
MANIFEST = OUT / "IHD_MS01_plot_manifest.csv"


def save(fig, stem: str, description: str, status: str, source: str, rows: list[dict]) -> None:
    png = FIG / f"{stem}.png"
    svg = FIG / f"{stem}.svg"
    fig.tight_layout()
    fig.savefig(png, dpi=190)
    fig.savefig(svg)
    plt.close(fig)
    rows.append(
        {
            "figure_id": stem,
            "png": str(png.relative_to(ROOT)),
            "svg": str(svg.relative_to(ROOT)),
            "description": description,
            "status": status,
            "source": source,
        }
    )


def plot_overlap_heatmap(rows: list[dict]) -> None:
    U, residual = numeric_basis_overlap((0.7, 0.2, 1.1), (0.3, 1.2, 0.4))
    data = np.abs(U) ** 2
    fig, ax = plt.subplots(figsize=(5.2, 4.6))
    im = ax.imshow(data, cmap="viridis", vmin=0, vmax=1)
    for i in range(2):
        for j in range(2):
            ax.text(j, i, f"{data[i, j]:.3f}", ha="center", va="center", color="white", fontsize=12)
    ax.set_xticks([0, 1], labels=[r"$v_-^{(S)}$", r"$v_+^{(S)}$"])
    ax.set_yticks([0, 1], labels=[r"$v_-^{(O)}$", r"$v_+^{(O)}$"])
    ax.set_title(r"Representative basis-overlap matrix $|U_{ij}|^2$")
    ax.set_xlabel(r"$S_R$ eigenbasis")
    ax.set_ylabel(r"$O_I$ eigenbasis")
    fig.colorbar(im, ax=ax, label=r"$|U_{ij}|^2$")
    ax.text(0.02, -0.17, f"Unitary residual: {residual:.2e}. Illustrative coefficient pair.", transform=ax.transAxes, fontsize=8)
    save(
        fig,
        "IHD_MS01_07_basis_overlap_heatmap",
        "Representative operator/accessibility basis overlap probabilities.",
        "illustrative",
        "numeric_basis_overlap((0.7,0.2,1.1),(0.3,1.2,0.4))",
        rows,
    )


def plot_h2_closure_residual(rows: list[dict]) -> None:
    d0 = np.linspace(0, 3.0, 241)
    rd = np.linspace(0, 3.0, 241)
    D0, RD = np.meshgrid(d0, rd)
    target = 1.0
    residual = D0**2 - RD**2 - target
    fig, ax = plt.subplots(figsize=(6.6, 5.0))
    im = ax.contourf(D0, RD, residual, levels=48, cmap="PiYG")
    ax.contour(D0, RD, residual, levels=[0], colors="black", linewidths=1.5)
    ax.plot(d0, d0, color="#4d4d4d", lw=1, ls="--", label=r"PSD boundary $d_0=r_d$")
    ax.set_xlabel(r"$d_0$")
    ax.set_ylabel(r"$r_d=|\mathbf{d}|$")
    ax.set_title(r"Normalized H2 closure residual: $\Delta_I-E_{GSP}^4$")
    ax.legend(loc="upper left")
    fig.colorbar(im, ax=ax, label=r"$d_0^2-r_d^2-1$")
    ax.text(0.03, 0.03, r"Target normalized to $E_{GSP}^4=1$; no fit performed.", transform=ax.transAxes, fontsize=8)
    save(
        fig,
        "IHD_MS01_08_H2_closure_residual_map",
        "Normalized determinant-closure residual map with PSD boundary overlay.",
        "illustrative_constraint_geometry",
        "Delta_I=d0^2-r_d^2, target E_GSP^4 normalized to 1",
        rows,
    )


def plot_d2_channel_sweep(rows: list[dict]) -> None:
    d2_values = np.linspace(-2.0, 2.0, 241)
    d0, d1, d3 = 2.0, 0.55, 0.75
    specs = [numeric_spectrum(d0, d1, float(d2), d3) for d2 in d2_values]
    lam_minus = np.array([s.lambda_minus for s in specs])
    lam_plus = np.array([s.lambda_plus for s in specs])
    det = np.array([s.determinant for s in specs])
    fig, ax = plt.subplots(figsize=(7.0, 4.8))
    ax.plot(d2_values, lam_minus, label=r"$\lambda_-$")
    ax.plot(d2_values, lam_plus, label=r"$\lambda_+$")
    ax.plot(d2_values, det, label=r"$\Delta_I$", lw=1.4)
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xlabel(r"antisymmetric channel coefficient $d_2$")
    ax.set_ylabel("value")
    ax.set_title(r"Antisymmetric/commutator-channel sweep")
    ax.legend()
    ax.text(0.03, 0.04, r"Fixed $d_0=2.0,d_1=0.55,d_3=0.75$; illustrative only.", transform=ax.transAxes, fontsize=8)
    save(
        fig,
        "IHD_MS01_09_d2_channel_sweep",
        "Illustrative d2 channel sweep for eigenvalues and operator determinant.",
        "illustrative",
        "numeric_spectrum with fixed d0,d1,d3 and variable d2",
        rows,
    )


def plot_commutator_sphere(rows: list[dict]) -> None:
    theta = np.linspace(0, math.pi, 181)
    phi = np.linspace(0, 2 * math.pi, 241)
    TH, PH = np.meshgrid(theta, phi)
    # For unit d along z and unit s at polar angle theta, ||[O,S]||_F = 2 sqrt(2) sin(theta).
    norm = 2 * math.sqrt(2) * np.sin(TH)
    fig, ax = plt.subplots(figsize=(7.2, 4.7))
    im = ax.pcolormesh(TH, PH, norm, shading="auto", cmap="magma")
    fig.colorbar(im, ax=ax, label=r"$\|[O_I,S_R]\|_F$")
    ax.set_xlabel(r"polar angle $\theta$ from $\mathbf{d}$")
    ax.set_ylabel(r"azimuth $\phi$")
    ax.set_title("Commutator norm on relative coefficient-vector sphere")
    ax.text(0.03, 0.04, "Zeros occur when coefficient vectors are parallel or antiparallel.", transform=ax.transAxes, fontsize=8, color="white")
    save(
        fig,
        "IHD_MS01_10_commutator_sphere_map",
        "Commutator norm over relative coefficient-vector orientation for unit vectors.",
        "derived_identity_visualization",
        "[O,S]=2i(d cross s).sigma",
        rows,
    )


def plot_stability_phase_portrait(rows: list[dict]) -> None:
    d0_vals = np.linspace(-2.5, 3.0, 241)
    rd_vals = np.linspace(0.0, 3.0, 241)
    D0, RD = np.meshgrid(d0_vals, rd_vals)
    lam_minus = D0 - RD
    lam_plus = D0 + RD
    region = np.zeros_like(D0)
    region[(lam_minus > 0)] = 3
    region[(np.abs(lam_minus) <= 0.015) & (lam_plus >= 0)] = 2
    region[(lam_minus < 0) & (lam_plus >= 0)] = 1
    region[(lam_plus < 0)] = -1
    fig, ax = plt.subplots(figsize=(6.6, 5.0))
    ax.contourf(
        D0,
        RD,
        region,
        levels=[-1.5, -0.5, 0.5, 1.5, 2.5, 3.5],
        colors=["#6f3d8f", "#c44e52", "#ddcc77", "#55a868", "#55a868"],
    )
    ax.plot(d0_vals, d0_vals, color="black", lw=1.2)
    ax.plot(d0_vals, -d0_vals, color="black", lw=1.0, ls=":")
    ax.set_xlabel(r"$d_0$")
    ax.set_ylabel(r"$r_d$")
    ax.set_title("Two-level stability phase portrait")
    ax.text(
        0.03,
        0.04,
        "green: positive definite; gold: zero boundary; red: negative mode; purple: negative definite",
        transform=ax.transAxes,
        fontsize=8,
    )
    save(
        fig,
        "IHD_MS01_11_stability_phase_portrait",
        "Stability classes in d0-r_d space.",
        "derived_identity_visualization",
        "lambda_minus=d0-r_d, lambda_plus=d0+r_d",
        rows,
    )


def plot_validation_summary(rows: list[dict]) -> None:
    validation = pd.read_json(OUT / "IHD_MS01_validation.json")
    counts = validation["status"].value_counts().reindex(["PASS", "FAIL", "OPEN"]).fillna(0)
    fig, ax = plt.subplots(figsize=(5.8, 4.2))
    colors = {"PASS": "#55a868", "FAIL": "#c44e52", "OPEN": "#ddcc77"}
    bars = ax.bar(counts.index, counts.values, color=[colors[k] for k in counts.index])
    for bar in bars:
        ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.08, f"{int(bar.get_height())}", ha="center")
    ax.set_ylim(0, max(counts.values) + 2)
    ax.set_ylabel("gate count")
    ax.set_title("MS01 validation gate status")
    ax.text(0.03, 0.90, "OPEN is not counted as PASS.", transform=ax.transAxes, fontsize=9)
    save(
        fig,
        "IHD_MS01_12_validation_status_summary",
        "Summary counts for validation gates.",
        "validation_summary",
        "IHD_MS01_validation.json",
        rows,
    )


def write_manifest(rows: list[dict]) -> None:
    existing = []
    if MANIFEST.exists():
        existing = list(csv.DictReader(MANIFEST.open()))
    by_id = {row["figure_id"]: row for row in existing}
    for row in rows:
        by_id[row["figure_id"]] = row
    with MANIFEST.open("w", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["figure_id", "png", "svg", "description", "status", "source"],
        )
        writer.writeheader()
        writer.writerows(by_id.values())


def main() -> None:
    FIG.mkdir(parents=True, exist_ok=True)
    rows: list[dict] = []
    plt.style.use("seaborn-v0_8-whitegrid")
    plot_overlap_heatmap(rows)
    plot_h2_closure_residual(rows)
    plot_d2_channel_sweep(rows)
    plot_commutator_sphere(rows)
    plot_stability_phase_portrait(rows)
    plot_validation_summary(rows)
    write_manifest(rows)


if __name__ == "__main__":
    main()
