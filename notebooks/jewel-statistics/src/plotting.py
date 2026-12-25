"""Plotting utilities shared by Jewel notebooks."""

from __future__ import annotations

from pathlib import Path


def save_figure(fig, path: Path, *, dpi: int = 160) -> Path:
    """Save a Matplotlib figure after creating its parent directory."""

    output_path = Path(path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=dpi)
    return output_path

