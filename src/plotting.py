"""Plotting utilities for the auxin regeneration model."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def save_or_show(fig: plt.Figure, output_path: str | Path | None = None) -> None:
    """Save a figure if a path is provided; otherwise show it."""

    if output_path is not None:
        output_path = Path(output_path)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(output_path, dpi=300, bbox_inches="tight")
    else:
        plt.show()


def plot_single_cell_comparison(results: dict[str, pd.DataFrame], output_path: str | Path | None = None) -> plt.Figure:
    """Plot several single-cell auxin trajectories."""

    fig, ax = plt.subplots(figsize=(7, 4.5))
    for label, df in results.items():
        ax.plot(df["time"], df["auxin"], label=label, linewidth=2)
    ax.set_xlabel("Time")
    ax.set_ylabel("Auxin concentration (a.u.)")
    ax.set_title("Single-cell auxin dynamics")
    ax.legend(frameon=False)
    ax.grid(alpha=0.25)
    save_or_show(fig, output_path)
    return fig


def plot_tissue_heatmap(
    auxin_matrix: np.ndarray,
    t_end: float,
    output_path: str | Path | None = None,
) -> plt.Figure:
    """Plot auxin concentration over time and cell position."""

    fig, ax = plt.subplots(figsize=(7, 4.8))
    image = ax.imshow(
        auxin_matrix,
        aspect="auto",
        origin="lower",
        extent=[1, auxin_matrix.shape[1], 0, t_end],
    )
    ax.set_xlabel("Cell position")
    ax.set_ylabel("Time")
    ax.set_title("Auxin dynamics across a polarized cell file")
    cbar = fig.colorbar(image, ax=ax)
    cbar.set_label("Auxin concentration (a.u.)")
    save_or_show(fig, output_path)
    return fig


def plot_final_distribution(
    final_auxin: np.ndarray,
    output_path: str | Path | None = None,
) -> plt.Figure:
    """Plot final auxin concentration by cell position."""

    fig, ax = plt.subplots(figsize=(7, 4.2))
    cells = np.arange(1, len(final_auxin) + 1)
    ax.plot(cells, final_auxin, marker="o", linewidth=2)
    ax.set_xlabel("Cell position")
    ax.set_ylabel("Final auxin concentration (a.u.)")
    ax.set_title("Final spatial auxin profile")
    ax.grid(alpha=0.25)
    save_or_show(fig, output_path)
    return fig


def plot_fate_threshold(
    final_auxin: np.ndarray,
    threshold: float,
    fate: np.ndarray,
    output_path: str | Path | None = None,
) -> plt.Figure:
    """Plot final auxin profile with threshold and fate state."""

    cells = np.arange(1, len(final_auxin) + 1)
    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    ax.plot(cells, final_auxin, marker="o", linewidth=2, label="Final auxin")
    ax.axhline(threshold, linestyle="--", linewidth=2, label="Fate threshold")

    switched_cells = cells[fate == 1]
    if len(switched_cells) > 0:
        ax.scatter(switched_cells, final_auxin[fate == 1], s=80, label="Switched cells")

    ax.set_xlabel("Cell position")
    ax.set_ylabel("Auxin concentration (a.u.)")
    ax.set_title("Threshold-based cell fate switching")
    ax.legend(frameon=False)
    ax.grid(alpha=0.25)
    save_or_show(fig, output_path)
    return fig


def plot_fate_parameter_scan(scan: pd.DataFrame, output_path: str | Path | None = None) -> plt.Figure:
    """Plot the number of switched cells across input-strength and threshold values."""

    pivot = scan.pivot(index="threshold", columns="input_strength", values="n_switched_cells")
    fig, ax = plt.subplots(figsize=(7, 4.8))
    image = ax.imshow(pivot.values, aspect="auto", origin="lower")

    ax.set_xticks(np.arange(len(pivot.columns)))
    ax.set_xticklabels([f"{v:.2f}" for v in pivot.columns], rotation=45, ha="right")
    ax.set_yticks(np.arange(len(pivot.index)))
    ax.set_yticklabels([f"{v:.2f}" for v in pivot.index])
    ax.set_xlabel("Auxin input strength")
    ax.set_ylabel("Fate threshold")
    ax.set_title("Parameter scan: cells crossing fate threshold")

    cbar = fig.colorbar(image, ax=ax)
    cbar.set_label("Number of switched cells")
    save_or_show(fig, output_path)
    return fig
