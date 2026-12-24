#!/usr/bin/env python3
"""Reproduce Fig. 3b: RPE1 cell-cycle position and velocity fields.

The default input is the bundled per-cell export from historical model outputs.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import Normalize
from scipy.stats import spearmanr
from sklearn.neighbors import NearestNeighbors


METHODS = ("GRAVITY", "scVelo", "CellDancer", "TFvelo", "RegVelo")


def normalize(values: np.ndarray) -> np.ndarray:
    values = np.asarray(values, dtype=float)
    lower, upper = np.nanmin(values), np.nanmax(values)
    return (values - lower) / (upper - lower) if upper > lower else np.zeros_like(values)


def representative_cells(embedding: np.ndarray, grid_size: int = 28) -> np.ndarray:
    """Choose unique observed cells nearest a regular UMAP grid."""
    x = np.linspace(embedding[:, 0].min(), embedding[:, 0].max(), grid_size)
    y = np.linspace(embedding[:, 1].min(), embedding[:, 1].max(), grid_size)
    mesh_x, mesh_y = np.meshgrid(x, y)
    grid = np.column_stack([mesh_x.ravel(), mesh_y.ravel()])
    indices = NearestNeighbors(n_neighbors=1).fit(embedding).kneighbors(grid, return_distance=False)
    return np.unique(indices.ravel())


def plot_panel(
    axis: plt.Axes,
    embedding: np.ndarray,
    pseudotime: np.ndarray,
    title: str,
    velocity: np.ndarray | None = None,
    score: float | None = None,
) -> None:
    axis.scatter(
        embedding[:, 0],
        embedding[:, 1],
        c=normalize(pseudotime),
        cmap="plasma",
        s=5,
        linewidths=0,
        rasterized=True,
    )
    if velocity is not None:
        valid = np.isfinite(velocity).all(axis=1)
        if not valid.any():
            raise ValueError(f"No finite velocity vectors for {title}")
        indices = representative_cells(embedding[valid])
        coordinates = embedding[valid][indices]
        vectors = velocity[valid][indices]
        magnitude = np.linalg.norm(vectors, axis=1)
        scale = np.nanmedian(magnitude[magnitude > 0])
        if np.isfinite(scale) and scale > 0:
            extent = np.mean(np.ptp(embedding, axis=0))
            directions = np.divide(
                vectors,
                magnitude[:, None],
                out=np.zeros_like(vectors),
                where=magnitude[:, None] > 0,
            )
            lengths = np.clip(magnitude / scale, 0, 2.0) * extent * 0.018
            vectors = directions * lengths[:, None]
            axis.quiver(
                coordinates[:, 0],
                coordinates[:, 1],
                vectors[:, 0],
                vectors[:, 1],
                angles="xy",
                scale_units="xy",
                scale=1,
                width=0.0035,
                headwidth=3.5,
                headlength=4.5,
                headaxislength=4.0,
                color="black",
                zorder=3,
            )
    label = title if score is None else f"{title}\nLatent time Spearman = {score:.3f}"
    axis.set_title(label, fontsize=12, fontweight="bold")
    axis.set_axis_off()
    axis.set_aspect("equal")


def panel_values(frame: pd.DataFrame, name: str):
    xy = frame[[name + "_x", name + "_y"]].to_numpy(dtype=float)
    time = frame[name + "_time"].to_numpy(dtype=float)
    if not np.isfinite(xy).all() or not np.isfinite(time).all() or np.ptp(time) == 0:
        raise ValueError(f"Invalid coordinates or time for {name}")
    return xy, time


def build_panels(frame: pd.DataFrame):
    if frame.empty or not frame.index.is_unique or frame.index.hasnans:
        raise ValueError("Expected unique, non-null cell IDs")
    coords, reference = panel_values(frame, "reference")
    panels = [("Relative Cell Cycle Position", coords, reference, None, None)]
    for name in METHODS:
        embedding, time = panel_values(frame, name)
        velocity = frame[[name + "_vx", name + "_vy"]].to_numpy(dtype=float)
        score = float(spearmanr(reference, time)[0])
        panels.append((name, embedding, time, velocity, score))
    return panels


def main() -> None:
    folder = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    sources = parser.add_mutually_exclusive_group()
    sources.add_argument("--work-root", type=Path, help="Read the archived H5ADs under fig3_work/inputs")
    sources.add_argument("--input", type=Path, default=folder / "inputs" / "fig3b_cells.csv")
    parser.add_argument("--output", type=Path, default=folder / "outputs" / "fig3b.png")
    args = parser.parse_args()

    if args.work_root is None:
        frame = pd.read_csv(args.input, index_col="cell_id", float_precision="round_trip")
    else:
        from export import read_h5ad_inputs
        frame = read_h5ad_inputs(args.work_root)
    panels = build_panels(frame)
    metrics = [(panel[0], panel[4], len(frame)) for panel in panels[1:]]

    fig, axes = plt.subplots(2, 3, figsize=(12, 8), dpi=300)
    for axis, panel in zip(axes.flat, panels):
        title, embedding, pseudotime, velocity, score = panel
        plot_panel(axis, embedding, pseudotime, title, velocity, score)
    fig.tight_layout(pad=0.8, rect=(0, 0, 0.94, 1))
    color_axis = fig.add_axes([0.952, 0.12, 0.012, 0.25])
    fig.colorbar(
        plt.cm.ScalarMappable(norm=Normalize(vmin=0, vmax=1), cmap="plasma"),
        cax=color_axis,
        ticks=np.arange(0, 1, 0.2),
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=600, bbox_inches="tight")
    plt.close(fig)

    pd.DataFrame(metrics, columns=["method", "measured_spearman", "n_cells"]).to_csv(
        args.output.with_name("fig3b_measured_spearman.csv"), index=False
    )


if __name__ == "__main__":
    main()
