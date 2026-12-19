"""Static figures for the offline global ITS comparison."""

from itertools import groupby
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns


def plot_sequence_heatmap(
    matrix: pd.DataFrame, species_by_id: dict[str, str], path: Path, *,
    title: str, label: str, limits: tuple[float, float], palette: str,
) -> None:
    """Show all specimen IDs and draw boundaries between species."""
    fig, ax = plt.subplots(figsize=(15, 14))
    sns.heatmap(
        matrix, ax=ax, cmap=palette, vmin=limits[0], vmax=limits[1], square=True,
        xticklabels=True, yticklabels=True, cbar_kws={"label": label, "shrink": 0.8},
    )
    ax.tick_params(axis="both", labelsize=6, length=0)
    ax.tick_params(axis="x", labelrotation=90)
    ax.tick_params(axis="y", labelrotation=0)
    ax.set(xlabel="Reference sequence ID", ylabel="Reference sequence ID")
    fig.suptitle(title, fontsize=17)

    start = 0
    centers, names = [], []
    for name, ids in groupby(matrix.index, key=species_by_id.__getitem__):
        stop = start + len(list(ids))
        centers.append((start + stop) / 2)
        names.append(name)
        if start:
            ax.axhline(start, color="white", linewidth=0.8)
            ax.axvline(start, color="white", linewidth=0.8)
        start = stop
    top = ax.secondary_xaxis("top")
    top.set_xticks(centers, names, fontstyle="italic", fontsize=9, rotation=25, ha="left")
    top.tick_params(length=0)
    fig.tight_layout()
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_species_heatmap(
    summary: pd.DataFrame, species: list[str], path: Path, *,
    title: str, label: str, limits: tuple[float, float], palette: str, precision: str,
) -> None:
    """Show mean identity or distance across unique pairs in each species stratum."""
    means = pd.DataFrame(np.nan, index=species, columns=species)
    for row in summary.itertuples(index=False):
        means.at[row.species_1, row.species_2] = row.mean
        means.at[row.species_2, row.species_1] = row.mean

    fig, ax = plt.subplots(figsize=(9, 7))
    sns.heatmap(
        means, ax=ax, annot=True, fmt=precision, cmap=palette, vmin=limits[0], vmax=limits[1],
        square=True, linewidths=0.6, cbar_kws={"label": label, "shrink": 0.85},
    )
    plt.setp(ax.get_xticklabels(), rotation=32, ha="right", fontstyle="italic")
    plt.setp(ax.get_yticklabels(), rotation=0, fontstyle="italic")
    ax.set_title(title, pad=20)
    fig.text(
        0.5, 0.01, "Diagonal cells summarize distinct specimens within the same species.",
        ha="center", fontsize=9,
    )
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_suspect_relationships(
    neighbors: pd.DataFrame, species: list[str], accession: str, path: Path
) -> None:
    """Show every comparison involving the flagged accession, grouped by label."""
    fig, ax = plt.subplots(figsize=(10, 5.4))
    colors = sns.color_palette("colorblind", n_colors=len(species))
    for i, (name, color) in enumerate(zip(species, colors)):
        values = neighbors.loc[neighbors["species"] == name, "similarity_pct"]
        # Small deterministic offsets make repeated values visible within a species.
        offsets = np.linspace(-0.23, 0.23, len(values)) if len(values) > 1 else np.zeros(len(values))
        ax.scatter(values, i + offsets, color=color, s=24, alpha=0.8)
        if len(values):
            ax.vlines(values.median(), i - 0.31, i + 0.31, color="black", linewidth=1.4)

    ax.set_yticks(range(len(species)), species, fontstyle="italic")
    ax.invert_yaxis()
    ax.set(
        title=f"Global ITS identity to {accession}",
        xlabel="Needleman–Wunsch identity (%)",
        ylabel="Reference species label",
    )
    ax.grid(axis="x", alpha=0.3)
    ax.set_axisbelow(True)
    sns.despine(ax=ax)
    fig.text(0.5, 0.01, "Points represent individual references. Vertical ticks mark medians.",
             ha="center", fontsize=9)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)
