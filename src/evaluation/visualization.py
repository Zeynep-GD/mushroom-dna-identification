"""Figures for the benchmark results (P12)."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # draw files without opening a window

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

METHOD_NAMES = {"nw": "Needleman–Wunsch", "sw": "Smith–Waterman", "blastn": "BLAST+ blastn"}
METHOD_COLORS = {"nw": "#257de0", "sw": "#f47230", "blastn": "#00b894"}
METHOD_MARKERS = {"nw": "o", "sw": "s", "blastn": "^"}
TEXT_COLOR, MUTED_COLOR, GRID_COLOR = "#191919", "#666666", "#e4e4e4"
BLUES = LinearSegmentedColormap.from_list("blues", ["#ffffff", "#cce3fd", "#338ced", "#0f4a96"])


def short_name(label: str) -> str:
    """Shorten ``Agaricus bisporus`` to ``A. bisporus`` and keep other labels."""
    genus, _, epithet = label.partition(" ")
    return f"{genus[0]}. {epithet}" if epithet else label


def plot_confusion_matrices(metrics_by_method: dict[str, dict], title: str, path: Path) -> None:
    """Draw one confusion matrix per method from ``calculate_metrics`` results."""
    figure, axes = plt.subplots(
        1, len(metrics_by_method), figsize=(4.3 * len(metrics_by_method), 4.4), sharey=True,
        squeeze=False, layout="constrained",
    )  # fmt: skip
    for axis, (method, metrics) in zip(axes[0], metrics_by_method.items()):
        counts = metrics["confusion_matrix"]
        largest = max(max(row) for row in counts)
        axis.imshow(counts, cmap=BLUES, vmin=0, vmax=largest)
        for i, row in enumerate(counts):
            for j, count in enumerate(row):
                color = "white" if count > 0.5 * largest else TEXT_COLOR
                if count:
                    axis.text(j, i, count, ha="center", va="center", color=color, fontsize=9)
        columns = [short_name(label) for label in metrics["prediction_labels"]]
        rows = [short_name(label) for label in metrics["species"]]
        axis.set_xticks(range(len(columns)), columns, rotation=45, ha="right", fontsize=8)
        axis.set_yticks(range(len(rows)), rows, fontsize=8)
        axis.set_xlabel("Predicted", color=MUTED_COLOR, fontsize=9)
        axis.set_title(
            f"{METHOD_NAMES[method]}\naccuracy {metrics['accuracy']:.2f}", fontsize=10, loc="left"
        )
        axis.tick_params(length=0)
        axis.spines[:].set_visible(False)
    axes[0][0].set_ylabel("True species", color=MUTED_COLOR, fontsize=9)
    figure.suptitle(title, fontsize=11, x=0.01, ha="left")
    figure.savefig(path, dpi=200)
    plt.close(figure)


def plot_accuracy_by_length(table: pd.DataFrame, title: str, path: Path) -> None:
    """Draw accuracy against query length, one panel per method.

    ``table`` needs the columns algorithm, length_pct, accuracy and
    top1_accuracy_without_thresholds. Separate panels keep equal curves visible.
    """
    methods = [name for name in METHOD_NAMES if name in set(table["algorithm"])]
    figure, axes = plt.subplots(
        1, len(methods), figsize=(3.4 * len(methods), 3.5), sharey=True, squeeze=False,
        layout="constrained",
    )  # fmt: skip
    for axis, method in zip(axes[0], methods):
        rows = table[table["algorithm"] == method].sort_values("length_pct", ascending=False)
        positions = range(len(rows))
        axis.plot(
            positions, rows["top1_accuracy_without_thresholds"], color=MUTED_COLOR, linewidth=1.5,
            linestyle=(0, (4, 3)), label="Best species, no thresholds",
        )  # fmt: skip
        axis.plot(
            positions, rows["accuracy"], color=METHOD_COLORS[method], linewidth=2,
            marker=METHOD_MARKERS[method], markersize=8, markeredgecolor="white",
            markeredgewidth=1.5, clip_on=False, zorder=3, label="Final decision",
        )  # fmt: skip
        last = rows["accuracy"].iloc[-1]
        axis.annotate(
            f"{last:.2f}", (len(rows) - 1, last), textcoords="offset points",
            xytext=(0, -18) if last > 0.2 else (17, 8),
            ha="center", fontsize=9, color=TEXT_COLOR,
        )  # fmt: skip
        axis.set_xticks(positions, [f"{length} %" for length in rows["length_pct"]])
        axis.set_xlim(-0.3, len(rows) - 0.55)
        axis.set_ylim(0, 1.05)
        axis.set_title(METHOD_NAMES[method], fontsize=10, loc="left")
        axis.set_xlabel("Query length", color=MUTED_COLOR, fontsize=9)
        axis.grid(axis="y", color=GRID_COLOR, linewidth=1)
        axis.set_axisbelow(True)
        axis.tick_params(length=0, labelsize=9)
        axis.spines[["top", "right", "left"]].set_visible(False)
        axis.legend(fontsize=8, frameon=False, loc="lower left")
    axes[0][0].set_ylabel("Accuracy", color=MUTED_COLOR, fontsize=9)
    figure.suptitle(title, fontsize=11, x=0.01, ha="left")
    figure.savefig(path, dpi=200)
    plt.close(figure)
