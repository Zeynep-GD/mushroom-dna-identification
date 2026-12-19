"""P12/P13: draw the benchmark figures from the saved result tables.

Run after both benchmark experiments, from the repository root:

    python -m experiments.benchmark_figures
"""

import pandas as pd

import config
from src.evaluation.metrics import calculate_metrics
from src.evaluation.visualization import plot_accuracy_by_length, plot_confusion_matrices

TABLES = config.TABLES_DIR / "benchmark"


def load_length_table(scheme: str) -> pd.DataFrame:
    """Join the metric and detail tables of one scheme for all query lengths."""
    parts = []
    for name in ("benchmark", "partial"):
        metrics = pd.read_csv(TABLES / f"{name}_metrics.csv")
        details = pd.read_csv(TABLES / f"{name}_details.csv")
        parts.append(metrics.merge(details, on=["algorithm", "scenario"]))
    table = pd.concat(parts)
    table["length_pct"] = table["scenario"].str.extract(rf"^{scheme}_(\d+)pct$", expand=False)
    table = table.dropna(subset="length_pct")
    return table.astype({"length_pct": int})


def main() -> None:
    table = load_length_table("loho")
    count = int(table["n_samples"].iloc[0])
    plot_accuracy_by_length(
        table,
        f"Active library · Unseen haplotypes (LOHO, {count} queries)",
        config.FIGURES_DIR / "benchmark_accuracy_by_length_loho.png",
    )
    for length in (100, 25):
        predictions = pd.read_csv(TABLES / f"predictions_loho_{length}pct.csv")
        metrics = {
            method: calculate_metrics(
                rows["true_species"].tolist(), rows["predicted_species"].tolist()
            )
            for method, rows in predictions.groupby("algorithm", sort=False)
        }
        plot_confusion_matrices(
            metrics,
            f"Active library · LOHO, {count} queries at {length}% length",
            config.FIGURES_DIR / f"benchmark_confusion_loho_{length}pct.png",
        )


if __name__ == "__main__":
    main()
