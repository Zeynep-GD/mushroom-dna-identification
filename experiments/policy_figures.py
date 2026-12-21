"""Figures for the report from the saved evaluation v2 tables.

    python -m experiments.policy_figures
"""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import config

TABLES = config.TABLES_DIR / "evaluation_v2"
FIGURES = config.FIGURES_DIR / "evaluation_v2"
NAMES = {"nw": "Needleman–Wunsch", "sw": "Smith–Waterman", "blastn": "BLAST+"}
COLORS = {"baseline": "#A8B5AD", "frozen": "#236345"}
LABELS = {"baseline": "Baseline 95/80/1", "frozen": "Frozen policy"}


def save(figure, name: str) -> None:
    figure.savefig(FIGURES / f"{name}.png", dpi=200, bbox_inches="tight")
    plt.close(figure)


def independent_test() -> None:
    table = pd.read_csv(TABLES / "independent_test_summary.csv")
    panels = (("known", "Species in the library: named correctly"),
              ("outside", "Species not in the library: falsely named"))
    kinds = (("full", "Full ITS"), ("all fragments", "Fragments 25–75%"))
    figure, axes = plt.subplots(2, 2, figsize=(11, 7), sharey=True)
    for row, (kind, kind_label) in zip(axes, kinds):
        for axis, (subset, title) in zip(row, panels):
            part = table[(table["subset"] == subset) & (table["kind"] == kind)]
            for offset, policy in ((-0.2, "baseline"), (0.2, "frozen")):
                values = part[part["policy"] == policy].set_index("method").loc[list(NAMES)]
                bars = axis.bar(np.arange(3) + offset, 100 * values["rate"], 0.4,
                                color=COLORS[policy], label=LABELS[policy])
                axis.bar_label(bars, fmt="%.0f%%", fontsize=8)
            if subset == "outside":
                axis.axhline(5, color="#ba2337", linestyle="--", linewidth=1, label="5% target")
            axis.set_title(f"{kind_label} · {title}", fontsize=10)
            axis.set_xticks(range(3), list(NAMES.values()), fontsize=9)
            axis.set_ylim(0, 112)
            axis.spines[["top", "right"]].set_visible(False)
    axes[0][1].legend(fontsize=8, frameon=False)
    figure.suptitle("Independent test: 40 records of library species, 55 of outside species")
    figure.tight_layout()
    save(figure, "independent_test")


def outside_species() -> None:
    table = pd.read_csv(TABLES / "independent_test_species.csv")
    table = table[(table["source"] == "outsider") & (table["policy"] == "frozen")]
    sums = table.groupby(["species", "method"])[["false_acceptance", "queries"]].sum()
    rates = (100 * sums["false_acceptance"] / sums["queries"]).unstack("method")[list(NAMES)]
    rates = rates.loc[rates.mean(axis=1).sort_values().index]
    figure, axis = plt.subplots(figsize=(9, 6))
    for offset, method, color in zip((0.27, 0, -0.27), NAMES, ("#236345", "#608E76", "#A16A3C")):
        axis.barh(np.arange(len(rates)) + offset, rates[method], 0.27, label=NAMES[method], color=color)
    axis.set_yticks(range(len(rates)), rates.index, fontsize=9, fontstyle="italic")
    axis.set_xlabel("Queries falsely given a library species name (%), frozen policy")
    axis.spines[["top", "right"]].set_visible(False)
    axis.legend(frameon=False, loc="lower right")
    axis.set_title("Which outside species pass (full ITS and fragments)", fontsize=11)
    save(figure, "false_acceptance_by_species")


def query_length() -> None:
    """Calibration data: outcome by fixed query length for SW and BLAST+."""
    figure, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
    for axis, method in zip(axes, ("sw", "blastn")):
        evidence = pd.read_csv(TABLES / f"calibration_evidence_{method}.csv")
        evidence = evidence[evidence["stratum"].isin(["bp", "removed:bp"])]
        for policy, values in (("baseline", (95, 80, 1, 0)), ("frozen", config.APPLICATION_POLICIES[method])):
            identity, coverage, margin, length = values
            named = (evidence["top_species"].notna() & (evidence["identity_pct"] >= identity)
                     & (evidence["query_coverage_pct"] >= coverage) & (evidence["margin"] > margin)
                     & (evidence["length"] >= length))
            rates = 100 * named.groupby([evidence["stratum"], evidence["length"]]).mean()
            for stratum, style, what in (("bp", "-", "library species named"),
                                         ("removed:bp", "--", "removed species named")):
                axis.plot(rates[stratum].index, rates[stratum], style, color=COLORS[policy],
                          marker="o", markersize=3, label=f"{LABELS[policy]}: {what}")
        axis.axhline(5, color="#ba2337", linewidth=0.8)
        axis.set_title(NAMES[method])
        axis.set_xlabel("Query length (bp)")
        axis.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Queries given a species name (%)")
    axes[1].legend(fontsize=7, frameon=False, loc="center right")
    figure.suptitle("Calibration fragments by length (red line: 5%)")
    save(figure, "query_length")


def main() -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    independent_test()
    outside_species()
    query_length()


if __name__ == "__main__":
    main()
