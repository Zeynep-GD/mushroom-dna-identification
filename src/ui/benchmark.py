"""Explore saved LOSO and LOHO benchmark results without recalculating them."""

import pandas as pd
import streamlit as st

import config
from src.ui.common import METHOD_COLORS, METHOD_LABELS, NW_PARTIAL_NOTE, saved_table

POLICIES = ("Nested calibration", "Fixed baseline policy (95/80/1)")
METRICS = {
    "accuracy": "Accuracy (%)", "macro_precision": "Precision (%)", "macro_recall": "Recall (%)",
    "macro_f1": "F1 (%)", "mean_runtime_ms": "Mean ms",
    "identification_rate": "Named (%)", "unknown_count": "Unknown",
    "ambiguous_count": "Ambiguous", "wrong_species_count": "Wrong name",
}
RATES = ["Accuracy (%)", "Precision (%)", "Recall (%)", "F1 (%)", "Named (%)"]


def _independent_test() -> None:
    st.subheader("Independent test of the calibrated policy")
    path = config.TABLES_DIR / "evaluation_v2" / "independent_test_summary.csv"
    if not path.is_file():
        st.info("No independent test results are saved.")
        return
    table = saved_table(path)
    table = table[table["subset"].isin(["known", "outside"]) & table["kind"].isin(["full", "all fragments"])]
    view = pd.DataFrame({
        "Algorithm": table["method"].map(METHOD_LABELS),
        "Policy": table["policy"].map({"baseline": "Baseline", "frozen": "Calibrated"}),
        "Queries": table["kind"].map({"full": "Full ITS", "all fragments": "Fragments"}),
        "Measure": table["subset"].map({"known": "Named correctly", "outside": "Falsely named"}),
        "Rate (%)": (100 * table["rate"]).round(1),
        "Count": table["events"].astype(str) + " / " + table["queries"].astype(str),
    })
    measure = st.radio("Measure", ["Falsely named", "Named correctly"], horizontal=True, key="test_measure")
    st.dataframe(view[view["Measure"] == measure].drop(columns="Measure"), hide_index=True, width="stretch")
    st.caption(
        "95 GenBank records that were not used to choose the thresholds. Falsely named means a species "
        "outside the library received a library name; the 5% target was not reached. Rates give every "
        "species the same weight."
    )
    figure = config.FIGURES_DIR / "evaluation_v2" / "false_acceptance_by_species.png"
    if figure.is_file():
        st.image(str(figure), width="stretch")


def render() -> None:
    st.title("Algorithm Comparison")
    internal, independent = st.tabs(["Internal benchmark", "Independent test"])
    with internal:
        _internal_benchmark()
    with independent:
        _independent_test()


def _internal_benchmark() -> None:
    st.write("Saved held-out results from the finalized five-species ITS reference library.")
    st.caption("LOSO excludes the query specimen. LOHO also excludes its assigned haplotype group.")
    controls = st.columns(3)
    scheme = controls[0].selectbox("Evaluation split", ["LOSO", "LOHO"], key="bench_scheme")
    policy = controls[1].selectbox("Decision policy", POLICIES, key="bench_policy")
    length = controls[2].selectbox(
        "Query length", [100, 75, 50, 25], key="bench_length",
        format_func=lambda value: "100% · Full-length ITS" if value == 100 else f"{value}% · Partial ITS",
    )
    directory = config.TABLES_DIR / "benchmark"
    if policy == POLICIES[1]:
        directory /= "application"
    filename = "benchmark" if length == 100 else "partial"
    scenario = f"{scheme.lower()}_{length}pct"
    full = saved_table(directory / "benchmark_metrics.csv")
    partial = saved_table(directory / "partial_metrics.csv")
    all_lengths = pd.concat([full, partial], ignore_index=True)
    selected = all_lengths[all_lengths["scenario"] == scenario]
    detail = saved_table(directory / f"{filename}_details.csv")
    selected = selected.merge(detail, on=["scenario", "algorithm"], validate="one_to_one")
    if selected.empty:
        raise ValueError(f"No saved results for {scenario}.")
    selected["Algorithm"] = selected["algorithm"].map(METHOD_LABELS)
    total = int(selected["n_samples"].iloc[0])
    decision = (
        "Thresholds were calibrated within each fold." if policy == POLICIES[0]
        else "The baseline thresholds 95% identity, 80% coverage and margin 1 are applied at every length."
    )
    st.caption(f"{total} queries per method · Internal evaluation. {decision}")
    display = selected[["Algorithm", *METRICS]].rename(columns=METRICS)
    display[RATES] = display[RATES] * 100
    st.dataframe(display, hide_index=True, width="stretch", column_config={
        **{label: st.column_config.NumberColumn(label.removesuffix(" (%)"), format="%.1f", width=75)
           for label in RATES},
        "Algorithm": st.column_config.TextColumn(width=132),
        "Mean ms": st.column_config.NumberColumn(format="%.1f", width=64),
        "Unknown": st.column_config.NumberColumn(width=65),
        "Ambiguous": st.column_config.NumberColumn(width=85),
        "Wrong name": st.column_config.NumberColumn(width=84),
    })
    st.caption("Table rates are percentages; the chart below uses a 0 to 1 scale. Precision, recall and F1 are macro-averaged. Wrong and withheld names both lower accuracy.")

    classification, timing = st.columns(2, gap="large")
    chart = selected.assign(Method=selected["algorithm"].map({"nw": "NW", "sw": "SW", "blastn": "BLAST+"}))
    with classification:
        st.subheader("Accuracy and macro F1")
        scores = chart.rename(columns={"accuracy": "Accuracy", "macro_f1": "Macro F1"}).melt(
            id_vars="Method", value_vars=["Accuracy", "Macro F1"], var_name="Metric", value_name="Score"
        )
        scores["Measure"] = scores["Method"] + " · " + scores["Metric"]
        st.bar_chart(scores, x="Measure", y="Score", color="#236345", horizontal=True,
                     sort=False, height=230, width="stretch")
    with timing:
        st.subheader("Mean query runtime")
        st.bar_chart(chart, x="Method", y="mean_runtime_ms", y_label="Milliseconds",
                     horizontal=True, sort=False, color="#236345", height=230, width="stretch")
        st.caption("BLAST+ benchmark timing includes query process startup. Database creation is reported separately.")

    st.subheader("Performance by query length")
    pattern = rf"^{scheme.lower()}_(\d+)pct$"
    parts = all_lengths.assign(**{"Query length (%)": all_lengths["scenario"].str.extract(pattern, expand=False)})
    parts = parts.dropna(subset=["Query length (%)"]).copy()
    parts["Query length (%)"] = parts["Query length (%)"].astype(int)
    trend = parts.pivot(index="Query length (%)", columns="algorithm", values="accuracy")
    trend = trend[list(METHOD_LABELS)].rename(columns=METHOD_LABELS)
    st.line_chart(trend, y=list(METHOD_LABELS.values()), color=METHOD_COLORS, height=245, width="stretch")
    st.caption(NW_PARTIAL_NOTE)

    st.subheader("Confusion matrix")
    method = st.selectbox("Confusion matrix algorithm", list(METHOD_LABELS),
                          format_func=METHOD_LABELS.get, key="confusion_algorithm")
    path = directory / f"{filename}_confusion.csv"
    if not path.is_file():
        st.warning("The saved confusion matrix is unavailable for this benchmark.")
        return
    counts = saved_table(path)
    counts = counts[(counts["scenario"] == scenario) & (counts["algorithm"] == method)]
    if counts.empty:
        st.info("No confusion counts are saved for this selection.")
        return
    matrix = counts.pivot(index="true_species", columns="predicted_label", values="count")
    matrix = matrix.rename_axis(index="Actual species", columns="Predicted outcome")
    st.dataframe(matrix, width="stretch")
