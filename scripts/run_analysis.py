"""Run the offline P09 global ITS comparison and accession sensitivity analysis."""

from math import comb, floor
from time import perf_counter

import matplotlib
import pandas as pd

from config import DEFAULT_SCORING, FIGURES_DIR, TABLES_DIR
from src.analysis.genetic_distance import build_distance_matrix
from src.analysis.similarity_matrix import build_similarity_matrix
from src.analysis.species_comparison import (
    SPECIES_PAIR,
    resolve_accession_id,
    specimen_pairs,
    summarize_overlap,
    summarize_species_pairs,
)
from src.data.fasta_reader import load_reference_metadata, load_reference_records
from src.models import ReferenceRecord

SUSPECT_ACCESSION = "QB044644.1"
FULL = "A_full"
WITHOUT = f"B_without_{SUSPECT_ACCESSION}"


def save_matrix_outputs(
    similarity: pd.DataFrame,
    distance: pd.DataFrame,
    suspect_id: str,
    records: list[ReferenceRecord],
    species: list[str],
) -> dict[str, pd.DataFrame]:
    """Save both scenarios and compare stratum statistics without new alignments."""
    overlap, comparisons, full_summaries = [], [], {}
    retained = similarity.index.drop(suspect_id)
    for metric, full_matrix in (("similarity", similarity), ("distance", distance)):
        summaries = {}
        for scenario, matrix in (
            (FULL, full_matrix), (WITHOUT, full_matrix.loc[retained, retained])
        ):
            pairs = specimen_pairs(matrix, records)
            summary = summarize_species_pairs(pairs, species)
            suffix = f"{scenario}_{metric}"
            matrix.to_csv(TABLES_DIR / f"p09_{suffix}_matrix.csv")
            summary.to_csv(TABLES_DIR / f"p09_{suffix}_species_summary.csv", index=False)
            summaries[scenario] = summary.set_index(SPECIES_PAIR)
            if metric == "similarity":
                overlap.append({"scenario": scenario, **summarize_overlap(pairs)})
        full_summaries[metric] = summaries[FULL].reset_index()
        comparison = summaries[FULL].add_prefix("full_").join(
            summaries[WITHOUT].add_prefix("without_")
        )
        comparison["mean_change_without_minus_full"] = (
            comparison["without_mean"] - comparison["full_mean"]
        )
        comparison.insert(0, "metric", metric)
        comparisons.append(comparison.reset_index())

    pd.concat(comparisons, ignore_index=True).to_csv(
        TABLES_DIR / "p09_sensitivity_species_comparison.csv", index=False
    )
    pd.DataFrame(overlap).to_csv(TABLES_DIR / "p09_sensitivity_overlap.csv", index=False)
    return full_summaries


def main() -> None:
    """Load the shared reference library, align, summarize, and plot."""
    matplotlib.use("Agg")
    from src.analysis.visualization import (
        plot_sequence_heatmap,
        plot_species_heatmap,
        plot_suspect_relationships,
    )

    start = perf_counter()
    records = load_reference_records()
    species_by_id = {record.sequence_id: record.species for record in records}
    species = sorted(set(species_by_id.values()))
    suspect_id = resolve_accession_id(load_reference_metadata(), SUSPECT_ACCESSION)
    if suspect_id not in species_by_id:
        raise ValueError(f"{SUSPECT_ACCESSION} is absent from the loaded reference library.")

    alignment_start = perf_counter()
    similarity = build_similarity_matrix(records, DEFAULT_SCORING)
    alignment_seconds = perf_counter() - alignment_start
    distance = build_distance_matrix(similarity)

    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    summaries = save_matrix_outputs(similarity, distance, suspect_id, records, species)
    neighbors = pd.DataFrame({
        "similarity_pct": similarity.loc[suspect_id],
        "distance": distance.loc[suspect_id],
    }).drop(index=suspect_id).reset_index()
    neighbors.insert(1, "species", neighbors["sequence_id"].map(species_by_id))
    neighbors = neighbors.sort_values(["similarity_pct", "sequence_id"], ascending=[False, True])
    neighbors.to_csv(TABLES_DIR / "p09_QB044644.1_relationships.csv", index=False)

    # The color limits for identity and dissimilarity represent the same interval.
    lower_identity = min(95.0, 5.0 * floor(similarity.to_numpy().min() / 5.0))
    for metric, matrix, label, limits, palette, precision in (
        ("similarity", similarity, "Global identity (%)", (lower_identity, 100.0), "viridis", ".2f"),
        ("distance", distance, "Global dissimilarity", (0.0, 1.0 - lower_identity / 100),
         "viridis_r", ".3f"),
    ):
        plot_sequence_heatmap(
            matrix, species_by_id, FIGURES_DIR / f"p09_sequence_{metric}.png",
            title=f"Full ITS reference library | Specimen {metric}",
            label=label, limits=limits, palette=palette,
        )
        plot_species_heatmap(
            summaries[metric], species, FIGURES_DIR / f"p09_species_{metric}.png",
            title=f"Full ITS reference library | Mean species {metric}",
            label=label, limits=limits, palette=palette, precision=precision,
        )
    plot_suspect_relationships(
        neighbors, species, SUSPECT_ACCESSION, FIGURES_DIR / "p09_QB044644.1_relationships.png"
    )

    count = len(records)
    print(f"Scenario A: {count} records, {comb(count, 2):,} unique NW alignments.")
    print(f"Scenario B: {count - 1} records, {comb(count - 1, 2):,} pairs from scenario A.")
    print(f"Alignment: {alignment_seconds:.2f} s. Total: {perf_counter() - start:.2f} s.")


if __name__ == "__main__":
    main()
