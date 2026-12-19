"""Run the offline P09 global ITS comparison for the active library."""

import argparse
from math import comb, floor
from time import perf_counter

import matplotlib
import pandas as pd

from config import DEFAULT_SCORING, FIGURES_DIR, PRE_P14_ARCHIVE, TABLES_DIR
from src.analysis.genetic_distance import build_distance_matrix
from src.analysis.similarity_matrix import build_similarity_matrix
from src.analysis.species_comparison import specimen_pairs, summarize_overlap, summarize_species_pairs
from src.data.fasta_reader import load_reference_records
from src.models import ReferenceRecord


def archived_similarity(records: list[ReferenceRecord]) -> pd.DataFrame:
    """Reuse P09's reduced matrix only for the exact archived subset and scoring."""
    processed = PRE_P14_ARCHIVE / "data" / "processed"
    historical = load_reference_records(processed / "reference.fasta", processed / "metadata.csv")
    historical_by_id = {record.sequence_id: record for record in historical}
    expected = [record.sequence_id for record in records]
    if (
        any(historical_by_id.get(record.sequence_id) != record for record in records)
        or (DEFAULT_SCORING.match, DEFAULT_SCORING.mismatch, DEFAULT_SCORING.gap) != (2, -1, -2)
    ):
        raise ValueError("Historical P09 inputs or scoring differ from the current inputs.")
    matrix = pd.read_csv(
        PRE_P14_ARCHIVE / "results/tables/p09_B_without_QB044644.1_similarity_matrix.csv",
        index_col="sequence_id",
    )
    if list(matrix.index) != expected or list(matrix.columns) != expected:
        raise ValueError("Historical P09 specimen IDs or ordering differ.")
    return matrix


def main() -> None:
    """Load the shared reference library, align, summarize, and plot."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reuse-historical", action="store_true",
                        help="Reuse the verified historical reduced matrix.")
    args = parser.parse_args()
    matplotlib.use("Agg")
    from src.analysis.visualization import (
        plot_sequence_heatmap,
        plot_species_heatmap,
    )

    start = perf_counter()
    records = sorted(load_reference_records(), key=lambda record: (record.species, record.sequence_id))
    species_by_id = {record.sequence_id: record.species for record in records}
    species = sorted(set(species_by_id.values()))
    alignment_start = perf_counter()
    similarity = (archived_similarity(records) if args.reuse_historical
                  else build_similarity_matrix(records, DEFAULT_SCORING))
    alignment_seconds = perf_counter() - alignment_start
    distance = build_distance_matrix(similarity)

    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([summarize_overlap(specimen_pairs(similarity, records))]).to_csv(
        TABLES_DIR / "p09_active_overlap.csv", index=False
    )

    # The color limits for identity and dissimilarity represent the same interval.
    lower_identity = min(95.0, 5.0 * floor(similarity.to_numpy().min() / 5.0))
    for metric, matrix, label, limits, palette, precision in (
        ("similarity", similarity, "Global identity (%)", (lower_identity, 100.0), "viridis", ".2f"),
        ("distance", distance, "Global dissimilarity", (0.0, 1.0 - lower_identity / 100),
         "viridis_r", ".3f"),
    ):
        matrix.to_csv(TABLES_DIR / f"p09_active_{metric}_matrix.csv")
        summary = summarize_species_pairs(specimen_pairs(matrix, records), species)
        summary.to_csv(TABLES_DIR / f"p09_active_{metric}_species_summary.csv", index=False)
        plot_sequence_heatmap(
            matrix, species_by_id, FIGURES_DIR / f"p09_sequence_{metric}.png",
            title=f"Active full-ITS reference library | Specimen {metric}",
            label=label, limits=limits, palette=palette,
        )
        plot_species_heatmap(
            summary, species, FIGURES_DIR / f"p09_species_{metric}.png",
            title=f"Active full-ITS reference library | Mean species {metric}",
            label=label, limits=limits, palette=palette, precision=precision,
        )
    count = len(records)
    mode = "reused verified pair identities" if args.reuse_historical else "unique NW alignments"
    print(f"Active library: {count} records, {comb(count, 2):,} {mode}.")
    print(f"Matrix: {alignment_seconds:.2f} s. Total: {perf_counter() - start:.2f} s.")


if __name__ == "__main__":
    main()
