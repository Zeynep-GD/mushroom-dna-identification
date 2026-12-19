"""Descriptive summaries of unordered specimen pairs."""

from itertools import combinations, combinations_with_replacement

import numpy as np
import pandas as pd

from src.models import ReferenceRecord

SPECIES_PAIR = ["comparison", "species_1", "species_2"]


def specimen_pairs(matrix: pd.DataFrame, records: list[ReferenceRecord]) -> pd.DataFrame:
    """Return one row for each non-self pair in a species-grouped matrix."""
    species = {record.sequence_id: record.species for record in records}
    rows = []
    for left, right in combinations(matrix.index, 2):
        first, second = sorted((species[left], species[right]))
        comparison = "within" if first == second else "between"
        rows.append((comparison, first, second, matrix.at[left, right]))
    return pd.DataFrame(rows, columns=[*SPECIES_PAIR, "value"])


def summarize_species_pairs(pairs: pd.DataFrame, species: list[str]) -> pd.DataFrame:
    """Summarize each stratum with a population SD and keep zero-pair strata."""
    strata = pd.MultiIndex.from_tuples(
        [
            ("within" if first == second else "between", first, second)
            for first, second in combinations_with_replacement(species, 2)
        ],
        names=SPECIES_PAIR,
    )
    summary = pairs.groupby(SPECIES_PAIR)["value"].agg(
        pair_count="count",
        mean="mean",
        median="median",
        min="min",
        max="max",
        std=lambda values: values.std(ddof=0),
    ).reindex(strata)
    summary["pair_count"] = summary["pair_count"].fillna(0).astype(int)
    return summary.reset_index()


def summarize_overlap(pairs: pd.DataFrame) -> dict[str, float | int]:
    """Report descriptive overlap of the pooled within- and between-species identities."""
    within = pairs.loc[pairs["comparison"] == "within", "value"]
    between = pairs.loc[pairs["comparison"] == "between", "value"]
    return {
        "within_pair_count": len(within),
        "within_mean": within.mean(),
        "within_min": within.min(),
        "within_max": within.max(),
        "between_pair_count": len(between),
        "between_mean": between.mean(),
        "between_min": between.min(),
        "between_max": between.max(),
        "overlap_width_pct_points": np.maximum(
            0, min(within.max(), between.max()) - max(within.min(), between.min())
        ) if len(within) and len(between) else np.nan,
        "within_at_or_below_between_max": int((within <= between.max()).sum()),
        "between_at_or_above_within_min": int((between >= within.min()).sum()),
    }


def resolve_accession_id(metadata: list[dict[str, str]], accession: str) -> str:
    """Resolve a versioned accession to exactly one reference sequence ID."""
    matches = [row["sequence_id"] for row in metadata if row["accession"] == accession]
    if len(matches) != 1:
        raise ValueError(f"Expected one metadata row for {accession}, found {len(matches)}.")
    return matches[0]
