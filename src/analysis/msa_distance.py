"""Uncorrected p-distance from a validated multiple DNA alignment."""

from itertools import combinations

import numpy as np
import pandas as pd

DNA = np.array(list("ACGT"))


def build_msa_distance_matrices(
    aligned: dict[str, str],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return p-distances and compared-site counts with pairwise deletion."""
    if not aligned or len({len(sequence) for sequence in aligned.values()}) != 1:
        raise ValueError("Expected a nonempty alignment with equal sequence lengths.")
    ids = pd.Index(aligned, name="sequence_id")
    bases = np.array([list(sequence.upper()) for sequence in aligned.values()])
    valid = np.isin(bases, DNA)
    counts = np.diag(valid.sum(axis=1))
    distances = np.zeros_like(counts, dtype=float)
    for i, j in combinations(range(len(ids)), 2):
        comparable = valid[i] & valid[j]
        count = int(comparable.sum())
        if not count:
            raise ValueError(f"No comparable nucleotide positions for {ids[i]} and {ids[j]}.")
        counts[i, j] = counts[j, i] = count
        differences = np.count_nonzero(bases[i, comparable] != bases[j, comparable])
        distances[i, j] = distances[j, i] = differences / count
    if not counts.diagonal().all():
        raise ValueError("Every aligned specimen must have at least one A/C/G/T nucleotide.")
    return (
        pd.DataFrame(distances, index=ids, columns=ids),
        pd.DataFrame(counts, index=ids, columns=ids),
    )
