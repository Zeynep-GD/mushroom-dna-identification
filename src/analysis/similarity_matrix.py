"""Specimen-level percent identity from global Needleman–Wunsch alignments."""

from itertools import combinations

import numpy as np
import pandas as pd

from src.alignment.needleman_wunsch import needleman_wunsch
from src.models import ReferenceRecord, ScoringConfig


def build_similarity_matrix(
    records: list[ReferenceRecord], scoring: ScoringConfig
) -> pd.DataFrame:
    """Compare each pair once, using the smaller sequence ID as the NW query."""
    ordered = sorted(records, key=lambda record: (record.species, record.sequence_id))
    ids = pd.Index([record.sequence_id for record in ordered], name="sequence_id")
    if not ids.is_unique or "" in ids:
        raise ValueError("Reference sequence IDs must be nonempty and unique.")

    values = np.eye(len(ordered)) * 100.0
    for (i, left), (j, right) in combinations(enumerate(ordered), 2):
        query, reference = sorted((left, right), key=lambda record: record.sequence_id)
        identity = needleman_wunsch(query.sequence, reference.sequence, scoring).identity_pct
        values[i, j] = values[j, i] = identity

    return pd.DataFrame(values, index=ids, columns=ids)
