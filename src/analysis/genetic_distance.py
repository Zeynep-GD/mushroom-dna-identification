"""Normalized dissimilarity derived from global percent identity."""

import numpy as np
import pandas as pd


def build_distance_matrix(similarity: pd.DataFrame) -> pd.DataFrame:
    """Return 1 - identity / 100 with the same sequence IDs and order."""
    if not similarity.index.is_unique or not similarity.index.equals(similarity.columns):
        raise ValueError("Similarity must have matching unique row and column labels.")

    values = similarity.to_numpy(dtype=float)
    if not np.isfinite(values).all() or ((values < 0) | (values > 100)).any():
        raise ValueError("Similarity values must be finite and between 0 and 100.")
    if not np.array_equal(values, values.T) or not (values.diagonal() == 100).all():
        raise ValueError("Similarity must be symmetric with a diagonal of 100.")

    return pd.DataFrame(1.0 - values / 100.0, index=similarity.index, columns=similarity.columns)
