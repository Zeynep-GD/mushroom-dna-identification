"""Needleman-Wunsch global alignment with a linear gap penalty."""

import numpy as np

from src.alignment.scoring import add_left_gaps, build_result, check_inputs, to_codes, trace_back
from src.models import AlignmentResult, ScoringConfig


def global_score_matrix(query: str, reference: str, scoring: ScoringConfig) -> np.ndarray:
    """Fill the global score matrix row by row.

    ``H[i, j]`` is the best score for aligning the first ``i`` query bases with
    the first ``j`` reference bases.
    """
    rows, columns = len(query) + 1, len(reference) + 1
    scores = np.zeros((rows, columns), dtype=np.int64)
    # Aligning against nothing costs one gap per base.
    scores[0, :] = scoring.gap * np.arange(columns)
    scores[:, 0] = scoring.gap * np.arange(rows)

    query_codes, reference_codes = to_codes(query), to_codes(reference)
    for i in range(1, rows):
        pair_scores = np.where(
            reference_codes == query_codes[i - 1], scoring.match, scoring.mismatch
        )
        best = scores[i - 1] + scoring.gap  # move from above
        best[1:] = np.maximum(best[1:], scores[i - 1, :-1] + pair_scores)  # diagonal move
        scores[i] = add_left_gaps(best, scoring.gap)
    return scores


def needleman_wunsch(query: str, reference: str, scoring: ScoringConfig) -> AlignmentResult:
    """Align two whole sequences and return the best global alignment."""
    check_inputs(query, reference, scoring)
    scores = global_score_matrix(query, reference, scoring)
    end = (len(query), len(reference))
    aligned_query, aligned_reference, _, _ = trace_back(
        scores, query, reference, scoring, start=end, local=False
    )
    return build_result(
        "nw",
        int(scores[end]),
        aligned_query,
        aligned_reference,
        query_span=(0, len(query)),
        reference_span=(0, len(reference)),
        query_length=len(query),
        reference_length=len(reference),
    )
