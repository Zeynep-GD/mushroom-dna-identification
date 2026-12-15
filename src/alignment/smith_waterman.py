"""Smith-Waterman local alignment with a linear gap penalty."""

import numpy as np

from src.alignment.scoring import add_left_gaps, build_result, check_inputs, to_codes, trace_back
from src.models import AlignmentResult, ScoringConfig


def local_score_matrix(query: str, reference: str, scoring: ScoringConfig) -> np.ndarray:
    """Fill the local score matrix row by row.

    ``H[i, j]`` is the best score of an alignment ending at query base ``i`` and
    reference base ``j``. It never drops below zero, so an alignment can start
    anywhere.
    """
    rows, columns = len(query) + 1, len(reference) + 1
    scores = np.zeros((rows, columns), dtype=np.int64)

    query_codes, reference_codes = to_codes(query), to_codes(reference)
    for i in range(1, rows):
        pair_scores = np.where(
            reference_codes == query_codes[i - 1], scoring.match, scoring.mismatch
        )
        best = np.maximum(scores[i - 1] + scoring.gap, 0)  # move from above, or start here
        best[1:] = np.maximum(best[1:], scores[i - 1, :-1] + pair_scores)  # diagonal move
        scores[i] = add_left_gaps(best, scoring.gap)
    return scores


def smith_waterman(query: str, reference: str, scoring: ScoringConfig) -> AlignmentResult:
    """Return the best matching region of two sequences.

    If several cells share the highest score, the first one in row order is
    used. Without any positive score the alignment is empty.
    """
    check_inputs(query, reference, scoring)
    scores = local_score_matrix(query, reference, scoring)
    query_end, reference_end = (int(k) for k in np.unravel_index(scores.argmax(), scores.shape))
    aligned_query, aligned_reference, query_start, reference_start = trace_back(
        scores, query, reference, scoring, start=(query_end, reference_end), local=True
    )
    return build_result(
        "sw",
        int(scores[query_end, reference_end]),
        aligned_query,
        aligned_reference,
        query_span=(query_start, query_end),
        reference_span=(reference_start, reference_end),
        query_length=len(query),
        reference_length=len(reference),
    )
