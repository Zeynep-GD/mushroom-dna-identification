"""Steps shared by Needleman-Wunsch and Smith-Waterman.

Both algorithms fill a score matrix ``H`` with one row per query base and one
column per reference base. They differ in the matrix borders, in the zero limit
of the local version, and in where the traceback starts and stops.
"""

import numpy as np

from src.models import AlignmentResult, ScoringConfig

DNA_BASES = frozenset("ACGT")


def check_inputs(query: str, reference: str, scoring: ScoringConfig) -> None:
    """Raise ``ValueError`` for sequences or scores the algorithms cannot use."""
    for label, sequence in (("query", query), ("reference", reference)):
        if not sequence:
            raise ValueError(f"{label} sequence is empty")
        invalid = sorted(set(sequence) - DNA_BASES)
        if invalid:
            raise ValueError(f"{label} sequence may only contain A, C, G, T; found {invalid}")
    if scoring.match <= 0 or scoring.gap > 0:
        raise ValueError("match score must be positive and gap score must not be positive")


def to_codes(sequence: str) -> np.ndarray:
    """Turn a DNA string into an array of byte codes for fast comparison."""
    return np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)


def add_left_gaps(best_without_left: np.ndarray, gap: int) -> np.ndarray:
    """Complete one matrix row by also allowing moves from the left.

    The textbook rule is ``H[j] = max(best[j], H[j - 1] + gap)``. Applying it
    repeatedly gives ``H[j] = max over k <= j of best[k] + gap * (j - k)``.
    Removing ``gap * j`` from every cell turns this into a running maximum,
    which NumPy computes without a Python loop.
    """
    offsets = gap * np.arange(len(best_without_left))
    return np.maximum.accumulate(best_without_left - offsets) + offsets


def trace_back(
    scores: np.ndarray,
    query: str,
    reference: str,
    scoring: ScoringConfig,
    start: tuple[int, int],
    local: bool,
) -> tuple[str, str, int, int]:
    """Follow the best path back from ``start``.

    Equal paths are resolved in the order diagonal, up, left. Returns both
    aligned strings and the matrix cell (row, column) where the path ends.
    """
    row, column = start
    aligned_query: list[str] = []
    aligned_reference: list[str] = []

    while row > 0 or column > 0:
        score = scores[row, column]
        if local and score == 0:
            break
        if row > 0 and column > 0:
            same = query[row - 1] == reference[column - 1]
            pair_score = scoring.match if same else scoring.mismatch
            if score == scores[row - 1, column - 1] + pair_score:
                aligned_query.append(query[row - 1])
                aligned_reference.append(reference[column - 1])
                row, column = row - 1, column - 1
                continue
        if row > 0 and score == scores[row - 1, column] + scoring.gap:
            aligned_query.append(query[row - 1])
            aligned_reference.append("-")
            row -= 1
        else:
            aligned_query.append("-")
            aligned_reference.append(reference[column - 1])
            column -= 1

    return "".join(reversed(aligned_query)), "".join(reversed(aligned_reference)), row, column


def build_result(
    algorithm: str,
    score: int,
    aligned_query: str,
    aligned_reference: str,
    query_span: tuple[int, int],
    reference_span: tuple[int, int],
    query_length: int,
    reference_length: int,
) -> AlignmentResult:
    """Count the alignment columns and calculate the percentages."""
    pairs = list(zip(aligned_query, aligned_reference))
    gaps = sum(1 for a, b in pairs if a == "-" or b == "-")
    matches = sum(1 for a, b in pairs if a == b)
    return AlignmentResult(
        algorithm=algorithm,
        score=score,
        aligned_query=aligned_query,
        aligned_reference=aligned_reference,
        query_start=query_span[0],
        query_end=query_span[1],
        reference_start=reference_span[0],
        reference_end=reference_span[1],
        matches=matches,
        mismatches=len(pairs) - matches - gaps,
        gaps=gaps,
        identity_pct=100 * matches / len(pairs) if pairs else 0.0,
        query_coverage_pct=100 * (query_span[1] - query_span[0]) / query_length,
        reference_coverage_pct=100 * (reference_span[1] - reference_span[0]) / reference_length,
    )
