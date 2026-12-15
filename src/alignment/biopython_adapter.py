"""Biopython scores used only to check our own NW and SW implementations."""

from Bio.Align import PairwiseAligner

from src.models import ScoringConfig

MODES = {"nw": "global", "sw": "local"}


def biopython_score(query: str, reference: str, scoring: ScoringConfig, algorithm: str) -> int:
    """Return Biopython's optimal score for ``"nw"`` or ``"sw"`` with the same scores.

    Several alignments can share the optimal score, so scores are compared and
    aligned strings are not.
    """
    if algorithm not in MODES:
        raise ValueError(f"algorithm must be one of {sorted(MODES)}, got {algorithm!r}")
    aligner = PairwiseAligner(
        mode=MODES[algorithm],
        match_score=scoring.match,
        mismatch_score=scoring.mismatch,
        gap_score=scoring.gap,
    )
    return int(round(aligner.score(query, reference)))
