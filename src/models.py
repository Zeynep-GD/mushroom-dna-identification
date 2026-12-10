"""Shared data exchanged between project modules."""

from dataclasses import dataclass


@dataclass
class ScoringConfig:
    """Match, mismatch, and linear gap scores used for alignment."""

    match: int = 2
    mismatch: int = -1
    gap: int = -2


@dataclass
class AlignmentResult:
    """Result of an NW or SW alignment, including counts and 0–100 percentages."""

    algorithm: str
    score: int
    aligned_query: str
    aligned_reference: str
    # Both spans use zero-based coordinates in the original sequences,
    # with inclusive starts and exclusive ends.
    query_start: int
    query_end: int
    reference_start: int
    reference_end: int
    matches: int
    mismatches: int
    gaps: int  # Number of alignment columns containing a gap.
    identity_pct: float
    query_coverage_pct: float
    reference_coverage_pct: float


@dataclass
class ReferenceRecord:
    """A reference sequence and its species metadata."""

    sequence_id: str
    species: str
    category: str
    sequence: str


@dataclass
class SpeciesMatch:
    """One species' top reference match and its ranking score."""

    species: str
    sequence_id: str
    category: str
    alignment: AlignmentResult
    rank_score: float


@dataclass
class IdentificationResult:
    """An identified, unknown, or ambiguous outcome with ranked species hits."""

    status: str
    predicted_species: str | None
    matches: list[SpeciesMatch]  # One best hit per species, in ranked order.
