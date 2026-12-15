"""Reference-based species identification (P11).

The query is aligned with every reference, each species keeps its best
reference, and fixed rules turn the ranking into one of three outcomes:
identified, unknown or ambiguous.
"""

from src.alignment.needleman_wunsch import needleman_wunsch
from src.alignment.smith_waterman import smith_waterman
from src.models import IdentificationResult, ReferenceRecord, ScoringConfig, SpeciesMatch

IDENTIFIED = "identified"
UNKNOWN = "unknown"
AMBIGUOUS = "ambiguous"

ALIGNERS = {"nw": needleman_wunsch, "sw": smith_waterman}


def align_to_references(
    query: str, references: list[ReferenceRecord], algorithm: str, scoring: ScoringConfig
) -> list[SpeciesMatch]:
    """Align the query with every reference and return one match per reference."""
    if algorithm not in ALIGNERS:
        raise ValueError(f"algorithm must be one of {sorted(ALIGNERS)}, got {algorithm!r}")
    if not references:
        raise ValueError("at least one reference is required")
    matches = []
    for record in references:
        alignment = ALIGNERS[algorithm](query, record.sequence, scoring)
        rank_score = alignment.identity_pct * alignment.query_coverage_pct / 100
        matches.append(
            SpeciesMatch(
                record.species, record.sequence_id, record.category, alignment, rank_score
            )
        )
    return matches


def rank_species(matches: list[SpeciesMatch]) -> list[SpeciesMatch]:
    """Keep the best match of each species, best species first.

    Ties in ``rank_score`` are resolved by the alignment score and then by
    ``sequence_id``, so the order never depends on the order of the references.
    """
    ordered = sorted(matches, key=lambda m: (-m.rank_score, -m.alignment.score, m.sequence_id))
    best: dict[str, SpeciesMatch] = {}
    for match in ordered:
        best.setdefault(match.species, match)
    return list(best.values())


def decide_status(
    identity_pct: float,
    query_coverage_pct: float,
    margin: float,
    min_identity_pct: float,
    min_query_coverage_pct: float,
    min_margin: float,
) -> str:
    """Apply the decision rules to the best hit.

    ``margin`` is the lead over the second species. Weak evidence is reported
    as unknown before the lead is considered.
    """
    if identity_pct < min_identity_pct or query_coverage_pct < min_query_coverage_pct:
        return UNKNOWN
    if margin <= min_margin:
        return AMBIGUOUS
    return IDENTIFIED


def species_margin(ranked: list[SpeciesMatch]) -> float:
    """Return the ``rank_score`` lead of the best species (infinite without a rival)."""
    if len(ranked) < 2:
        return float("inf")
    return ranked[0].rank_score - ranked[1].rank_score


def identify_species(
    query: str,
    references: list[ReferenceRecord],
    algorithm: str,
    scoring: ScoringConfig,
    min_identity_pct: float,
    min_query_coverage_pct: float,
    min_margin: float,
) -> IdentificationResult:
    """Identify the species of a DNA sequence with NW (``"nw"``) or SW (``"sw"``).

    The thresholds have no universal default and must be given explicitly.
    ``matches`` holds the best hit of every species for all three outcomes.
    """
    ranked = rank_species(align_to_references(query, references, algorithm, scoring))
    best = ranked[0]
    status = decide_status(
        best.alignment.identity_pct,
        best.alignment.query_coverage_pct,
        species_margin(ranked),
        min_identity_pct,
        min_query_coverage_pct,
        min_margin,
    )
    return IdentificationResult(status, best.species if status == IDENTIFIED else None, ranked)
