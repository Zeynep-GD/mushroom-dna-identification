"""The decision policy: when is a leading hit good enough to name a species?"""

from dataclasses import dataclass

from src.identification.species_identifier import UNKNOWN, decide_status


@dataclass(frozen=True)
class Policy:
    """Thresholds for one method.

    ``min_margin`` is in rank-score points for NW/SW and in percent of the
    leading bit score for BLAST+. ``min_query_length`` counts submitted bases.
    """

    min_identity_pct: float
    min_query_coverage_pct: float
    min_margin: float
    min_query_length: int = 0

    def decide(self, query_length: int, identity_pct: float, query_coverage_pct: float,
               margin: float) -> str:
        """Return identified, unknown or ambiguous for one leading hit."""
        if query_length < self.min_query_length:
            return UNKNOWN
        return decide_status(identity_pct, query_coverage_pct, margin, self.min_identity_pct,
                             self.min_query_coverage_pct, self.min_margin)
