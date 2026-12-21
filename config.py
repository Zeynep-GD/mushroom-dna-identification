"""Shared paths, alignment defaults, and settings for Mushroom DNA Identification."""

from pathlib import Path

from src.models import ScoringConfig

PROJECT_ROOT = Path(__file__).resolve().parent

DATA_DIR = PROJECT_ROOT / "data"
RAW_DATA_DIR = DATA_DIR / "raw"
NCBI_RAW_DIR = RAW_DATA_DIR / "ncbi"
UNITE_RAW_DIR = RAW_DATA_DIR / "unite"
PROCESSED_DATA_DIR = DATA_DIR / "processed"
SAMPLES_DIR = DATA_DIR / "samples"

RESULTS_DIR = PROJECT_ROOT / "results"
TABLES_DIR = RESULTS_DIR / "tables"
FIGURES_DIR = RESULTS_DIR / "figures"
TREES_DIR = RESULTS_DIR / "trees"
PRE_P14_ARCHIVE = RESULTS_DIR / "historical" / "pre_p14_final"

RANDOM_SEED = 42
DEFAULT_SCORING = ScoringConfig()

# The observed ITS intervals are species-dependent and unevenly annotated.
# Use boundary evidence for completeness. Leave global length cutoffs unset.
MIN_SEQUENCE_LENGTH_BP: int | None = None
MAX_SEQUENCE_LENGTH_BP: int | None = None
MAX_AMBIGUOUS_BASE_FRACTION: float = 0.0
# Practical per-species specimen planning target (P04-R3 / P04-FINAL).
TARGET_SPECIMENS_PER_SPECIES_MIN = 8
TARGET_SPECIMENS_PER_SPECIES_MAX = 12
# Legacy P04/P04-R2 60/20/20 static split settings retained for historical split_dataset() compatibility.
MIN_GROUPS_PER_SPECIES = 15
MAX_GROUPS_PER_SPECIES = 30

# Provisional full-ITS application policy. P13 still calibrates within its folds.
MIN_IDENTITY_PCT = 95.0
MIN_QUERY_COVERAGE_PCT = 80.0
# NW/SW use normalized rank-score points. BLAST uses a relative bit-score lead (%).
MIN_MARGIN = 1.0

# Decision policy of the application per method, as (minimum identity %, minimum
# query coverage %, minimum margin, minimum query length bp). The values above are
# the baseline; see docs/evaluation_v2.md for how these were chosen.
APPLICATION_POLICIES = {
    "nw": (95.0, 80.0, 1.0, 50),
    "sw": (96.5, 80.0, 1.5, 50),
    "blastn": (96.5, 80.0, 7.5, 50),
}
# Below this length the application warns that a match may only cover conserved DNA.
SHORT_QUERY_WARNING_BP = 400

# Size limits for interactive queries, checked before any alignment. One NW or SW
# matrix needs 8 bytes per cell, so an unlimited query could exhaust memory.
MAX_QUERY_LENGTH_BP = 5000
MAX_UPLOAD_BYTES = 1_048_576
MAX_UPLOAD_RECORDS = 100
