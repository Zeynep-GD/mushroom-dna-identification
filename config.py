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

RANDOM_SEED = 42
DEFAULT_SCORING = ScoringConfig()

# P04 will establish quality-control limits.
MIN_SEQUENCE_LENGTH_BP: int | None = None
MAX_SEQUENCE_LENGTH_BP: int | None = None
MAX_AMBIGUOUS_BASE_FRACTION: float | None = None

# P13 will use validation data to select identification thresholds.
MIN_IDENTITY_PCT: float | None = None
MIN_QUERY_COVERAGE_PCT: float | None = None
MIN_MARGIN: float | None = None
