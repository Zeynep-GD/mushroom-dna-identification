"""Smoke tests for the shared project foundation."""

from pathlib import Path

import config
from src.models import (
    AlignmentResult,
    IdentificationResult,
    ReferenceRecord,
    ScoringConfig,
    SpeciesMatch,
)


def test_shared_defaults() -> None:
    assert config.RANDOM_SEED == 42
    assert ScoringConfig() == ScoringConfig(match=2, mismatch=-1, gap=-2)
    assert config.DEFAULT_SCORING == ScoringConfig()


def test_project_paths() -> None:
    root = Path(__file__).resolve().parents[1]
    assert config.PROJECT_ROOT == root

    configured_paths = {
        "data": config.DATA_DIR,
        "data/raw": config.RAW_DATA_DIR,
        "data/raw/ncbi": config.NCBI_RAW_DIR,
        "data/raw/unite": config.UNITE_RAW_DIR,
        "data/processed": config.PROCESSED_DATA_DIR,
        "data/samples": config.SAMPLES_DIR,
        "results": config.RESULTS_DIR,
        "results/tables": config.TABLES_DIR,
        "results/figures": config.FIGURES_DIR,
        "results/trees": config.TREES_DIR,
    }
    for relative_path, configured_path in configured_paths.items():
        assert configured_path == root / relative_path
        assert configured_path.is_dir()

    for relative_path in ("tests", "docs", "docs/report", "docs/presentation"):
        assert (root / relative_path).is_dir(), relative_path

    for package in (
        "src",
        "src/data",
        "src/alignment",
        "src/identification",
        "src/analysis",
        "src/evaluation",
        "src/ui",
        "scripts",
        "experiments",
    ):
        assert (root / package / "__init__.py").is_file(), package


def test_shared_models_can_be_composed() -> None:
    record = ReferenceRecord(
        sequence_id="test-only",
        species="Test species",
        category="edible",
        sequence="A",
    )
    alignment = AlignmentResult(
        algorithm="nw",
        score=2,
        aligned_query="A",
        aligned_reference=record.sequence,
        query_start=0,
        query_end=1,
        reference_start=0,
        reference_end=1,
        matches=1,
        mismatches=0,
        gaps=0,
        identity_pct=100.0,
        query_coverage_pct=100.0,
        reference_coverage_pct=100.0,
    )
    match = SpeciesMatch(
        species=record.species,
        sequence_id=record.sequence_id,
        category=record.category,
        alignment=alignment,
        rank_score=100.0,
    )
    result = IdentificationResult(
        status="identified",
        predicted_species=record.species,
        matches=[match],
    )

    assert result.predicted_species == result.matches[0].species
    assert result.matches[0].sequence_id == record.sequence_id
    assert result.matches[0].alignment is alignment
    assert IdentificationResult("unknown", None, []).predicted_species is None
