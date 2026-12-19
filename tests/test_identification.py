"""Tests for reference ranking and the unknown/ambiguous rules (P11)."""

import pytest

import config
from src.data.fasta_reader import load_reference_records
from src.identification.species_identifier import decide_status, identify_species
from src.models import ReferenceRecord, ScoringConfig

REFERENCES = [
    ReferenceRecord("a1", "Species A", "edible", "ACGTACGTAC"),
    ReferenceRecord("a2", "Species A", "edible", "ACGTACGTTT"),
    ReferenceRecord("b1", "Species B", "poisonous", "ACGTACGGGG"),
    ReferenceRecord("c1", "Species C", "poisonous", "TTTTTTTTTT"),
]


def identify(query, references=REFERENCES, algorithm="nw", identity=80, coverage=80, margin=0):
    return identify_species(
        query, references, algorithm, ScoringConfig(), identity, coverage, margin
    )


@pytest.mark.parametrize("algorithm", ["nw", "sw"])
def test_exact_reference_is_identified(algorithm):
    result = identify("ACGTACGTAC", algorithm=algorithm)
    assert (result.status, result.predicted_species) == ("identified", "Species A")
    best = result.matches[0]
    assert (best.sequence_id, best.category, best.rank_score) == ("a1", "edible", 100)
    assert best.alignment.algorithm == algorithm


def test_each_species_appears_once_in_ranked_order():
    matches = identify("ACGTACGTAC").matches
    assert sorted(m.species for m in matches) == ["Species A", "Species B", "Species C"]
    scores = [m.rank_score for m in matches]
    assert scores == sorted(scores, reverse=True)


def test_result_does_not_depend_on_reference_order():
    assert identify("ACGTACGTAA") == identify("ACGTACGTAA", references=REFERENCES[::-1])


def test_weak_best_hit_is_unknown_and_keeps_the_ranking():
    result = identify("GGGGGGGGGG", identity=90)
    assert (result.status, result.predicted_species) == ("unknown", None)
    assert len(result.matches) == 3


def test_low_query_coverage_is_unknown():
    # SW finds a perfect match for only half of the query.
    reference = [ReferenceRecord("a", "Species A", "edible", "ACGTC")]
    query = "ACGTC" + "AAAAA"
    assert identify(query, reference, "sw", coverage=80).status == "unknown"
    assert identify(query, reference, "sw", coverage=50).status == "identified"


def test_identical_references_of_two_species_are_ambiguous():
    twins = [
        ReferenceRecord("x1", "Species X", "edible", "ACGTACGT"),
        ReferenceRecord("y1", "Species Y", "poisonous", "ACGTACGT"),
    ]
    result = identify("ACGTACGT", twins)
    assert (result.status, result.predicted_species) == ("ambiguous", None)
    assert [m.sequence_id for m in result.matches] == ["x1", "y1"]


def test_threshold_boundaries():
    # Equal to the identity/coverage threshold passes; equal to the margin does not.
    assert decide_status(90, 80, 5.1, 90, 80, 5) == "identified"
    assert decide_status(90, 80, 5, 90, 80, 5) == "ambiguous"
    assert decide_status(89.9, 80, 50, 90, 80, 5) == "unknown"
    assert decide_status(90, 79.9, 50, 90, 80, 5) == "unknown"


def test_bad_arguments_are_rejected():
    with pytest.raises(ValueError):
        identify("ACGT", algorithm="blast")
    with pytest.raises(ValueError):
        identify("ACGT", references=[])
    with pytest.raises(ValueError):
        identify("ACGN")
    with pytest.raises(ValueError):
        identify("")


def test_approved_full_its_policy_boundaries():
    thresholds = (config.MIN_IDENTITY_PCT, config.MIN_QUERY_COVERAGE_PCT, config.MIN_MARGIN)
    assert thresholds == (95, 80, 1)
    assert decide_status(95, 80, 1.01, *thresholds) == "identified"
    assert decide_status(95, 80, 1, *thresholds) == "ambiguous"
    assert decide_status(94.99, 100, 10, *thresholds) == "unknown"
    assert decide_status(100, 79.99, 10, *thresholds) == "unknown"


@pytest.mark.parametrize("algorithm", ["nw", "sw"])
def test_real_record_is_identified_without_itself(algorithm):
    records = load_reference_records()
    query = records[0]
    others = [r for r in records if r.sequence != query.sequence]
    result = identify_species(
        query.sequence, others, algorithm, config.DEFAULT_SCORING, 90, 90, 1
    )
    assert result.predicted_species == query.species
    assert query.sequence_id not in [m.sequence_id for m in result.matches]
