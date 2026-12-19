"""Tests for the metrics (P12) and the benchmark helpers (P13)."""

import pytest

from src.data.fasta_reader import load_reference_records
from src.evaluation import benchmark
from src.evaluation.benchmark import Evidence, choose_thresholds, load_folds, make_fragment
from src.evaluation.metrics import calculate_metrics
from src.evaluation.visualization import plot_confusion_matrices


def test_metrics_match_hand_calculation():
    # A: 2 of 3 found, nothing wrongly called A.  B: 2 of 2 found, one A called B.
    metrics = calculate_metrics(["A", "A", "A", "B", "B"], ["A", "A", "B", "B", "B"])
    assert metrics["accuracy"] == pytest.approx(4 / 5)
    assert metrics["per_class"]["A"]["precision"] == 1
    assert metrics["per_class"]["A"]["recall"] == pytest.approx(2 / 3)
    assert metrics["per_class"]["A"]["f1"] == pytest.approx(0.8)
    assert metrics["per_class"]["B"]["precision"] == pytest.approx(2 / 3)
    assert metrics["macro_precision"] == pytest.approx(5 / 6)
    assert metrics["macro_recall"] == pytest.approx(5 / 6)
    assert metrics["macro_f1"] == pytest.approx(0.8)


def test_unknown_and_ambiguous_are_errors_but_not_classes():
    metrics = calculate_metrics(["A", "A", "B", "B"], ["A", "unknown", "ambiguous", "B"])
    assert metrics["accuracy"] == 0.5
    assert (metrics["unknown_count"], metrics["ambiguous_count"]) == (1, 1)
    assert metrics["species"] == ["A", "B"]
    assert metrics["macro_precision"] == 1
    assert metrics["macro_recall"] == 0.5
    assert metrics["prediction_labels"] == ["A", "B", "unknown", "ambiguous"]
    assert metrics["confusion_matrix"] == [[1, 0, 1, 0], [0, 1, 0, 1]]


def test_prediction_outside_the_tested_species_stays_visible():
    metrics = calculate_metrics(["A", "B"], ["C", "B"])
    assert metrics["prediction_labels"] == ["A", "B", "C", "unknown", "ambiguous"]
    assert metrics["confusion_matrix"][0] == [0, 0, 1, 0, 0]
    assert metrics["macro_f1"] == 0.5


def test_never_predicted_species_scores_zero():
    metrics = calculate_metrics(["A", "B"], ["A", "unknown"])
    assert metrics["per_class"]["B"] == {"precision": 0, "recall": 0, "f1": 0, "support": 1}


@pytest.mark.parametrize("y_true,y_pred", [([], []), (["A"], []), (["unknown"], ["A"])])
def test_invalid_labels_are_rejected(y_true, y_pred):
    with pytest.raises(ValueError):
        calculate_metrics(y_true, y_pred)


@pytest.mark.parametrize("scheme", ["loso", "loho"])
def test_folds_never_offer_the_query_as_reference(scheme):
    folds = load_folds(scheme)
    assert len(folds) == 70
    assert all("ncbi_QB044644.1" not in fold.reference_ids | {fold.query_id} for fold in folds)
    assert all(fold.query_id not in fold.reference_ids for fold in folds)


def test_loho_references_never_repeat_the_query_sequence():
    sequence_of = {r.sequence_id: r.sequence for r in load_reference_records()}
    for fold in load_folds("loho"):
        assert sequence_of[fold.query_id] not in {sequence_of[r] for r in fold.reference_ids}


def test_excluded_record_leaves_queries_and_references():
    selected = load_reference_records()[0].sequence_id
    folds = load_folds("loso", frozenset({selected}))
    assert len(folds) == 69
    assert all(selected not in fold.reference_ids | {fold.query_id} for fold in folds)


def test_fragments_are_reproducible_and_have_the_requested_length():
    record = load_reference_records()[0]
    for length_pct in (100, 75, 50, 25):
        start, fragment = make_fragment(record, length_pct)
        assert (start, fragment) == make_fragment(record, length_pct)
        assert record.sequence[start : start + len(fragment)] == fragment
        assert len(fragment) == round(len(record.sequence) * length_pct / 100)
    assert make_fragment(record, 100) == (0, record.sequence)


def test_thresholds_separate_known_from_removed_species():
    known = [("A", Evidence("A", 98, 100, 20)), ("B", Evidence("B", 97, 100, 20))]
    removed = [("A", Evidence("B", 90, 100, 10)), ("B", Evidence("A", 88, 100, 10))]
    chosen = choose_thresholds(known, removed)
    # 91 to 97 all work. The middle value is used, and no margin is needed.
    assert (chosen.min_identity_pct, chosen.min_margin, chosen.validation_score) == (94, 0, 1)


def test_identity_threshold_comes_from_the_longest_equal_run():
    known = [("A", Evidence("A", 60, 100, 9)), ("A", Evidence("A", 100, 100, 9))]
    removed = [("A", Evidence("B", 50, 100, 9)), ("A", Evidence("B", 90, 100, 9))]
    # 51-60 and 91-100 score the same. Both runs have 10 values; the first is used.
    assert choose_thresholds(known, removed).min_identity_pct == 56


def test_threshold_score_weights_species_equally():
    # Three easy A records and one B record that always gets the wrong name.
    known = [("A", Evidence("A", 99, 100, 9))] * 3 + [("B", Evidence("A", 99, 100, 9))]
    removed = [("A", Evidence(None)), ("B", Evidence(None))]
    # Known round (1 + 0) / 2, removed round 1, so the mean is 0.75.
    assert choose_thresholds(known, removed).validation_score == 0.75


def test_validation_uses_only_fold_references_outside_the_own_group():
    class Hit:
        def __init__(self, sequence_id, species):
            self.sequence_id, self.species = sequence_id, species

    species_of = {"a1": "A", "a2": "A", "a3": "A", "b1": "B", "test": "B"}
    hits = [Hit(name, species) for name, species in species_of.items()]
    everyone = set(species_of)
    # a1 and a2 share a haplotype, and "test" is the test query of the fold.
    allowed = {"a1": {"a3", "b1", "test"}, "a2": {"a3", "b1", "test"}}
    allowed |= {name: everyone - {name} for name in ("a3", "b1")}
    known, removed = benchmark.validation_evidence(
        {name: hits for name in ("a1", "a2", "a3", "b1")},
        lambda used: sorted(hit.sequence_id for hit in used),
        {"a1", "a2", "a3", "b1"},
        allowed,
        species_of,
    )
    assert known == [("A", ["a3", "b1"]), ("A", ["a3", "b1"]), ("A", ["a1", "a2", "b1"])]
    assert removed[0] == ("A", ["b1"])
    assert removed[3] == ("B", ["a1", "a2", "a3"])


def test_confusion_matrix_figure_is_written(tmp_path):
    metrics = calculate_metrics(["Aus bus", "Cus dus"], ["Aus bus", "unknown"])
    path = tmp_path / "matrix.png"
    plot_confusion_matrices({"nw": metrics, "sw": metrics}, "Example", path)
    assert path.stat().st_size > 0
