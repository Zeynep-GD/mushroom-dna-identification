"""Tests for the metrics (P12) and the benchmark helpers (P13)."""

import pytest

from src.evaluation.metrics import calculate_metrics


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
