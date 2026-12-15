"""Classification metrics for known test species (P12)."""

from sklearn.metrics import accuracy_score, confusion_matrix, precision_recall_fscore_support

from src.identification.species_identifier import AMBIGUOUS, UNKNOWN


def calculate_metrics(y_true: list[str], y_pred: list[str]) -> dict:
    """Compare true species with predictions and return values from 0 to 1.

    ``y_pred`` contains species names or the labels ``unknown`` and
    ``ambiguous``. These two labels count as errors because every true label is
    a known species. They are also counted separately. Macro values average over
    the species in ``y_true``, and a species that is never predicted has
    precision 0.

    In ``confusion_matrix`` the rows follow ``species`` and the columns follow
    ``prediction_labels``.
    """
    if not y_true or len(y_true) != len(y_pred):
        raise ValueError("y_true and y_pred must be non-empty and equally long")
    if {UNKNOWN, AMBIGUOUS} & set(y_true):
        raise ValueError("true labels must be species names")

    species = sorted(set(y_true))
    other_predictions = sorted(set(y_pred) - set(species) - {UNKNOWN, AMBIGUOUS})
    prediction_labels = species + other_predictions + [UNKNOWN, AMBIGUOUS]

    precision, recall, f1, support = precision_recall_fscore_support(
        y_true, y_pred, labels=species, average=None, zero_division=0
    )
    counts = confusion_matrix(y_true, y_pred, labels=prediction_labels)
    return {
        "n_samples": len(y_true),
        "accuracy": float(accuracy_score(y_true, y_pred)),
        "macro_precision": float(precision.mean()),
        "macro_recall": float(recall.mean()),
        "macro_f1": float(f1.mean()),
        "unknown_count": y_pred.count(UNKNOWN),
        "ambiguous_count": y_pred.count(AMBIGUOUS),
        "per_class": {
            name: {
                "precision": float(precision[i]),
                "recall": float(recall[i]),
                "f1": float(f1[i]),
                "support": int(support[i]),
            }
            for i, name in enumerate(species)
        },
        "species": species,
        "prediction_labels": prediction_labels,
        "confusion_matrix": counts[: len(species)].tolist(),
    }
