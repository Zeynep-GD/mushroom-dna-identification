"""Leakage-free benchmark of NW, SW and local BLAST+ (P13).

Each fold names one test query and the references it may be compared with.
Thresholds are chosen inside the fold, from its references only:

* Every reference takes a turn as a validation query. It is compared with the
  fold's other references, without its own haplotype or specimen group.
* In a second round its whole species is removed as well. The correct answer is
  then to give no species name.

The test query never takes part in this choice.
"""

import random
import tempfile
import time
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

import config
from src.evaluation.metrics import calculate_metrics
from src.identification.blast_adapter import (
    BlastHit,
    bit_score_margin,
    build_database,
    rank_blast_species,
    search_database,
)
from src.identification.species_identifier import (
    IDENTIFIED,
    align_to_references,
    decide_status,
    rank_species,
    species_margin,
)
from src.models import ReferenceRecord, ScoringConfig, SpeciesMatch

ALIGNMENT_METHODS = ("nw", "sw")
BLAST_METHOD = "blastn"

# Candidate thresholds. The margin is in rank_score points for NW/SW and in
# percent of the best bit score for BLAST.
IDENTITY_GRID = np.arange(0, 101)
COVERAGE_GRID = (0, 50, 60, 70, 80, 90)
MARGIN_GRID = (0, 0.5, 1, 2, 3, 5)

PREDICTION_COLUMNS = [
    "sequence_id",
    "true_species",
    "predicted_species",
    "status",
    "algorithm",
    "identity_pct",
    "query_coverage_pct",
    "rank_score",
    "runtime_ms",
]


@dataclass
class Fold:
    """One test query with the references it may be compared with."""

    fold_id: str
    query_id: str
    species: str
    barcode_status: str
    reference_ids: set[str]


@dataclass
class Evidence:
    """The numbers the decision rules need for one query."""

    top_species: str | None
    identity_pct: float = 0.0
    query_coverage_pct: float = 0.0
    margin: float = 0.0
    score: float = 0.0  # alignment score (NW/SW) or bit score (BLAST)


@dataclass
class Thresholds:
    """Decision thresholds and the validation score they reached."""

    min_identity_pct: float
    min_query_coverage_pct: float
    min_margin: float
    validation_score: float | None


def load_folds(scheme: str, excluded_ids: frozenset[str] = frozenset()) -> list[Fold]:
    """Read the ``loso`` or ``loho`` folds, optionally without some records."""
    table = pd.read_csv(config.PROCESSED_DATA_DIR / f"{scheme}_folds.csv", dtype=str)
    folds = []
    for row in table.itertuples():
        if row.eligible != "true" or row.query_sequence_id in excluded_ids:
            continue
        references = set(row.reference_sequence_ids.split("|")) - excluded_ids
        if row.query_sequence_id in references:
            raise ValueError(f"{row.fold_id}: the query is among its own references")
        folds.append(
            Fold(row.fold_id, row.query_sequence_id, row.species, row.barcode_status, references)
        )
    return folds


def make_fragment(record: ReferenceRecord, length_pct: int) -> tuple[int, str]:
    """Cut one continuous fragment at a fixed random position.

    The position depends only on the seed, the record and the length, so all
    methods and experiments receive the same fragment.
    """
    length = round(len(record.sequence) * length_pct / 100)
    generator = random.Random(f"{config.RANDOM_SEED}:{record.sequence_id}:{length_pct}")
    start = generator.randint(0, len(record.sequence) - length)
    return start, record.sequence[start : start + length]


def alignment_evidence(matches: list[SpeciesMatch]) -> Evidence:
    """Summarise NW or SW matches with the ranking used by ``identify_species``."""
    ranked = rank_species(matches)
    best = ranked[0].alignment
    return Evidence(
        ranked[0].species,
        best.identity_pct,
        best.query_coverage_pct,
        species_margin(ranked),
        best.score,
    )


def blast_evidence(hits: list[BlastHit]) -> Evidence:
    """Summarise BLAST hits. Without any hit there is no species to report."""
    ranked = rank_blast_species(hits)
    if not ranked:
        return Evidence(None)
    best = ranked[0]
    return Evidence(
        best.species,
        best.identity_pct,
        best.query_coverage_pct,
        bit_score_margin(ranked),
        best.bit_score,
    )


def validation_evidence(
    results: dict[str, list],
    summarise,
    reference_ids: set[str],
    allowed_ids: dict[str, set[str]],
    species_of: dict[str, str],
) -> tuple[list[tuple[str, Evidence]], list[tuple[str, Evidence]]]:
    """Build the two validation rounds of one fold.

    ``results[q]`` holds the hits of query ``q``. ``allowed_ids[q]`` are the
    records outside the haplotype and specimen group of ``q``. Returns
    (true species, evidence) pairs for the known and the removed-species round.
    """
    missing = reference_ids - allowed_ids.keys()
    if missing:
        raise ValueError(f"No leave-one-haplotype-out fold for: {', '.join(sorted(missing))}")

    known, removed = [], []
    for query_id in sorted(reference_ids):
        species = species_of[query_id]
        usable = reference_ids & allowed_ids[query_id]
        hits = [hit for hit in results[query_id] if hit.sequence_id in usable]
        if any(species_of[name] == species for name in usable):
            known.append((species, summarise(hits)))
        other_species = [hit for hit in hits if hit.species != species]
        removed.append((species, summarise(other_species) if other_species else Evidence(None)))
    return known, removed


def choose_thresholds(
    known: list[tuple[str, Evidence]], removed: list[tuple[str, Evidence]]
) -> Thresholds:
    """Pick the thresholds with the best balanced validation score.

    The score is the mean of two rates, each averaged over species: correct
    names in the known round and withheld names in the removed-species round.
    Among equal scores the smallest margin and coverage are used, then the
    middle of the longest run of identity values. The middle keeps a distance
    from both kinds of error.
    """

    def to_arrays(cases):
        identity = np.array([e.identity_pct for _, e in cases])
        coverage = np.array([e.query_coverage_pct for _, e in cases])
        margin = np.array([e.margin for _, e in cases])
        correct = np.array([e.top_species == species for species, e in cases])
        named = np.array([e.top_species is not None for _, e in cases])
        names = [species for species, _ in cases]
        # Every species has the same total weight, however many records it has.
        weight = np.array([1 / names.count(name) for name in names]) / len(set(names))
        return identity, coverage, margin, correct, named, weight

    known_id, known_cov, known_margin, known_correct, _, known_weight = to_arrays(known)
    new_id, new_cov, new_margin, _, new_named, new_weight = to_arrays(removed)

    best_score, best_choice, best_identities = -1.0, (0.0, 0.0), []
    for min_margin in MARGIN_GRID:
        for min_coverage in COVERAGE_GRID:
            for min_identity in IDENTITY_GRID:
                # Same rules as decide_status(), applied to all cases at once.
                accepted = (
                    (known_id >= min_identity)
                    & (known_cov >= min_coverage)
                    & (known_margin > min_margin)
                )
                wrongly_named = (
                    new_named
                    & (new_id >= min_identity)
                    & (new_cov >= min_coverage)
                    & (new_margin > min_margin)
                )
                found = known_weight[accepted & known_correct].sum()
                withheld = 1 - new_weight[wrongly_named].sum()
                score = round(float(found + withheld) / 2, 9)
                if score > best_score:
                    best_score, best_choice = score, (min_coverage, min_margin)
                    best_identities = [min_identity]
                elif score == best_score and best_choice == (min_coverage, min_margin):
                    best_identities.append(min_identity)
    runs = np.split(best_identities, np.flatnonzero(np.diff(best_identities) > 1) + 1)
    longest = max(runs, key=len)
    middle = longest[len(longest) // 2]
    return Thresholds(float(middle), float(best_choice[0]), float(best_choice[1]), best_score)


def align_all(
    queries: dict[str, str], records: list[ReferenceRecord], algorithm: str, scoring: ScoringConfig
) -> tuple[dict[str, list[SpeciesMatch]], dict[tuple[str, str], float]]:
    """Align every query with every record once and time each alignment.

    A pairwise alignment does not depend on the other references, so each fold
    can later select its own pairs from this table.
    """
    matches, times = {}, {}
    for query_id, query in queries.items():
        matches[query_id] = []
        for record in records:
            started = time.perf_counter()
            matches[query_id] += align_to_references(query, [record], algorithm, scoring)
            times[query_id, record.sequence_id] = 1000 * (time.perf_counter() - started)
    return matches, times


def evaluate_fold(
    fold: Fold, algorithm: str, evidence: Evidence, thresholds: Thresholds, runtime_ms: float
) -> dict:
    """Apply the fold's thresholds to the test query and return one result row."""
    status = decide_status(
        evidence.identity_pct,
        evidence.query_coverage_pct,
        evidence.margin,
        thresholds.min_identity_pct,
        thresholds.min_query_coverage_pct,
        thresholds.min_margin,
    )
    if evidence.top_species is None:
        status = "unknown"
    return {
        "sequence_id": fold.query_id,
        "true_species": fold.species,
        "predicted_species": evidence.top_species if status == IDENTIFIED else status,
        "status": status,
        "algorithm": algorithm,
        "identity_pct": round(evidence.identity_pct, 4),
        "query_coverage_pct": round(evidence.query_coverage_pct, 4),
        "rank_score": round(evidence.identity_pct * evidence.query_coverage_pct / 100, 4),
        "runtime_ms": round(runtime_ms, 3),
        "fold_id": fold.fold_id,
        "barcode_status": fold.barcode_status,
        "top_species": evidence.top_species or "",
        "alignment_or_bit_score": evidence.score,
        "margin": round(evidence.margin, 4),
        "min_identity_pct": thresholds.min_identity_pct,
        "min_query_coverage_pct": thresholds.min_query_coverage_pct,
        "min_margin": thresholds.min_margin,
        "validation_score": thresholds.validation_score,
    }


def application_prediction(fold: Fold, algorithm: str, evidence: Evidence, runtime_ms: float) -> dict:
    """Apply the frozen app policy to the same held-out match evidence."""
    fixed = Thresholds(config.MIN_IDENTITY_PCT, config.MIN_QUERY_COVERAGE_PCT, config.MIN_MARGIN, None)
    return evaluate_fold(fold, algorithm, evidence, fixed, runtime_ms)


def run_alignment_method(
    algorithm: str,
    folds: list[Fold],
    allowed_ids: dict[str, set[str]],
    matches: dict[str, list[SpeciesMatch]],
    times: dict[tuple[str, str], float],
    species_of: dict[str, str],
    application_rows: list[dict] | None = None,
) -> list[dict]:
    """Evaluate all folds with NW or SW from the precomputed alignments."""
    rows = []
    for fold in folds:
        inner = validation_evidence(
            matches, alignment_evidence, fold.reference_ids, allowed_ids, species_of
        )
        own = [m for m in matches[fold.query_id] if m.sequence_id in fold.reference_ids]
        runtime = sum(times[fold.query_id, name] for name in fold.reference_ids)
        evidence = alignment_evidence(own)
        rows.append(
            evaluate_fold(fold, algorithm, evidence, choose_thresholds(*inner), runtime)
        )
        if application_rows is not None:
            application_rows.append(application_prediction(fold, algorithm, evidence, runtime))
    return rows


def run_blast_method(
    folds: list[Fold],
    allowed_ids: dict[str, set[str]],
    queries: dict[str, str],
    records: list[ReferenceRecord],
    application_rows: list[dict] | None = None,
    validation_cache: dict[frozenset[str], Thresholds] | None = None,
) -> list[dict]:
    """Evaluate all folds with BLAST+. Every fold gets a database of its own."""
    species_of = {record.sequence_id: record.species for record in records}
    cache = {} if validation_cache is None else validation_cache
    rows = []
    for fold in folds:
        key = frozenset(fold.reference_ids)
        references = [r for r in records if r.sequence_id in fold.reference_ids]
        with tempfile.TemporaryDirectory() as folder:
            database = build_database(references, Path(folder))
            if key not in cache:
                inner_hits = search_database(
                    {name: queries[name] for name in sorted(fold.reference_ids)}, database
                )
                inner = validation_evidence(
                    inner_hits, blast_evidence, fold.reference_ids, allowed_ids, species_of
                )
                cache[key] = choose_thresholds(*inner)
            started = time.perf_counter()
            hits = search_database({fold.query_id: queries[fold.query_id]}, database)
            runtime = 1000 * (time.perf_counter() - started)
        evidence = blast_evidence(hits[fold.query_id])
        row = evaluate_fold(fold, BLAST_METHOD, evidence, cache[key], runtime)
        build_ms = round(database.build_ms, 3)
        rows.append({**row, "database_build_ms": build_ms})
        if application_rows is not None:
            fixed = application_prediction(fold, BLAST_METHOD, evidence, runtime)
            application_rows.append({**fixed, "database_build_ms": build_ms})
    return rows


def summarise_scenario(scenario: str, algorithm: str, rows: list[dict]) -> tuple[dict, dict]:
    """Return the agreed metric row and a row with supporting details."""
    metrics = calculate_metrics(
        [row["true_species"] for row in rows], [row["predicted_species"] for row in rows]
    )
    main = {
        "algorithm": algorithm,
        "scenario": scenario,
        "n_samples": metrics["n_samples"],
        **{
            name: round(metrics[name], 4)
            for name in ("accuracy", "macro_precision", "macro_recall", "macro_f1")
        },
        "mean_runtime_ms": round(float(np.mean([row["runtime_ms"] for row in rows])), 3),
    }
    correct_by_barcode = defaultdict(list)
    for row in rows:
        correct_by_barcode[row["barcode_status"]].append(
            row["predicted_species"] == row["true_species"]
        )
    details = {
        "algorithm": algorithm,
        "scenario": scenario,
        "top1_accuracy_without_thresholds": round(
            float(np.mean([row["top_species"] == row["true_species"] for row in rows])), 4
        ),
        "unknown_count": metrics["unknown_count"],
        "ambiguous_count": metrics["ambiguous_count"],
        "wrong_species_count": sum(
            row["status"] == IDENTIFIED and row["predicted_species"] != row["true_species"]
            for row in rows
        ),
    }
    named = sum(row["status"] == IDENTIFIED for row in rows)
    correct_named = named - details["wrong_species_count"]
    details.update(
        named_count=named,
        correct_named_count=correct_named,
        identification_rate=round(named / len(rows), 4),
        accuracy_among_named=round(correct_named / named, 4) if named else None,
    )
    for status in ("known_barcode", "unseen_barcode"):
        results = correct_by_barcode[status]
        details[f"{status}_n"] = len(results)
        details[f"{status}_accuracy"] = round(float(np.mean(results)), 4) if results else None
    for name in ("min_identity_pct", "min_query_coverage_pct", "min_margin"):
        details[f"median_{name}"] = float(np.median([row[name] for row in rows]))
    return main, details
