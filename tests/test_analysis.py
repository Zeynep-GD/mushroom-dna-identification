"""Unit checks for P09 and fast contract checks on the finalized library."""

from math import comb

import numpy as np
import pandas as pd
import pytest

from config import DEFAULT_SCORING, PRE_P14_ARCHIVE
from scripts.run_analysis import archived_similarity
from src.alignment.needleman_wunsch import needleman_wunsch
from src.analysis import similarity_matrix
from src.analysis.genetic_distance import build_distance_matrix
from src.analysis.similarity_matrix import build_similarity_matrix
from src.analysis.species_comparison import (
    resolve_accession_id,
    specimen_pairs,
    summarize_overlap,
    summarize_species_pairs,
)
from src.data.fasta_reader import load_reference_metadata, load_reference_records
from src.models import ReferenceRecord


def record(sequence_id: str, sequence: str, species: str = "Species A") -> ReferenceRecord:
    return ReferenceRecord(sequence_id, species, "edible", sequence)


def test_similarity_identity_bounds_and_indels():
    records = [record("a", "AAAA"), record("b", "AAAA"),
               record("c", "CCCC"), record("d", "AAA")]
    matrix = build_similarity_matrix(records, DEFAULT_SCORING)

    assert matrix.shape == (4, 4)
    assert list(matrix.index) == list(matrix.columns) == ["a", "b", "c", "d"]
    pd.testing.assert_frame_equal(matrix, matrix.T)
    assert (np.diag(matrix) == 100.0).all()
    assert ((matrix >= 0) & (matrix <= 100)).all().all()
    assert matrix.at["a", "b"] == 100
    assert matrix.at["a", "c"] == 0
    assert matrix.at["a", "d"] == 75


def test_canonical_orientation_and_nw_reuse(monkeypatch):
    records = [record("b", "CCCAAC"), record("a", "AACA", "Species B")]
    calls = []

    def track(query, reference, scoring):
        calls.append((query, reference, scoring))
        return needleman_wunsch(query, reference, scoring)

    monkeypatch.setattr(similarity_matrix, "needleman_wunsch", track)
    matrix = build_similarity_matrix(records, DEFAULT_SCORING)
    assert list(matrix.index) == ["b", "a"]  # Display order differs from query order.
    assert calls == [("AACA", "CCCAAC", DEFAULT_SCORING)]
    assert matrix.at["a", "b"] == pytest.approx(100 * 3 / 7)
    assert needleman_wunsch("CCCAAC", "AACA", DEFAULT_SCORING).identity_pct == pytest.approx(
        100 * 2 / 6
    )
    distance = build_distance_matrix(matrix)
    pd.testing.assert_frame_equal(distance, distance.T)
    assert distance.index.equals(matrix.index) and distance.columns.equals(matrix.columns)
    assert (np.diag(distance) == 0).all()
    assert ((distance >= 0) & (distance <= 1)).all().all()
    assert distance.at["a", "b"] == pytest.approx(1 - 3 / 7)
    assert len(calls) == 1  # Distance performs no new alignments.
    pd.testing.assert_frame_equal(matrix, build_similarity_matrix(records[::-1], DEFAULT_SCORING))


def test_rejects_duplicate_ids():
    with pytest.raises(ValueError, match="unique"):
        build_similarity_matrix([record("a", "A"), record("a", "A")], DEFAULT_SCORING)


@pytest.mark.parametrize(
    "values,columns",
    [
        ([[100, 50], [50, 100]], ["b", "a"]),
        ([[100, 50], [55, 100]], ["a", "b"]),
        ([[99, 50], [50, 100]], ["a", "b"]),
        ([[100, 110], [110, 100]], ["a", "b"]),
        ([[100, np.nan], [np.nan, 100]], ["a", "b"]),
    ],
)
def test_distance_rejects_invalid_similarity(values, columns):
    with pytest.raises(ValueError):
        build_distance_matrix(pd.DataFrame(values, index=["a", "b"], columns=columns))


def test_stratification_and_overlap_exclude_self_and_mirrored_pairs():
    records = [record("a", "AAAA"), record("b", "AAAC"), record("c", "AAAA", "Species B")]
    matrix = build_similarity_matrix(records, DEFAULT_SCORING)
    pairs = specimen_pairs(matrix, records)
    summary = summarize_species_pairs(pairs, ["Species A", "Species B"])
    assert summary["pair_count"].tolist() == [1, 2, 0]
    assert summary["mean"].iloc[:2].tolist() == pytest.approx([75, 87.5])
    assert summary["std"].iloc[:2].tolist() == pytest.approx([0, 12.5])
    overlap = summarize_overlap(pairs)
    assert overlap["within_at_or_below_between_max"] == 1
    assert overlap["between_at_or_above_within_min"] == 2
    assert overlap["overlap_width_pct_points"] == 0  # The ranges touch at 75%.


def test_accession_resolution_requires_exactly_one_match():
    metadata = [{"accession": "DUMMY.1", "sequence_id": "tag-unrelated-to-accession"}]
    assert resolve_accession_id(metadata, "DUMMY.1") == "tag-unrelated-to-accession"
    for rows, accession in ((metadata, "DUMMY.2"), (metadata * 2, "DUMMY.1")):
        with pytest.raises(ValueError, match="Expected one metadata row"):
            resolve_accession_id(rows, accession)


def test_reference_pair_counts_and_sensitivity(monkeypatch):
    archived = PRE_P14_ARCHIVE / "data" / "processed"
    records = load_reference_records(archived / "reference.fasta", archived / "metadata.csv")
    species = sorted({reference.species for reference in records})
    calls = 0
    alignment = needleman_wunsch("A", "A", DEFAULT_SCORING)

    def count(*args):
        nonlocal calls
        calls += 1
        return alignment

    monkeypatch.setattr(similarity_matrix, "needleman_wunsch", count)
    full = build_similarity_matrix(records, DEFAULT_SCORING)
    suspect = resolve_accession_id(load_reference_metadata(archived / "metadata.csv"), "QB044644.1")
    reduced = full.drop(index=suspect, columns=suspect)
    assert full.shape == (71, 71)
    assert reduced.shape == (70, 70)
    assert set(full.index) - set(reduced.index) == {suspect}
    assert len({reference.sequence for reference in records}) < len(full)
    for matrix, total, within, pleurotus in (
        (full, 2485, 535, 91), (reduced, 2415, 522, 78)
    ):
        pairs = specimen_pairs(matrix, records)
        summary = summarize_species_pairs(pairs, species)
        assert len(pairs) == total
        assert summary.loc[summary["comparison"] == "within", "pair_count"].sum() == within
        assert summary.loc[summary["comparison"] == "between", "pair_count"].sum() == total - within
        assert summary.loc[
            (summary["species_1"] == "Pleurotus ostreatus")
            & (summary["species_2"] == "Pleurotus ostreatus"), "pair_count"
        ].item() == pleurotus
    assert calls == comb(len(full), 2)


def test_p09_archived_pair_identities_match_active_library():
    records = sorted(load_reference_records(), key=lambda item: (item.species, item.sequence_id))
    matrix = archived_similarity(records)
    assert matrix.shape == (70, 70)
    assert "ncbi_QB044644.1" not in matrix.index
    assert len(specimen_pairs(matrix, records)) == 2415
    assert (build_distance_matrix(matrix).to_numpy().diagonal() == 0).all()
