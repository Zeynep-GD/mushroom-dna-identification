"""Small synthetic fixtures for validation of the ITSx output contract."""

from pathlib import Path

import pytest
from Bio.Seq import reverse_complement

from src.data.download_sequences import CollectionError
from src.data.itsx import REGION_FILES, read_itsx
from src.data.preprocessing import Interval, reconcile_boundary_decision, reconcile_methods


def write_fixture(prefix: Path, results: dict[str, tuple[str, str, str]], position_rows: str, count: int) -> None:
    prefix.with_suffix(".summary.txt").write_text(
        f"Number of sequences in input file: {count}\nITSx run finished at some time.\n", encoding="utf-8")
    prefix.with_suffix(".positions.txt").write_text(position_rows, encoding="utf-8")
    for index, region in enumerate(REGION_FILES):
        prefix.with_suffix(f".{region}.fasta").write_text("".join(
            f">{accession}\n{''.join(parts) if index == 0 else parts[index - 1]}\n"
            for accession, parts in results.items()), encoding="utf-8")


def test_import_checks_three_components_and_reverse_coordinates(tmp_path):
    prefix = tmp_path / "run"
    positions = "{0}\t14 bp.\tSSU: 1-2\tITS1: 3-5\t5.8S: 6-8\tITS2: 9-11\tLSU: 12-14\t\n"
    fragments = ("GAT", "GCG", "AGA")
    raw = "TT" + "".join(fragments) + "CCA"
    sequences = {"T001.1": raw, "T002.1": str(reverse_complement(raw)), "T003.1": raw}
    write_fixture(prefix, {"T001.1": fragments, "T002.1": fragments},
                  positions.format("T001.1") + positions.format("T002.1"), len(sequences))
    imported = read_itsx(prefix, sequences)
    direct, status, parts = imported["T001.1"]
    reverse, reverse_status, _ = imported["T002.1"]
    assert status == reverse_status == "complete" and parts == ("ITS1", "5.8S", "ITS2")
    assert (direct.start, direct.end, direct.strand) == (2, 11, 1)
    assert (reverse.start, reverse.end, reverse.strand) == (3, 12, -1)
    assert direct.extract(raw) == reverse.extract(sequences["T002.1"]) == "".join(fragments)
    assert imported["T003.1"] == (None, "not_detected", ())

    prefix.with_suffix(".5_8S.fasta").write_text(">T001.1\nAAA\n>T002.1\nGCG\n", encoding="utf-8")
    assert read_itsx(prefix, sequences)["T001.1"][1] == "inconsistent_profile_outputs"
    prefix.with_suffix(".full.fasta").write_text(">OTHER.1\nGATGCGAGA", encoding="utf-8")
    with pytest.raises(CollectionError, match="Unknown"):
        read_itsx(prefix, sequences)


def test_missing_component_and_chimera_are_not_complete(tmp_path):
    prefix = tmp_path / "run"
    write_fixture(prefix, {}, "T001.1\t9 bp.\tITS1: Not found\nT002.1\t9 bp.\tChimeric!\n", 2)
    result = read_itsx(prefix, {"T001.1": "CCCGGGAAA", "T002.1": "GGGAAACCC"})
    assert result["T001.1"][1] == "no_complete_profile"
    assert result["T002.1"][1] == "possible_chimera"
    prefix.with_suffix(".summary.txt").write_text("ITSx run started.", encoding="utf-8")
    with pytest.raises(CollectionError, match="completed run"):
        read_itsx(prefix, {"T001.1": "CCCGGGAAA", "T002.1": "GGGAAACCC"})


def test_itsx_113_lsu_overhang_requires_exact_raw_base_and_flanks(tmp_path):
    prefix = tmp_path / "run"
    position = "T001.1\t14 bp.\tSSU: 1-2\tITS1: 3-5\t5.8S: 6-8\tITS2: 9-11\tLSU: 12-14\t\n"
    sequences = {"T001.1": "TTGATGCGAGACCA"}
    write_fixture(prefix, {"T001.1": ("GAT", "GCG", "AGA")}, position, 1)
    full = prefix.with_suffix(".full.fasta")
    full.write_text(">T001.1\nGATGCGAGAC\n", encoding="utf-8")
    interval, status, _ = read_itsx(prefix, sequences)["T001.1"]
    assert status == "complete" and "verified LSU base" in interval.evidence
    assert interval.extract(sequences["T001.1"]) == "GATGCGAGA"
    full.write_text(">T001.1\nGATGCGAGAT\n", encoding="utf-8")
    assert read_itsx(prefix, sequences)["T001.1"][1] == "inconsistent_profile_outputs"
    full.write_text(">T001.1\nGATGCGAGAC\n", encoding="utf-8")
    prefix.with_suffix(".positions.txt").write_text(position.replace("SSU: 1-2", "SSU: Not found"), encoding="utf-8")
    assert read_itsx(prefix, sequences)["T001.1"][1] == "inconsistent_profile_outputs"


def test_reconcile_holds_disagreement_and_keeps_explicit_partial():
    annotated = Interval(3, 20, 1, "annotated_components", "")
    profile = Interval(3, 20, 1, "itsx_profile", "")
    offset = Interval(4, 20, 1, "itsx_profile", "")
    assert reconcile_methods(annotated, profile, "", "complete") == (annotated, "", "agreement")
    assert reconcile_methods(annotated, offset, "", "complete") == (
        None, "extraction_methods_disagree", "boundary_or_strand_disagreement")
    assert reconcile_methods(None, profile, "partial_its", "complete")[1] == "partial_its"
    assert reconcile_methods(None, profile, "unresolved_boundaries", "complete")[0] == profile
    assert reconcile_methods(annotated, None, "", "possible_chimera")[0] is None


def test_complete_its2_with_partial_full_marker_and_reverse_orientation(tmp_path):
    prefix = tmp_path / "run"
    accession = "T001.1"
    raw = str(reverse_complement("GCGAGACCA"))
    position = "T001.1\t9 bp.\tSSU: Not found\tITS1: Not found\t5.8S: 1-3\tITS2: 4-6\tLSU: 7-9\t\n"
    write_fixture(prefix, {}, position, 1)
    prefix.with_suffix(".5_8S.fasta").write_text(">T001.1\nGCG\n", encoding="utf-8")
    prefix.with_suffix(".ITS2.fasta").write_text(">T001.1\nAGA\n", encoding="utf-8")
    assert read_itsx(prefix, {accession: raw})[accession][1] == "no_complete_profile"
    interval, status, _ = read_itsx(prefix, {accession: raw}, "its2")[accession]
    assert status == "complete" and (interval.start, interval.end, interval.strand) == (3, 6, -1)
    assert interval.extract(raw) == "AGA"
    prefix.with_suffix(".positions.txt").write_text(position.replace("LSU: 7-9", "LSU: Not found"),
                                                   encoding="utf-8")
    assert read_itsx(prefix, {accession: raw}, "its2")[accession][1] == "inconsistent_profile_outputs"


def test_supported_flank_standardization_and_unresolved_disagreements():
    # Validated ITSx interval with 40 bp SSU flank [0:40) and 40 bp LSU flank [640:680).
    profile = Interval(40, 640, 1, "itsx_profile", "validated", flank_start=0, flank_end=680)
    # 2 bp LSU overhang on the same strand is standardized to validated ITSx coordinates.
    lsu_shift = Interval(40, 642, 1, "exact_annotated_anchor", "anchor")
    selected, reason, cmp_label, detail = reconcile_boundary_decision(lsu_shift, profile, "", "complete")
    assert selected == profile and reason == "" and cmp_label == "standardized_to_itsx_flank"
    assert "3' LSU flank" in detail

    # Reverse-strand 3 bp 5' SSU overhang is also resolved with correct biological flank naming.
    rev_profile = Interval(40, 640, -1, "itsx_profile", "validated", flank_start=0, flank_end=680)
    rev_ssu_shift = Interval(40, 643, -1, "annotated_components", "ann")
    selected, reason, cmp_label, detail = reconcile_boundary_decision(rev_ssu_shift, rev_profile, "", "complete")
    assert selected == rev_profile and reason == "" and cmp_label == "standardized_to_itsx_flank"
    assert "5' SSU flank" in detail

    # Opposite strand stays held for review.
    opposite = Interval(40, 642, -1, "annotated_components", "ann")
    assert reconcile_boundary_decision(opposite, profile, "", "complete")[:3] == (
        None, "extraction_methods_disagree", "boundary_or_strand_disagreement")

    # Annotation shorter than ITSx (potential missing ITS bases) stays held for review.
    shorter = Interval(42, 640, 1, "annotated_components", "ann")
    assert reconcile_boundary_decision(shorter, profile, "", "complete")[:3] == (
        None, "extraction_methods_disagree", "boundary_or_strand_disagreement")

    # Large overhang into LSU (e.g., 25 bp) exceeds a local junction shift and stays held.
    huge_overhang = Interval(40, 665, 1, "annotated_components", "ann")
    assert reconcile_boundary_decision(huge_overhang, profile, "", "complete")[:3] == (
        None, "extraction_methods_disagree", "boundary_or_strand_disagreement")

    # Missing validated flank bounds on profile prevents standardization.
    no_flanks = Interval(40, 640, 1, "itsx_profile", "no flanks")
    assert reconcile_boundary_decision(lsu_shift, no_flanks, "", "complete")[:3] == (
        None, "extraction_methods_disagree", "boundary_or_strand_disagreement")
