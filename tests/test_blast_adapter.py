"""Tests for the local BLAST+ adapter (P14).

Tests that start BLAST+ are skipped when it is not installed.
"""

import random

import pytest

import config
from src.identification import blast_adapter as blast
from src.models import ReferenceRecord

try:
    blast.find_program("blastn")
    blast.find_program("makeblastdb")
    blast.find_program("blastdbcmd")
    BLAST_INSTALLED = True
except blast.BlastError:
    BLAST_INSTALLED = False
needs_blast = pytest.mark.skipif(not BLAST_INSTALLED, reason="NCBI BLAST+ is not installed")


def random_dna(seed, length=300):
    return "".join(random.Random(seed).choices("ACGT", k=length))


def make_hit(species, bit_score, sequence_id="x", identity=99.0, coverage=99.0, evalue=0.0):
    return blast.BlastHit(
        sequence_id, species, "edible", identity, coverage, 99.0, bit_score, evalue, 0, 9, 0, 9
    )


def test_missing_program_gives_installation_help(monkeypatch, tmp_path):
    monkeypatch.setenv("BLAST_BIN", str(tmp_path))
    with pytest.raises(blast.BlastError, match="Install NCBI BLAST"):
        blast.find_program("blastn")


def test_species_are_ranked_by_bit_score_with_fixed_tie_breaks():
    hits = [
        make_hit("A", 100, "a2"),
        make_hit("A", 100, "a1"),
        make_hit("B", 100, "b1", evalue=1e-5),
        make_hit("C", 200, "c1"),
    ]
    assert [h.sequence_id for h in blast.rank_blast_species(hits)] == ["c1", "a1", "b1"]


def test_decision_rules():
    close = [make_hit("A", 200), make_hit("B", 190)]  # lead = 5 % of 200
    assert blast.identify_from_hits(close, 90, 90, 4).predicted_species == "A"
    assert blast.identify_from_hits(close, 90, 90, 5).status == "ambiguous"
    assert blast.identify_from_hits(close, 99.5, 90, 4).status == "unknown"
    assert blast.identify_from_hits([], 0, 0, 0).status == "unknown"


def test_approved_policy_keeps_rank_first_and_relative_margin():
    policy = (config.MIN_IDENTITY_PCT, config.MIN_QUERY_COVERAGE_PCT, config.MIN_MARGIN)
    stronger_but_weak = make_hit("A", 220, "a1", identity=94, coverage=95)
    lower_passing = make_hit("B", 200, "b", identity=98, coverage=90)
    assert blast.identify_from_hits([stronger_but_weak, lower_passing], *policy).status == "unknown"
    best = make_hit("A", 200, "a1", identity=95, coverage=80)
    same_species = make_hit("A", 199.5, "a2")
    assert blast.identify_from_hits([best, same_species, lower_passing], *policy).status == "ambiguous"
    assert blast.identify_from_hits([best, same_species, make_hit("B", 198)], *policy).status == "ambiguous"
    assert blast.identify_from_hits([best, same_species, make_hit("B", 197)], *policy).predicted_species == "A"


@needs_blast
def test_search_reports_coordinates_identity_and_coverage(tmp_path):
    folder = tmp_path / "folder with space"
    folder.mkdir()
    target, other = random_dna(1), random_dna(2)
    references = [
        ReferenceRecord("id_1.1", "Species A", "edible", target),
        ReferenceRecord("id_2.1", "Species B", "poisonous", other),
    ]
    database = blast.build_database(references, folder)
    fragment = target[100:200]
    changed = fragment[:50] + ("A" if fragment[50] != "A" else "C") + fragment[51:]
    queries = {"exact": fragment, "changed": changed, "none": "AC" * 20}
    results = blast.search_database(queries, database)

    exact = blast.rank_blast_species(results["exact"])[0]
    assert (exact.sequence_id, exact.species) == ("id_1.1", "Species A")
    assert (exact.query_start, exact.query_end) == (0, 100)
    assert (exact.reference_start, exact.reference_end) == (100, 200)
    assert (exact.identity_pct, exact.query_coverage_pct) == (100, 100)
    assert exact.reference_coverage_pct == pytest.approx(100 / 3)
    assert blast.rank_blast_species(results["changed"])[0].identity_pct == pytest.approx(99)
    assert blast.identify_from_hits(results["none"], 80, 80, 0).status == "unknown"


@needs_blast
def test_database_contains_only_the_given_references(tmp_path):
    query = random_dna(3)
    database = blast.build_database(
        [ReferenceRecord("other", "Species B", "edible", random_dna(4))], tmp_path
    )
    hits = blast.search_database({"q": query}, database)["q"]
    assert blast.stored_identifiers(tmp_path) == ["other"]
    assert all(hit.sequence_id == "other" for hit in hits)


def test_unusable_references_are_rejected(tmp_path):
    record = ReferenceRecord("a", "Species A", "edible", "ACGT")
    spaced = ReferenceRecord("a b", "Species A", "edible", "ACGT")
    for references in ([], [record, record], [spaced]):
        with pytest.raises(ValueError):
            blast.build_database(references, tmp_path)


@needs_blast
def test_failed_command_is_reported(tmp_path):
    missing = blast.BlastDatabase(tmp_path, {}, 0.0)
    with pytest.raises(blast.BlastError, match="blastn failed"):
        blast.search_database({"q": "ACGTACGTACGT"}, missing)
