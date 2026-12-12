"""Synthetic GenBank and candidate fixtures for the offline P04 workflow."""

import io
from pathlib import Path

import pytest
from Bio import SeqIO
from Bio.Seq import Seq, reverse_complement
from Bio.SeqFeature import BeforePosition, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from src.data import download_sequences as p03
from src.data import preprocessing as qc


def synthetic_record(reverse=False):
    sequence = "GAACTGGTTCAG"
    record = SeqRecord(Seq(reverse_complement(sequence) if reverse else sequence),
                       id="TEST000001.1", name="Fixture", description="Synthetic, only for software testing")
    record.annotations.update(molecule_type="DNA", organism="Agaricus bisporus")
    for start, end, product in [(2, 4, "Internal transcribed spacer I"), (4, 7, "5.8 S rRNA"), (7, 9, "ITS-2")]:
        location = (SimpleLocation(len(sequence) - end, len(sequence) - start, -1) if reverse
                    else SimpleLocation(start, end, 1))
        record.features.append(SeqFeature(location, type="misc_RNA", qualifiers={"product": [product]}))
    return record


@pytest.mark.parametrize("reverse, expected_bounds", [(False, (2, 9, 1)), (True, (3, 10, -1))])
def test_component_extraction_and_orientation(reverse, expected_bounds):
    record = synthetic_record(reverse)
    interval, reason = qc.single_interval(record)
    assert not reason
    assert (interval.start, interval.end, interval.strand) == expected_bounds
    assert interval.extract(str(record.seq)) == "ACTGGTT"


def test_fuzzy_overlapping_and_insufficient_annotations():
    record = synthetic_record()
    assert qc.single_interval(record, partial=True) == (None, "partial_its")
    record.features[0].location = SimpleLocation(BeforePosition(2), 4, 1)
    assert qc.single_interval(record) == (None, "partial_its")
    record.features[0].location = SimpleLocation(2, 5, 1)
    assert qc.single_interval(record) == (None, "inconsistent_features")
    record.features.pop()
    assert qc.single_interval(record) == (None, "unresolved_boundaries")


def test_its2_specific_annotation_keeps_only_its2_partiality():
    record = synthetic_record()
    record.description = "internal transcribed spacer 1, partial sequence; 5.8S rRNA and ITS2, complete sequence; 28S rRNA, partial sequence"
    span, reason = qc.annotated_its2(record)
    assert not reason and span.extract(str(record.seq)) == "TT"
    record.description = "ITS2, partial sequence; 28S rRNA, partial sequence"
    assert qc.annotated_its2(record) == (None, "partial_its2")
    assert qc.reconcile_methods(None, span, "partial_its2", "complete")[0] is None


def test_explicit_cassette_requires_bounded_marker_without_flanks():
    record = synthetic_record()
    feature = SeqFeature(SimpleLocation(2, 9, 1), type="misc_RNA",
                         qualifiers={"note": ["complete ITS_I, 5,8S and ITS_II"]})
    record.features = [feature]
    interval, reason = qc.single_interval(record)
    assert not reason and interval.method == "explicit_its_cassette"
    feature.qualifiers["note"][0] = "incomplete ITS_I, 5,8S and ITS_II"
    assert qc.single_interval(record) == (None, "unresolved_boundaries")
    feature.qualifiers["note"][0] = "complete ITS_I, 5,8S and ITS_II"
    feature.qualifiers["note"][0] += " with 18S and 28S"
    assert qc.single_interval(record) == (None, "unresolved_boundaries")


def test_precise_internal_flank_edges_and_anchor():
    record = synthetic_record()
    aggregate = SeqFeature(SimpleLocation(0, 11, 1), type="misc_RNA",
                           qualifiers={"note": ["SSU, ITS1, 5.8S rRNA, ITS2 and LSU"]})
    record.features = [record.features[1], aggregate,
                       SeqFeature(SimpleLocation(BeforePosition(0), 2, 1), type="rRNA",
                                  qualifiers={"product": ["18S ribosomal RNA"]}),
                       SeqFeature(SimpleLocation(9, 11, 1), type="rRNA", qualifiers={"product": ["28S rRNA"]})]
    interval, _ = qc.single_interval(record)
    assert (interval.start, interval.end, interval.method) == (2, 9, "annotated_flank_edges")
    record.features = [aggregate]
    anchors = {"TEST000010.1": "ACTGGTT", "TEST000011.1": "ACTGGTT"}
    assert qc.exact_anchor_interval(record, anchors).extract(str(record.seq)) == "ACTGGTT"
    record.seq = Seq("ACTGGTTGACTGGTT")
    record.features[0].location = SimpleLocation(0, len(record), 1)
    assert qc.exact_anchor_interval(record, anchors) is None
    record.seq = Seq(reverse_complement("GAACTGGTTCA"))
    record.features[0].location = SimpleLocation(0, len(record), -1)
    assert qc.exact_anchor_interval(record, anchors).strand == -1


def test_alphabet_and_explicit_review_holds():
    assert qc.normalize(" ac\ntG ") == "ACTG"
    assert qc.measure_quality("ACGT") == (0, [])
    assert qc.measure_quality("ACYZ") == (0.25, ["invalid_its_characters", "ambiguous_its_bases"])
    assert qc.measure_quality("") == (None, ["empty_its"])
    assert qc.specimen_keys({"isolate_id": "isolate 1"}) == set()
    assert qc.specimen_keys({"voucher_id": "AD"}) == set()
    assert qc.specimen_keys({"culture_collection": "CBS:123.4", "strain_id": "CBS 123.4"}) == {"cbs:1234"}
    held = {"accession": "TEST000001.1", "requested_species": "Amanita muscaria",
            "reported_species": "Amanita muscaria", "source_url": "https://example.test/record",
            **dict.fromkeys(("voucher_id", "isolate_id", "strain_id", "culture_collection",
                             "collection_location", "reference"), "")}
    assert qc.taxonomy_decision(held, {}, {})["decision"] == "hold"
    supported = dict(decision="supported", reason="Synthetic decision", evidence_url="https://example.test/study")
    assert qc.taxonomy_decision(held, supported, {})["decision"] == "supported"
    assert qc.taxonomy_decision(held, supported, {"sh_taxon_label": "Amanita regalis"})["decision"] == "hold"


def test_transitive_groups_and_cross_species_taxonomy_conflict():
    def candidate(acc, species, seq, keys):
        return qc.Candidate({"accession": acc, "requested_species": species, "raw_sequence_sha256": acc},
                            sequence=seq, its_hash=p03.sequence_hash(seq), specimen_keys=keys)

    a = candidate("A", "Agaricus bisporus", "AACCT", {"voucher:1"})
    b = candidate("B", "Agaricus bisporus", "ACGGT", {"voucher:1"})
    c = candidate("C", "Agaricus bisporus", str(reverse_complement(b.sequence)), set())
    d = candidate("D", "Agaricus xanthodermus", "CAGAC", set())
    qc.group_candidates([a, b, c, d])
    assert a.leakage_group == b.leakage_group == c.leakage_group != d.leakage_group
    assert a.specimen_group == b.specimen_group and c.specimen_group == d.specimen_group == ""
    assert a.status == b.status == c.status == "accepted"
    d.its_hash = c.its_hash
    qc.group_candidates([a, b, c, d])
    assert all(item.status == "review" for item in [a, b, c, d])


def test_qc_only_reference_holds_the_entire_linked_group(tmp_path):
    source = tmp_path / "panel.csv"
    fields = qc.QC_REFERENCE_FIELDS
    row = dict.fromkeys(fields, "")
    common = "fixture-hash"
    row.update(accession="REF.1", original_accession="EQUIV.1", role="qc_only", normalized_its_sha256=common)
    p03.write_table(source, fields, [row])
    candidates = [
        qc.Candidate({"accession": "LOCAL.1", "raw_sequence_sha256": "raw1"}, its_hash=common, leakage_group="linked"),
        qc.Candidate({"accession": "LOCAL.2", "raw_sequence_sha256": "raw2"}, leakage_group="linked"),
        qc.Candidate({"accession": "EQUIV.2", "raw_sequence_sha256": "raw3"}, leakage_group="other-link"),
        qc.Candidate({"accession": "UNLINKED.1", "raw_sequence_sha256": "raw4"}, leakage_group="unlinked"),
    ]
    qc.hold_qc_reference_overlaps(candidates, source)
    assert [item.status for item in candidates] == ["review", "review", "review", "accepted"]
    assert [item.qc_reference_accessions for item in candidates] == [("REF.1",)] * 3 + [()]


def test_archive_integrity_and_read_only_behavior(tmp_path: Path, monkeypatch):
    name = "Agaricus bisporus"
    monkeypatch.setattr(qc, "APPROVED_CATEGORIES", {name: "edible"})
    monkeypatch.setattr(qc, "ARCHIVE_SIZE_PER_SPECIES", 1)
    p03.write_table(tmp_path / "species.csv", p03.SPECIES_FIELDS, [
        dict(species=name, category="edible", taxonomy_source_url="https://example.test/taxon",
             category_source_url="https://example.test/category"),
    ])
    record = synthetic_record()
    raw = tmp_path / "raw"
    records = raw / "ncbi"
    records.mkdir(parents=True)
    filepath = records / f"{record.id}.gb"
    flatfile = io.StringIO()
    SeqIO.write(record, flatfile, "genbank")
    block = flatfile.getvalue()
    filepath.write_bytes(block.encode())
    manifest = p03.inspect_record(p03.parse_record(block), block, p03.Species(name, "edible"), "2026-12-12")
    p03.write_table(raw / "manifest.csv", p03.MANIFEST_FIELDS, [manifest])
    p03.write_table(raw / "unite" / "verification.csv", p03.UNITE_FIELDS, [])
    p03.write_table(tmp_path / "its_taxonomy_evidence.csv", qc.TAXON_EVIDENCE_FIELDS, [])
    plans = {f"approved|{name}|1|False": {"accessions": [record.id]}}
    item, = qc.audit_archive(tmp_path, plans)
    assert item.status == "review" and "specimen_provenance_unresolved" in item.reasons
    assert filepath.read_bytes() == block.encode()
    filepath.write_bytes(block.replace("Synthetic", "Different").encode())
    with pytest.raises(p03.CollectionError, match="file_sha256"):
        qc.read_archive(tmp_path, plans)
    filepath.unlink()
    with pytest.raises(p03.CollectionError, match="raw files differ"):
        qc.read_archive(tmp_path, plans)
