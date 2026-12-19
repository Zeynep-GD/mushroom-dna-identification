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


def test_publication_exclusion_matches_version_and_preserves_group(tmp_path):
    ledger = tmp_path / "reference_exclusions.csv"
    ledger.write_text(
        "accession,species,reason\nTEST000001.1,Agaricus bisporus,publication_review\n",
        encoding="utf-8",
    )
    excluded = qc.Candidate({"accession": "TEST000001.1", "requested_species": "Agaricus bisporus"})
    different_version = qc.Candidate(
        {"accession": "TEST000001.2", "requested_species": "Agaricus bisporus"}
    )
    excluded.sequence = "ACTGGTT"
    excluded.haplotype_group = "hap_fixture"
    qc.apply_reference_exclusions([excluded, different_version], ledger)
    assert (excluded.status, excluded.reasons) == ("rejected", ["publication_review"])
    assert (excluded.sequence, excluded.haplotype_group) == ("ACTGGTT", "hap_fixture")
    assert different_version.status == "accepted"
    with pytest.raises(qc.CollectionError, match="Invalid or repeated"):
        qc.apply_reference_exclusions([different_version], ledger)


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
    assert qc.specimen_keys({"voucher_id": "Z. W. Ge 3146", "reference": "Multi-gene phylogeny of Chlorophyllum"}) == {
        "study:multi-gene phylogeny of chlorophyllum:z.w.ge3146"
    }
    assert qc.specimen_keys({"voucher_id": "Z. W. Ge 3146", "reference": "Direct Submission"}) == set()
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


def test_specimen_and_haplotype_separation_and_conflicts():
    def candidate(acc, species, seq, keys):
        return qc.Candidate({"accession": acc, "requested_species": species, "raw_sequence_sha256": acc},
                            sequence=seq, its_hash=p03.sequence_hash(seq), specimen_keys=keys)

    # Two independent verified specimens sharing an identical ITS sequence keep separate specimen groups
    # while receiving the same haplotype identifier.
    sp1 = candidate("SP01.1", "Amanita phalloides", "AACCTGG", {"voucher:1"})
    sp2 = candidate("SP02.1", "Amanita phalloides", str(reverse_complement("AACCTGG")), {"voucher:2"})
    # Repeated record from specimen 1 shares specimen_group with sp1.
    sp1_dup = candidate("SP03.1", "Amanita phalloides", "AACCTGG", {"voucher:1"})
    # Record with no specimen identifier stays uncertain with empty specimen_group.
    uncertain = candidate("UN01.1", "Amanita phalloides", "TTCCGGA", set())

    qc.group_candidates([sp1, sp2, sp1_dup, uncertain])
    assert sp1.specimen_independence == sp2.specimen_independence == sp1_dup.specimen_independence == "verified"
    assert uncertain.specimen_independence == "uncertain" and uncertain.specimen_group == ""
    assert sp1.specimen_group == sp1_dup.specimen_group != sp2.specimen_group
    assert sp1.haplotype_group == sp2.haplotype_group == sp1_dup.haplotype_group != uncertain.haplotype_group
    assert sp1.haplotype_group.startswith("hap_")
    assert all(item.status == "accepted" for item in [sp1, sp2, sp1_dup, uncertain])

    # Conflicting species sharing an identical ITS sequence are held for review.
    conflict_hap = candidate("CF01.1", "Agaricus xanthodermus", "AACCTGG", {"voucher:9"})
    qc.group_candidates([sp1, sp2, conflict_hap])
    assert all(item.status == "review" and "conflicting_labels_in_haplotype_group" in item.reasons
               for item in [sp1, sp2, conflict_hap])

    # Conflicting species sharing a verified specimen identifier are held for review.
    s_a = candidate("SA01.1", "Agaricus bisporus", "GGGAAAC", {"cbs:999"})
    s_b = candidate("SB01.1", "Agaricus xanthodermus", "CCCTTTG", {"cbs:999"})
    qc.group_candidates([s_a, s_b])
    assert s_a.status == s_b.status == "review"
    assert "conflicting_labels_in_specimen_group" in s_a.reasons


def test_qc_reference_overlap_distinguishes_roles_and_same_specimen(tmp_path):
    source = tmp_path / "panel.csv"
    fields = qc.QC_REFERENCE_FIELDS
    common = "fixture-hash-qc"
    tuning_hash = "fixture-hash-tune"
    qc_row = dict.fromkeys(fields, "")
    qc_row.update(accession="REF.1", original_accession="EQUIV.1", voucher="LAPAG387",
                  role="qc_only", normalized_its_sha256=common)
    tune_row = dict.fromkeys(fields, "")
    tune_row.update(accession="TUNE.1", role="parameter_tuning", normalized_its_sha256=tuning_hash)
    p03.write_table(source, fields, [qc_row, tune_row])

    candidates = [
        # Independent specimen matching a qc_only barcode -> recorded as warning, NOT excluded.
        qc.Candidate({"accession": "LOCAL.1", "requested_species": "Agaricus xanthodermus",
                      "raw_sequence_sha256": "raw1"}, its_hash=common, specimen_keys={"nsk:1"},
                     specimen_group="LOCAL.1", specimen_independence="verified", leakage_group="linked"),
        # Same-specimen alias via original_accession -> held.
        qc.Candidate({"accession": "EQUIV.2", "requested_species": "Agaricus xanthodermus",
                      "raw_sequence_sha256": "raw2"}, specimen_keys={"other:2"},
                     specimen_group="EQUIV.2", specimen_independence="verified", leakage_group="eq"),
        # Same-specimen alias via voucher match -> held (and propagates to specimen peer).
        qc.Candidate({"accession": "VOUCH.1", "requested_species": "Agaricus xanthodermus",
                      "raw_sequence_sha256": "raw3"}, specimen_keys={"lapag:387"},
                     specimen_group="VOUCH.1", specimen_independence="verified", leakage_group="v1"),
        qc.Candidate({"accession": "VOUCH.2", "requested_species": "Agaricus xanthodermus",
                      "raw_sequence_sha256": "raw4"}, specimen_keys={"lapag:387"},
                     specimen_group="VOUCH.1", specimen_independence="verified", leakage_group="v1"),
        # Parameter-tuning reference overlap -> held across its linked leakage group.
        qc.Candidate({"accession": "TUNED.1", "requested_species": "Agaricus bisporus",
                      "raw_sequence_sha256": "raw5"}, its_hash=tuning_hash, specimen_keys={"cbs:1"},
                     specimen_group="TUNED.1", specimen_independence="verified", leakage_group="tune-grp"),
        qc.Candidate({"accession": "TUNED.2", "requested_species": "Agaricus bisporus",
                      "raw_sequence_sha256": "raw6"}, specimen_keys={"cbs:2"},
                     specimen_group="TUNED.2", specimen_independence="verified", leakage_group="tune-grp"),
        # Unrelated specimen -> accepted with no reference tags.
        qc.Candidate({"accession": "CLEAN.1", "requested_species": "Agaricus bisporus",
                      "raw_sequence_sha256": "raw7"}, specimen_keys={"cbs:3"},
                     specimen_group="CLEAN.1", specimen_independence="verified", leakage_group="clean"),
    ]
    qc.hold_qc_reference_overlaps(candidates, source)
    assert [item.status for item in candidates] == [
        "accepted", "review", "review", "review", "review", "review", "accepted"
    ]
    assert candidates[0].qc_reference_match_type == "qc_only_barcode_match"
    assert "qc_only_barcode_match" in candidates[0].warnings
    assert candidates[0].qc_reference_accessions == ("REF.1",)
    assert candidates[1].qc_reference_match_type == "same_specimen_alias"
    assert "external_qc_same_specimen_overlap" in candidates[1].reasons
    assert candidates[2].qc_reference_match_type == candidates[3].qc_reference_match_type == "same_specimen_alias"
    assert candidates[4].qc_reference_match_type == candidates[5].qc_reference_match_type == "parameter_tuning_overlap"
    assert "parameter_tuning_reference_overlap" in candidates[5].reasons
    assert candidates[6].qc_reference_accessions == ()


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


def test_historical_archive_validates_after_species_replacement(tmp_path: Path, monkeypatch):
    retired = "Amanita muscaria"
    replacement = "Chlorophyllum molybdites"
    monkeypatch.setattr(qc, "APPROVED_CATEGORIES", {retired: "poisonous"})
    monkeypatch.setattr(qc, "ARCHIVE_SIZE_PER_SPECIES", 1)
    # Active catalog already replaced Amanita muscaria with Chlorophyllum molybdites.
    p03.write_table(tmp_path / "species.csv", p03.SPECIES_FIELDS, [
        dict(species=replacement, category="poisonous",
             taxonomy_source_url="https://www.ncbi.nlm.nih.gov/taxonomy/34430",
             category_source_url="https://pubmed.ncbi.nlm.nih.gov/1406900/"),
    ])
    record = synthetic_record()
    record.annotations["organism"] = retired
    raw_dir = tmp_path / "raw" / "ncbi"
    raw_dir.mkdir(parents=True)
    flatfile = io.StringIO()
    SeqIO.write(record, flatfile, "genbank")
    block = flatfile.getvalue()
    (raw_dir / f"{record.id}.gb").write_bytes(block.encode())
    manifest = p03.inspect_record(p03.parse_record(block), block, p03.Species(retired, "poisonous"), "2026-12-12")
    p03.write_table(tmp_path / "raw" / "manifest.csv", p03.MANIFEST_FIELDS, [manifest])
    p03.write_table(tmp_path / "raw" / "unite" / "verification.csv", p03.UNITE_FIELDS, [])
    p03.write_table(tmp_path / "its_taxonomy_evidence.csv", qc.TAXON_EVIDENCE_FIELDS, [])
    plans = {f"approved|{retired}|1|False": {"accessions": [record.id]}}
    item, = qc.audit_archive(tmp_path, plans)
    assert item.species == retired and item.benchmark_scope == "historical_inactive"


def test_resolved_sh_conflict_preserves_unite_traceability_and_lifts_propagation():
    base_row = {
        "accession": "TEST000010.1", "requested_species": "Agaricus xanthodermus",
        "reported_species": "Agaricus xanthodermus", "source_url": "https://example.test/record",
        "raw_sequence_sha256": "raw10",
        **dict.fromkeys(("voucher_id", "isolate_id", "strain_id", "culture_collection",
                         "collection_location", "reference"), ""),
    }
    unite_conflict = {"species_hypothesis": "SH1082540.10FU", "sh_taxon_label": "Agaricus karstomyces",
                      "source_url": "https://unite.ut.ee/bl_forw_sh.php?sh_name=SH1082540.10FU"}
    # Generic "supported" must NOT silently override a conflicting UNITE SH label.
    generic = dict(decision="supported", reason="Generic support", evidence_url="https://example.test/study")
    assert qc.taxonomy_decision(base_row, generic, unite_conflict)["decision"] == "hold"

    # Explicit "resolved_sh_conflict" resolves the hold while preserving original SH metadata.
    resolved = dict(decision="resolved_sh_conflict", reason="Matches published LAPAG387 voucher.",
                    evidence_url="https://www.nature.com/articles/s41598-021-92261-5")
    tax = qc.taxonomy_decision(base_row, resolved, unite_conflict)
    assert tax["decision"] == "resolved_sh_conflict"
    assert tax["unite_sh"] == "SH1082540.10FU"
    assert tax["unite_label"] == "Agaricus karstomyces"

    # A resolved record does NOT propagate exact_match_to_taxonomy_hold to independent peers,
    # whereas an unresolved hold with a conflicting SH still does.
    seq = "AACCGGTT"
    c_resolved = qc.Candidate(base_row, sequence=seq, its_hash=p03.sequence_hash(seq),
                              specimen_keys={"hay:1"}, taxonomy=tax)
    peer_row = dict(base_row, accession="TEST000011.1", raw_sequence_sha256="raw11")
    c_peer = qc.Candidate(peer_row, sequence=seq, its_hash=p03.sequence_hash(seq),
                          specimen_keys={"nsk:2"},
                          taxonomy=qc.taxonomy_decision(peer_row, {}, {}))
    qc.group_candidates([c_resolved, c_peer])
    assert c_resolved.status == "accepted" and c_peer.status == "accepted"
    assert "exact_match_to_taxonomy_hold" not in c_peer.reasons

    unresolved_row = dict(base_row, accession="TEST000012.1", raw_sequence_sha256="raw12")
    unresolved_tax = qc.taxonomy_decision(unresolved_row, {}, unite_conflict)
    c_held = qc.Candidate(unresolved_row, sequence="TTGGCCAA", its_hash=p03.sequence_hash("TTGGCCAA"),
                          specimen_keys={"dbg:3"}, taxonomy=unresolved_tax)
    c_held.flag("review", "taxonomy_hold")
    peer_held_row = dict(base_row, accession="TEST000013.1", raw_sequence_sha256="raw13")
    c_held_peer = qc.Candidate(peer_held_row, sequence="TTGGCCAA", its_hash=p03.sequence_hash("TTGGCCAA"),
                               specimen_keys={"other:4"},
                               taxonomy=qc.taxonomy_decision(peer_held_row, {}, {}))
    qc.group_candidates([c_held, c_held_peer])
    assert c_held_peer.status == "review" and "exact_match_to_taxonomy_hold" in c_held_peer.reasons
