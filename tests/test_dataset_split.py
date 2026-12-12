"""Synthetic independent groups exercise the dataset success and failure paths."""

import csv

import pytest
from Bio import SeqIO
from Bio.Seq import reverse_complement

from src.data import dataset_split as split
from src.data import preprocessing as qc
from src.data.download_sequences import CollectionError, sequence_hash


def synthetic_candidate(number, species, method="annotated_components", specimen=None):
    accession = f"TEST{number:06d}.1"
    bases = "".join("ACGT"[int(bit)] for bit in f"{number:08b}")
    sequence = f"AAA{bases}GGG"
    row = dict(accession=accession, sequence_id=f"ncbi_{accession}", requested_species=species, category="edible",
               source="ncbi", voucher_id=f"TEST:{number}", raw_sequence_sha256=sequence_hash(sequence),
               source_url="https://example.test/synthetic", retrieved_at="2026-12-12")
    return qc.Candidate(row, qc.Interval(0, len(sequence), 1, method, "Synthetic annotation"),
                        sequence, its_hash=sequence_hash(sequence), specimen_keys={specimen or accession})


def test_balanced_deterministic_split_and_shared_output(tmp_path):
    species = {"Agaricus bisporus", "Lentinula edodes"}
    candidates = [synthetic_candidate(n, name) for i, name in enumerate(sorted(species))
                  for n in range(1 + 30 * i, 17 + 30 * i)]
    first = candidates[0]
    copy = synthetic_candidate(90, first.species, "exact_annotated_anchor")
    copy.sequence = first.sequence
    copy.its_hash = first.its_hash
    candidates.append(copy)
    qc.group_candidates(candidates)
    output = split.split_dataset(candidates, species)
    assert output == split.split_dataset(candidates[::-1], species)
    assert [len(items) for items in output.values()] == [20, 6, 6]
    assert copy not in [item for items in output.values() for item in items]
    summary = split.write_dataset(output, species, tmp_path / "processed", tmp_path / "tables")
    assert len(summary) == 6
    with (tmp_path / "processed" / "metadata.csv").open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        assert tuple(reader.fieldnames) == split.METADATA_FIELDS
        metadata = {row["sequence_id"]: row for row in reader}
    seen = set()
    for partition, items in output.items():
        fasta = {record.id: str(record.seq) for record in
                 SeqIO.parse(tmp_path / "processed" / f"{partition}.fasta", "fasta")}
        assert len(fasta) == len(items) and seen.isdisjoint(fasta)
        for identifier, sequence in fasta.items():
            assert metadata[identifier]["split"] == partition
            assert metadata[identifier]["region"] == "ITS_full"
            assert int(metadata[identifier]["length_bp"]) == len(sequence)
        seen.update(fasta)
    assert seen == metadata.keys()


def test_group_minimum_blocks_dataset_and_missing_species(tmp_path):
    species = "Pleurotus ostreatus"
    candidates = [synthetic_candidate(n, species, specimen="shared") for n in range(1, 17)]
    qc.group_candidates(candidates)
    with pytest.raises(CollectionError, match="Pleurotus ostreatus 1/15"):
        split.split_dataset(candidates, {species})
    with pytest.raises(CollectionError, match="Lentinula edodes 0/15"):
        split.split_dataset(candidates, {species, "Lentinula edodes"})
    assert not list(tmp_path.iterdir())


def test_markers_group_differently_and_mixed_benchmark_is_blocked():
    species = "Agaricus bisporus"
    a, b = (synthetic_candidate(n, species) for n in (1, 2))
    qc.group_candidates([a, b])
    assert len(split.analysis_units([a, b])[species]) == 2
    a.marker = "its2"
    with pytest.raises(CollectionError, match="cannot mix"):
        split.analysis_units([a, b])
    # Two distinct full barcodes may share the shorter ITS2 segment.
    a.sequence = b.sequence = "ACCGT"
    a.its_hash = b.its_hash = sequence_hash(a.sequence)
    b.marker = "its2"
    qc.group_candidates([a, b])
    assert len(split.analysis_units([a, b])[species]) == 1
    b.row["requested_species"] = "Agaricus xanthodermus"
    qc.group_candidates([a, b])
    assert a.status == b.status == "review"


@pytest.mark.parametrize("duplicate, reason", [
    ("accession", "Duplicate sequence ID or accession"),
    ("sequence", "ITS leaks"),
    ("group", "group leaks"),
    ("specimen", "specimen leaks"),
])
def test_leakage_validation(duplicate, reason):
    species = "Agaricus bisporus"
    a, b, c = (synthetic_candidate(n, species) for n in (1, 2, 3))
    qc.group_candidates([a, b, c])
    if duplicate == "accession":
        b.row["accession"] = a.accession
    elif duplicate == "sequence":
        b.sequence = str(reverse_complement(a.sequence))
    elif duplicate == "group":
        b.leakage_group = a.leakage_group
    else:
        b.specimen_keys = a.specimen_keys
    with pytest.raises(CollectionError, match=reason):
        split.validate_partitions(dict(reference=[a], validation=[b], test=[c]), {species})


def test_specimen_units_collapses_same_specimen_and_keeps_shared_haplotypes():
    species = "Amanita phalloides"
    a = synthetic_candidate(1, species, method="itsx_profile", specimen="voucher:1")
    b = synthetic_candidate(2, species, method="itsx_profile", specimen="voucher:2")
    b.sequence = a.sequence
    b.its_hash = a.its_hash
    a_repeat = synthetic_candidate(3, species, method="itsx_profile", specimen="voucher:1")
    a_repeat.sequence = a.sequence
    a_repeat.its_hash = a.its_hash
    uncertain = synthetic_candidate(4, species, method="itsx_profile")
    uncertain.specimen_keys = set()
    uncertain.flag("review", "specimen_provenance_unresolved")

    qc.group_candidates([a, b, a_repeat, uncertain])
    units = split.specimen_units([a, b, a_repeat, uncertain])[species]
    assert [item.accession for item in units] == [a.accession, b.accession]


def test_loso_and_loho_exclusions_species_representation_and_determinism():
    # Species 1: 3 verified specimens; s1 and s2 share a haplotype (s1 also has a repeat record with a 2nd copy),
    # s3 has a distinct haplotype.
    s1 = synthetic_candidate(1, "Agaricus bisporus", method="itsx_profile", specimen="cbs:1")
    s1_dup = synthetic_candidate(2, "Agaricus bisporus", method="itsx_profile", specimen="cbs:1")
    s2 = synthetic_candidate(3, "Agaricus bisporus", method="itsx_profile", specimen="cbs:2")
    s2.sequence = s1.sequence
    s2.its_hash = s1.its_hash
    s3 = synthetic_candidate(4, "Agaricus bisporus", method="itsx_profile", specimen="cbs:3")

    # Species 2: 2 verified specimens sharing ONE haplotype (eligible for LOSO, ineligible for LOHO).
    p1 = synthetic_candidate(5, "Amanita phalloides", method="annotated_components", specimen="gdgm:1")
    p2 = synthetic_candidate(6, "Amanita phalloides", method="itsx_profile", specimen="inat:2")
    # Simulate boundary-standardized equivalence via alternative_its_hashes.
    p2.alternative_its_hashes.add(p1.its_hash)

    # Species 3: 1 verified specimen only (ineligible for BOTH LOSO and LOHO).
    m1 = synthetic_candidate(7, "Amanita muscaria", method="itsx_profile", specimen="bjtc:1")

    candidates = [s1, s1_dup, s2, s3, p1, p2, m1]
    qc.group_candidates(candidates)

    loso = split.build_loso_folds(candidates)
    loho = split.build_loho_folds(candidates)

    # Deterministic regardless of candidate ordering.
    reversed_candidates = list(reversed(candidates))
    qc.group_candidates(reversed_candidates)
    assert loso == split.build_loso_folds(reversed_candidates)
    assert loho == split.build_loho_folds(reversed_candidates)

    loso_by_acc = {row["query_accession"]: row for row in loso}
    loho_by_acc = {row["query_accession"]: row for row in loho}

    # LOSO: s1 excludes BOTH s1 and s1_dup, retains s2 (same barcode -> known_barcode) and s3.
    assert loso_by_acc[s1.accession]["eligible"] == "true"
    assert loso_by_acc[s1.accession]["barcode_status"] == "known_barcode"
    assert loso_by_acc[s1.accession]["excluded_accessions"] == f"{s1.accession}|{s1_dup.accession}"
    assert s1.row["sequence_id"] not in loso_by_acc[s1.accession]["reference_sequence_ids"].split("|")
    assert s2.row["sequence_id"] in loso_by_acc[s1.accession]["reference_sequence_ids"].split("|")
    assert loso_by_acc[s3.accession]["barcode_status"] == "unseen_barcode"

    # LOSO: p1 and p2 are different specimens so both are LOSO-eligible (known_barcode).
    assert loso_by_acc[p1.accession]["eligible"] == loso_by_acc[p2.accession]["eligible"] == "true"
    assert loso_by_acc[p1.accession]["barcode_status"] == "known_barcode"

    # LOSO: single-specimen species m1 has zero remaining same-species references -> ineligible.
    assert loso_by_acc[m1.accession]["eligible"] == "false"
    assert loso_by_acc[m1.accession]["ineligible_reason"] == "no_same_species_reference_after_specimen_exclusion"
    assert loso_by_acc[m1.accession]["reference_sequence_ids"] == ""

    # LOHO: s1 excludes s1, s1_dup AND s2 (same haplotype), leaving only s3 for Agaricus bisporus.
    assert loho_by_acc[s1.accession]["eligible"] == "true"
    assert loho_by_acc[s1.accession]["same_species_reference_count"] == "1"
    s1_loho_refs = loho_by_acc[s1.accession]["reference_sequence_ids"].split("|")
    assert s2.row["sequence_id"] not in s1_loho_refs and s3.row["sequence_id"] in s1_loho_refs

    # LOHO: p1 and p2 share one biological haplotype via boundary-standardized equivalence -> ineligible for LOHO.
    assert loho_by_acc[p1.accession]["eligible"] == loho_by_acc[p2.accession]["eligible"] == "false"
    assert loho_by_acc[p1.accession]["ineligible_reason"] == "insufficient_haplotype_diversity"

    # LOHO: single-specimen m1 is also ineligible.
    assert loho_by_acc[m1.accession]["eligible"] == "false"

    # Summary table reflects exact feasibility without fabricating unsupported scenarios.
    summary = {row["species"]: row for row in split.summarize_evaluation_feasibility(candidates)}
    assert summary["Agaricus bisporus"]["loso_feasible"] == "yes"
    assert summary["Agaricus bisporus"]["loho_feasible"] == "yes"
    assert summary["Amanita phalloides"]["loso_feasible"] == "yes"
    assert summary["Amanita phalloides"]["loho_feasible"] == "no"
    assert summary["Amanita muscaria"]["loso_feasible"] == "no"
    assert summary["Amanita muscaria"]["loho_feasible"] == "no"


def test_inactive_historical_species_excluded_from_active_evaluation_pool():
    c1 = synthetic_candidate(1, "Chlorophyllum molybdites", method="itsx_profile", specimen="hkas:45051")
    c2 = synthetic_candidate(2, "Chlorophyllum molybdites", method="itsx_profile", specimen="hkas:101322")
    retired = synthetic_candidate(3, "Amanita muscaria", method="itsx_profile", specimen="bjtc:l491")
    retired.benchmark_scope = "historical_inactive"

    candidates = [c1, c2, retired]
    qc.group_candidates(candidates)
    units = split.specimen_units(candidates)
    assert list(units) == ["Chlorophyllum molybdites"]
    loso = split.build_loso_folds(candidates)
    assert [row["species"] for row in loso] == ["Chlorophyllum molybdites", "Chlorophyllum molybdites"]
    assert all(retired.row["sequence_id"] not in row["reference_sequence_ids"] for row in loso)
