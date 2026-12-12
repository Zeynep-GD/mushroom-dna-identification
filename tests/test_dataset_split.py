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
