"""Synthetic unit tests and finalized-dataset integration tests for P05 FASTA loading."""

import csv
from collections import Counter
from pathlib import Path

import pytest

import config
from src.data.dataset_split import METADATA_FIELDS
from src.data.download_sequences import SPECIES_FIELDS
from src.data.fasta_reader import (
    DNA_ALPHABET,
    load_reference_metadata,
    load_reference_records,
    normalize_dna_sequence,
    parse_fasta_text,
    read_fasta,
    read_query_fasta,
)
from src.models import ReferenceRecord


def _write_csv(path: Path, fieldnames: tuple[str, ...], rows: list[dict[str, str]]) -> Path:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    return path


def _synthetic_species_csv(tmp_path: Path) -> Path:
    return _write_csv(
        tmp_path / "species.csv",
        SPECIES_FIELDS,
        [
            dict(
                species="Agaricus bisporus",
                category="edible",
                taxonomy_source_url="https://example.test/tax/5341",
                category_source_url="https://example.test/cat/edible",
            ),
            dict(
                species="Amanita phalloides",
                category="poisonous",
                taxonomy_source_url="https://example.test/tax/67723",
                category_source_url="https://example.test/cat/poisonous",
            ),
        ],
    )


def _metadata_row(
    sequence_id: str,
    species: str,
    category: str,
    length_bp: int,
    *,
    region: str = "ITS_full",
    split: str = "reference",
) -> dict[str, str]:
    accession = sequence_id.removeprefix("ncbi_")
    return dict(
        sequence_id=sequence_id,
        accession=accession,
        source="ncbi",
        species=species,
        category=category,
        length_bp=str(length_bp),
        voucher_id="TEST:1",
        region=region,
        source_url="https://example.test/record",
        retrieved_at="2026-12-12",
        split=split,
    )


def test_read_fasta_single_record(tmp_path: Path) -> None:
    fasta = tmp_path / "single.fasta"
    fasta.write_text(">seq_01\nACGTACGT\n", encoding="utf-8")
    assert read_fasta(fasta) == {"seq_01": "ACGTACGT"}


def test_read_fasta_multi_record_multiline_and_normalization(tmp_path: Path) -> None:
    fasta = tmp_path / "multi.fasta"
    fasta.write_text(
        ">seq_b optional description\r\n"
        "acgt\r\n"
        "  TG ca\r\n"
        "\r\n"
        ">seq_a\n"
        "ggcc\n"
        "ttaa\n",
        encoding="utf-8",
    )
    loaded = read_fasta(fasta)
    assert list(loaded.keys()) == ["seq_b", "seq_a"]
    assert loaded == {"seq_b": "ACGTTGCA", "seq_a": "GGCCTTAA"}


def test_read_fasta_missing_empty_and_directory_paths(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError, match="not found"):
        read_fasta(tmp_path / "does_not_exist.fasta")
    with pytest.raises(ValueError, match="not a file"):
        read_fasta(tmp_path)
    empty = tmp_path / "empty.fasta"
    empty.write_text("   \n\t\n", encoding="utf-8")
    with pytest.raises(ValueError, match="empty"):
        read_fasta(empty)


@pytest.mark.parametrize(
    "content, pattern",
    [
        ("ACGTACGT\n", "expected '>' header"),
        ("  >seq1\nACGT\n", "expected '>' header"),
        (">\nACGT\n", "malformed FASTA header"),
        ("> seq1\nACGT\n", "malformed FASTA header"),
        (">seq1\n", "no sequence data"),
        (">seq1\n>seq2\nACGT\n", "no sequence data"),
        (">seq1\nACGT\n>seq1\nTGCA\n", "duplicate sequence identifier"),
        (">seq1\nACGTN\n", "invalid character"),
        (">seq1\nACGT-TGCA\n", "invalid character"),
        (">seq1\nACGTZ\n", "invalid character"),
    ],
)
def test_read_fasta_rejects_malformed_duplicate_and_invalid_inputs(
    tmp_path: Path, content: str, pattern: str
) -> None:
    fasta = tmp_path / "bad.fasta"
    fasta.write_text(content, encoding="utf-8")
    with pytest.raises(ValueError, match=pattern):
        read_fasta(fasta)


def test_user_query_validation_kept_separate_from_strict_reference(tmp_path: Path) -> None:
    query = tmp_path / "query.fasta"
    query.write_text(">user_q1\nacgtnry\n", encoding="utf-8")
    # Strict reference reader rejects IUPAC ambiguity codes without stripping them.
    with pytest.raises(ValueError, match="A/C/G/T"):
        read_fasta(query)
    # Query helper can opt in to IUPAC validation while still rejecting non-DNA symbols.
    assert read_query_fasta(query, allow_ambiguous=True) == {"user_q1": "ACGTNRY"}
    assert normalize_dna_sequence(" a c g t ", allow_ambiguous=False) == "ACGT"
    with pytest.raises(ValueError, match="IUPAC DNA"):
        parse_fasta_text(">user_q2\nACGT123\n", allow_ambiguous=True)


def test_load_reference_records_preserves_identical_haplotypes_and_order(tmp_path: Path) -> None:
    species_csv = _synthetic_species_csv(tmp_path)
    fasta = tmp_path / "reference.fasta"
    # Two independently verified specimens share the exact same DNA sequence.
    fasta.write_text(
        ">ncbi_SP01.1\nACGTACGT\n"
        ">ncbi_SP02.1\nACGTACGT\n"
        ">ncbi_SP03.1\nTTTTGGGG\n",
        encoding="utf-8",
    )
    metadata = _write_csv(
        tmp_path / "metadata.csv",
        METADATA_FIELDS,
        [
            _metadata_row("ncbi_SP01.1", "Amanita phalloides", "poisonous", 8),
            _metadata_row("ncbi_SP02.1", "Amanita phalloides", "poisonous", 8),
            _metadata_row("ncbi_SP03.1", "Agaricus bisporus", "edible", 8),
        ],
    )

    records = load_reference_records(fasta, metadata, species_csv)
    assert records == [
        ReferenceRecord("ncbi_SP01.1", "Amanita phalloides", "poisonous", "ACGTACGT"),
        ReferenceRecord("ncbi_SP02.1", "Amanita phalloides", "poisonous", "ACGTACGT"),
        ReferenceRecord("ncbi_SP03.1", "Agaricus bisporus", "edible", "TTTTGGGG"),
    ]


def test_load_reference_records_rejects_metadata_and_schema_mismatches(tmp_path: Path) -> None:
    species_csv = _synthetic_species_csv(tmp_path)
    fasta = tmp_path / "reference.fasta"
    fasta.write_text(">ncbi_SP01.1\nACGTACGT\n>ncbi_SP02.1\nTTTTGGGG\n", encoding="utf-8")

    # 1. Missing metadata for FASTA record.
    meta_missing = _write_csv(
        tmp_path / "meta_missing.csv",
        METADATA_FIELDS,
        [_metadata_row("ncbi_SP01.1", "Agaricus bisporus", "edible", 8)],
    )
    with pytest.raises(ValueError, match="FASTA records missing from metadata: ncbi_SP02.1"):
        load_reference_records(fasta, meta_missing, species_csv)

    # 2. Extra metadata record absent from FASTA.
    meta_extra = _write_csv(
        tmp_path / "meta_extra.csv",
        METADATA_FIELDS,
        [
            _metadata_row("ncbi_SP01.1", "Agaricus bisporus", "edible", 8),
            _metadata_row("ncbi_SP02.1", "Agaricus bisporus", "edible", 8),
            _metadata_row("ncbi_SP03.1", "Agaricus bisporus", "edible", 8),
        ],
    )
    with pytest.raises(ValueError, match="metadata records missing from FASTA: ncbi_SP03.1"):
        load_reference_records(fasta, meta_extra, species_csv)

    # 3. Duplicate sequence_id in metadata.
    meta_dup = _write_csv(
        tmp_path / "meta_dup.csv",
        METADATA_FIELDS,
        [
            _metadata_row("ncbi_SP01.1", "Agaricus bisporus", "edible", 8),
            _metadata_row("ncbi_SP01.1", "Agaricus bisporus", "edible", 8),
        ],
    )
    with pytest.raises(ValueError, match="duplicate sequence_id"):
        load_reference_metadata(meta_dup)

    # 4. Length mismatch between metadata length_bp and FASTA sequence.
    meta_len = _write_csv(
        tmp_path / "meta_len.csv",
        METADATA_FIELDS,
        [
            _metadata_row("ncbi_SP01.1", "Agaricus bisporus", "edible", 99),
            _metadata_row("ncbi_SP02.1", "Agaricus bisporus", "edible", 8),
        ],
    )
    with pytest.raises(ValueError, match="does not match FASTA sequence length"):
        load_reference_records(fasta, meta_len, species_csv)

    # 5. Inactive / unlisted species or mismatched category.
    meta_inactive = _write_csv(
        tmp_path / "meta_inactive.csv",
        METADATA_FIELDS,
        [
            _metadata_row("ncbi_SP01.1", "Amanita muscaria", "poisonous", 8),
            _metadata_row("ncbi_SP02.1", "Agaricus bisporus", "edible", 8),
        ],
    )
    with pytest.raises(ValueError, match="not in the active species catalog"):
        load_reference_records(fasta, meta_inactive, species_csv)

    meta_bad_cat = _write_csv(
        tmp_path / "meta_bad_cat.csv",
        METADATA_FIELDS,
        [
            _metadata_row("ncbi_SP01.1", "Agaricus bisporus", "poisonous", 8),
            _metadata_row("ncbi_SP02.1", "Agaricus bisporus", "edible", 8),
        ],
    )
    with pytest.raises(ValueError, match="does not match catalog category"):
        load_reference_records(fasta, meta_bad_cat, species_csv)

    # 6. Invalid region or split value.
    meta_bad_region = _write_csv(
        tmp_path / "meta_bad_region.csv",
        METADATA_FIELDS,
        [
            _metadata_row("ncbi_SP01.1", "Agaricus bisporus", "edible", 8, region="ITS2"),
            _metadata_row("ncbi_SP02.1", "Agaricus bisporus", "edible", 8),
        ],
    )
    with pytest.raises(ValueError, match="expected region 'ITS_full'"):
        load_reference_records(fasta, meta_bad_region, species_csv)

    meta_bad_split = _write_csv(
        tmp_path / "meta_bad_split.csv",
        METADATA_FIELDS,
        [
            _metadata_row("ncbi_SP01.1", "Agaricus bisporus", "edible", 8, split="test"),
            _metadata_row("ncbi_SP02.1", "Agaricus bisporus", "edible", 8),
        ],
    )
    with pytest.raises(ValueError, match="expected split 'reference'"):
        load_reference_records(fasta, meta_bad_split, species_csv)


def test_finalized_reference_dataset_integration() -> None:
    """Verify the real finalized P04-FINAL dataset loads cleanly via the P05 reader."""
    raw_sequences = read_fasta(config.PROCESSED_DATA_DIR / "reference.fasta")
    records = load_reference_records()

    assert len(raw_sequences) == 70
    assert len(records) == 70
    assert "ncbi_QB044644.1" not in raw_sequences
    assert all(isinstance(record, ReferenceRecord) for record in records)
    assert [record.sequence_id for record in records] == list(raw_sequences.keys())
    assert all(record.sequence and set(record.sequence) <= DNA_ALPHABET for record in records)

    species_counts = Counter(record.species for record in records)
    category_counts = Counter(record.category for record in records)

    assert species_counts == {
        "Agaricus bisporus": 12,
        "Pleurotus ostreatus": 13,
        "Lentinula edodes": 9,
        "Agaricus xanthodermus": 12,
        "Amanita phalloides": 24,
    }
    assert category_counts == {"edible": 34, "poisonous": 36}
    assert "Amanita muscaria" not in species_counts
    assert "Chlorophyllum molybdites" not in species_counts
