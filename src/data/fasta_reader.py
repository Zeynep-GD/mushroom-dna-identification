"""Reusable FASTA parsing and metadata-validated reference sequence loading."""

import csv
import io
from pathlib import Path

from Bio import SeqIO

import config
from src.data.dataset_split import METADATA_FIELDS
from src.data.download_sequences import load_species
from src.models import ReferenceRecord

DNA_ALPHABET = frozenset("ACGT")
IUPAC_DNA_ALPHABET = DNA_ALPHABET | frozenset("RYSWKMBDHVN")


def normalize_dna_sequence(sequence: str, *, allow_ambiguous: bool = False,
                           label: str = "sequence") -> str:
    """Normalize whitespace and case, then validate DNA characters without altering bases."""
    if not isinstance(sequence, str):
        raise ValueError(f"{label}: expected a DNA sequence string.")
    cleaned = "".join(sequence.split()).upper()
    if not cleaned:
        raise ValueError(f"{label}: sequence is empty.")
    allowed = IUPAC_DNA_ALPHABET if allow_ambiguous else DNA_ALPHABET
    invalid = sorted(set(cleaned) - allowed)
    if invalid:
        alphabet_name = "IUPAC DNA" if allow_ambiguous else "A/C/G/T"
        joined = ", ".join(repr(char) for char in invalid)
        raise ValueError(f"{label}: invalid character(s) for {alphabet_name}: {joined}.")
    return cleaned


def _validate_fasta_structure(text: str, source_name: str) -> None:
    """Reject empty files, text before the first header, bare headers, and empty records."""
    saw_header = False
    current_id = ""
    current_has_bases = False
    for line_no, raw_line in enumerate(text.splitlines(), start=1):
        line = raw_line.strip()
        if not line:
            continue
        if raw_line.startswith(">"):
            if saw_header and not current_has_bases:
                raise ValueError(f"{source_name}: record '{current_id}' has no sequence data.")
            header_body = raw_line[1:]
            if not header_body.strip() or header_body[0].isspace():
                raise ValueError(
                    f"{source_name}: malformed FASTA header at line {line_no} (missing sequence identifier)."
                )
            saw_header = True
            current_id = header_body.split()[0]
            current_has_bases = False
        else:
            if not saw_header:
                raise ValueError(
                    f"{source_name}: malformed FASTA content at line {line_no} (expected '>' header first)."
                )
            current_has_bases = True
    if not saw_header:
        raise ValueError(f"{source_name}: FASTA input is empty.")
    if not current_has_bases:
        raise ValueError(f"{source_name}: record '{current_id}' has no sequence data.")


def parse_fasta_text(text: str, *, allow_ambiguous: bool = False,
                     source_name: str = "FASTA input") -> dict[str, str]:
    """Parse FASTA text with Biopython into an ordered {sequence_id: sequence} mapping."""
    if not isinstance(text, str) or not text.strip():
        raise ValueError(f"{source_name}: FASTA input is empty.")
    _validate_fasta_structure(text, source_name)

    sequences: dict[str, str] = {}
    for record in SeqIO.parse(io.StringIO(text), "fasta"):
        sequence_id = record.id.strip()
        if not sequence_id:
            raise ValueError(f"{source_name}: encountered a record with an empty sequence identifier.")
        if sequence_id in sequences:
            raise ValueError(f"{source_name}: duplicate sequence identifier '{sequence_id}'.")
        sequences[sequence_id] = normalize_dna_sequence(
            str(record.seq), allow_ambiguous=allow_ambiguous, label=f"{source_name} ({sequence_id})"
        )
    if not sequences:
        raise ValueError(f"{source_name}: no FASTA records found.")
    return sequences


def read_fasta(path: Path) -> dict[str, str]:
    """Read a strict A/C/G/T FASTA file into a deterministic {sequence_id: sequence} dict."""
    file_path = Path(path)
    if not file_path.exists():
        raise FileNotFoundError(f"FASTA file not found: {file_path}")
    if not file_path.is_file():
        raise ValueError(f"FASTA path is not a file: {file_path}")
    text = file_path.read_text(encoding="utf-8")
    return parse_fasta_text(text, allow_ambiguous=False, source_name=file_path.name)


def read_query_fasta(path: Path, *, allow_ambiguous: bool = False) -> dict[str, str]:
    """Read a user-provided query FASTA file separately from finalized reference validation."""
    file_path = Path(path)
    if not file_path.exists():
        raise FileNotFoundError(f"Query FASTA file not found: {file_path}")
    if not file_path.is_file():
        raise ValueError(f"Query FASTA path is not a file: {file_path}")
    text = file_path.read_text(encoding="utf-8")
    return parse_fasta_text(text, allow_ambiguous=allow_ambiguous, source_name=file_path.name)


def load_reference_metadata(
    metadata_path: Path = config.PROCESSED_DATA_DIR / "metadata.csv",
) -> list[dict[str, str]]:
    """Read and validate the shared processed metadata table."""
    file_path = Path(metadata_path)
    if not file_path.exists():
        raise FileNotFoundError(f"Metadata file not found: {file_path}")
    if not file_path.is_file():
        raise ValueError(f"Metadata path is not a file: {file_path}")
    with file_path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        if tuple(reader.fieldnames or ()) != METADATA_FIELDS:
            raise ValueError(
                f"{file_path.name}: unexpected metadata columns {reader.fieldnames}; "
                f"expected {list(METADATA_FIELDS)}."
            )
        rows = list(reader)
    if not rows:
        raise ValueError(f"{file_path.name}: metadata table contains no records.")
    seen_ids: set[str] = set()
    for index, row in enumerate(rows, start=2):
        if None in row or any(value is None for value in row.values()):
            raise ValueError(f"{file_path.name}: malformed CSV row at line {index}.")
        sequence_id = row["sequence_id"].strip()
        if not sequence_id or any(char.isspace() for char in sequence_id):
            raise ValueError(f"{file_path.name}: invalid sequence_id at line {index}.")
        if sequence_id in seen_ids:
            raise ValueError(f"{file_path.name}: duplicate sequence_id '{sequence_id}'.")
        seen_ids.add(sequence_id)
    return rows


def load_reference_records(
    fasta_path: Path = config.PROCESSED_DATA_DIR / "reference.fasta",
    metadata_path: Path = config.PROCESSED_DATA_DIR / "metadata.csv",
    species_path: Path = config.DATA_DIR / "species.csv",
    *,
    expected_region: str = "ITS_full",
    expected_split: str = "reference",
) -> list[ReferenceRecord]:
    """Load validated FASTA sequences and metadata into shared ReferenceRecord objects.

    All independently verified specimens are preserved without deduplicating identical DNA
    sequences. Evaluation modules must filter these records using the published LOSO/LOHO
    fold manifests rather than evaluating queries against the unfiltered full library.
    """
    sequences = read_fasta(fasta_path)
    metadata_rows = load_reference_metadata(metadata_path)
    active_catalog = {item.name: item.category for item in load_species(Path(species_path))}

    metadata_by_id = {row["sequence_id"]: row for row in metadata_rows}
    missing_metadata = sorted(sequences.keys() - metadata_by_id.keys())
    unmatched_metadata = sorted(metadata_by_id.keys() - sequences.keys())
    if missing_metadata or unmatched_metadata:
        parts = []
        if missing_metadata:
            parts.append("FASTA records missing from metadata: " + ", ".join(missing_metadata))
        if unmatched_metadata:
            parts.append("metadata records missing from FASTA: " + ", ".join(unmatched_metadata))
        raise ValueError("FASTA and metadata mismatch: " + "; ".join(parts) + ".")

    records: list[ReferenceRecord] = []
    for row in metadata_rows:
        sequence_id = row["sequence_id"]
        sequence = sequences[sequence_id]
        try:
            recorded_length = int(row["length_bp"])
        except ValueError as error:
            raise ValueError(
                f"{sequence_id}: length_bp '{row['length_bp']}' is not a valid integer."
            ) from error
        if recorded_length != len(sequence):
            raise ValueError(
                f"{sequence_id}: metadata length_bp ({recorded_length}) does not match "
                f"FASTA sequence length ({len(sequence)})."
            )
        species = row["species"]
        category = row["category"]
        if species not in active_catalog:
            raise ValueError(
                f"{sequence_id}: species '{species}' is not in the active species catalog."
            )
        if category != active_catalog[species]:
            raise ValueError(
                f"{sequence_id}: category '{category}' does not match catalog category "
                f"'{active_catalog[species]}' for {species}."
            )
        if expected_region and row["region"] != expected_region:
            raise ValueError(
                f"{sequence_id}: expected region '{expected_region}', got '{row['region']}'."
            )
        if expected_split and row["split"] != expected_split:
            raise ValueError(
                f"{sequence_id}: expected split '{expected_split}', got '{row['split']}'."
            )
        records.append(
            ReferenceRecord(
                sequence_id=sequence_id,
                species=species,
                category=category,
                sequence=sequence,
            )
        )
    return records
