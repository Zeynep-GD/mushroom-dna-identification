"""Choose a balanced benchmark from independent ITS/specimen groups."""

import io
import random
from collections import Counter, defaultdict
from pathlib import Path

from Bio import SeqIO

import config
from src.data.download_sequences import CollectionError, atomic_write, sequence_hash, write_table
from src.data.preprocessing import DNA, Candidate

PARTITIONS = ("reference", "validation", "test")
METADATA_FIELDS = ("sequence_id", "accession", "source", "species", "category", "length_bp",
                   "voucher_id", "region", "source_url", "retrieved_at", "split")
SPLIT_SUMMARY_FIELDS = ("species", "split", "records", "groups", "fraction")


def analysis_units(candidates: list[Candidate]) -> dict[str, list[Candidate]]:
    """Use one accepted member per group, preferring locally annotated boundaries."""
    if len({item.marker for item in candidates}) > 1:
        raise CollectionError("A benchmark cannot mix full ITS and ITS2 intervals.")
    result = {species: [] for species in sorted({item.species for item in candidates})}
    members = defaultdict(list)
    for item in candidates:
        if item.status == "accepted":
            if not item.leakage_group or not item.interval or not item.sequence:
                raise CollectionError(f"{item.accession}: accepted record has no extract or leakage group.")
            members[item.leakage_group].append(item)
    for group in sorted(members):
        options = members[group]
        if len({item.species for item in options}) != 1:
            raise CollectionError(f"{group}: accepted group contains conflicting species labels.")
        chosen = min(options, key=lambda item: (
            item.interval.method == "exact_annotated_anchor", not bool(item.row.get("voucher_id")), item.accession))
        result[chosen.species].append(chosen)
    return result


def partition_sizes(count: int) -> dict[str, int]:
    """Allocate whole groups by largest remainder using exact 3:1:1 weights."""
    weights = (3, 1, 1)
    quantities = {name: count * weight // 5 for name, weight in zip(PARTITIONS, weights)}
    priority = sorted(zip(PARTITIONS, weights), key=lambda pair: -(count * pair[1] % 5))
    for name, _ in priority[:count - sum(quantities.values())]:
        quantities[name] += 1
    return quantities


def split_dataset(candidates: list[Candidate], expected_species: set[str],
                  seed: int = config.RANDOM_SEED) -> dict[str, list[Candidate]]:
    """Fail closed unless all included species meet the independent-group minimum."""
    units = analysis_units(candidates)
    if units.keys() - expected_species or not expected_species:
        raise CollectionError("Unexpected or empty set of species for the benchmark.")
    counts = {name: len(units.get(name, [])) for name in sorted(expected_species)}
    shortages = [f"{name} {count}/{config.MIN_GROUPS_PER_SPECIES}"
                 for name, count in counts.items() if count < config.MIN_GROUPS_PER_SPECIES]
    if shortages:
        raise CollectionError("Independent-group minimum unmet: " + "; ".join(shortages) + ".")
    limit = min(config.MAX_GROUPS_PER_SPECIES, min(counts.values()))
    rng = random.Random(seed)
    result = {name: [] for name in PARTITIONS}
    for species in counts:
        samples = sorted(units[species], key=lambda item: item.accession)
        rng.shuffle(samples)
        start = 0
        for name, size in partition_sizes(limit).items():
            result[name].extend(samples[start:start + size])
            start += size
    validate_partitions(result, expected_species)
    return result


def validate_partitions(partitions: dict[str, list[Candidate]], expected_species: set[str]) -> None:
    if set(partitions) != set(PARTITIONS):
        raise CollectionError("Expected reference, validation and test partitions.")
    if len({item.marker for items in partitions.values() for item in items}) > 1:
        raise CollectionError("Partitions cannot mix full ITS and ITS2 intervals.")
    seen_ids, seen_accessions = set(), set()
    owners = {}
    for name, items in partitions.items():
        if {item.species for item in items} != expected_species:
            raise CollectionError(f"{name} is missing one or more expected species.")
        for item in items:
            identifier = item.row["sequence_id"]
            if (item.status != "accepted" or not identifier or any(char.isspace() for char in identifier)
                    or not item.sequence or set(item.sequence) - DNA or not item.leakage_group):
                raise CollectionError(f"Invalid FASTA record or missing group for {identifier}.")
            if identifier in seen_ids or item.accession in seen_accessions:
                raise CollectionError(f"Duplicate sequence ID or accession: {identifier}.")
            seen_ids.add(identifier)
            seen_accessions.add(item.accession)
            keys = {("ITS", sequence_hash(item.sequence)), ("group", item.leakage_group),
                    ("accession stem", item.accession.split(".")[0])}
            keys.update(("specimen", key) for key in item.specimen_keys)
            for key in keys:
                if owners.setdefault(key, name) != name:
                    raise CollectionError(f"{identifier}: {key[0]} leaks across partitions.")


def write_dataset(partitions: dict[str, list[Candidate]], expected_species: set[str],
                  processed: Path, tables: Path) -> list[dict]:
    """Validate and serialize the shared metadata and unaligned FASTA format."""
    validate_partitions(partitions, expected_species)
    if any(item.marker != "full" for items in partitions.values() for item in items):
        raise CollectionError("The approved metadata contract is for full ITS. ITS2 publication requires team approval.")
    fasta = {}
    metadata = []
    totals = Counter(item.species for items in partitions.values() for item in items)
    summary = []
    for name, items in partitions.items():
        fasta[name] = "".join(f'>{item.row["sequence_id"]}\n{item.sequence}\n' for item in items)
        expected = {item.row["sequence_id"]: item.sequence for item in items}
        if {entry.id: str(entry.seq) for entry in SeqIO.parse(io.StringIO(fasta[name]), "fasta")} != expected:
            raise CollectionError(f"FASTA serialization mismatch in {name}.")
        counts = Counter(item.species for item in items)
        for species, count in sorted(counts.items()):
            groups = {item.leakage_group for item in items if item.species == species}
            summary.append(dict(species=species, split=name, records=count, groups=len(groups),
                                fraction=f"{count / totals[species]:.6f}"))
        for item in items:
            row = {key: item.row[key] for key in ("sequence_id", "accession", "source", "category",
                                                "voucher_id", "source_url", "retrieved_at")}
            row.update(species=item.species, length_bp=len(item.sequence), region="ITS_full", split=name)
            metadata.append(row)
    for name, text in fasta.items():
        atomic_write(processed / f"{name}.fasta", text)
    write_table(processed / "metadata.csv", METADATA_FIELDS, metadata)
    write_table(tables / "dataset_split_summary.csv", SPLIT_SUMMARY_FIELDS, summary)
    return summary
