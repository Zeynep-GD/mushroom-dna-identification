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
PROVISIONAL_SPECIMEN_TARGET_MIN = 8
PROVISIONAL_SPECIMEN_TARGET_MAX = 12
EVALUATION_FOLD_FIELDS = (
    "fold_id", "scenario", "species", "query_sequence_id", "query_accession",
    "query_specimen_group", "query_haplotype_group", "eligible", "ineligible_reason",
    "barcode_status", "same_species_reference_count", "total_reference_count",
    "excluded_accessions", "reference_sequence_ids",
)
FINAL_SUMMARY_FIELDS = (
    "species", "category", "raw_records", "extracted_complete_its", "accepted_records",
    "verified_specimens", "unique_haplotypes", "uncertain_specimen_with_its",
    "remaining_taxonomy_holds", "loso_eligible_specimens", "loso_known_barcode",
    "loso_unseen_barcode", "loso_feasible", "loho_eligible_specimens", "loho_feasible",
    "min_its_bp", "max_its_bp",
)


def analysis_units(candidates: list[Candidate]) -> dict[str, list[Candidate]]:
    """Use one accepted member per group across active species, preferring locally annotated boundaries."""
    if len({item.marker for item in candidates}) > 1:
        raise CollectionError("A benchmark cannot mix full ITS and ITS2 intervals.")
    active = [item for item in candidates if item.benchmark_scope == "active"]
    result = {species: [] for species in sorted({item.species for item in active})}
    members = defaultdict(list)
    for item in active:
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


def specimen_units(candidates: list[Candidate]) -> dict[str, list[Candidate]]:
    """Select one canonical accepted record per verified biological specimen in active benchmark scope."""
    if len({item.marker for item in candidates}) > 1:
        raise CollectionError("Evaluation pools cannot mix full ITS and ITS2 intervals.")
    active = [item for item in candidates if item.benchmark_scope == "active"]
    result: dict[str, list[Candidate]] = {species: [] for species in sorted({item.species for item in active})}
    members: dict[str, list[Candidate]] = defaultdict(list)
    for item in active:
        if item.status != "accepted":
            continue
        if item.specimen_independence != "verified" or not item.specimen_group:
            continue
        if not item.interval or not item.sequence or not item.haplotype_group:
            raise CollectionError(f"{item.accession}: accepted specimen record lacks a valid interval or haplotype.")
        members[item.specimen_group].append(item)
    method_rank = {
        "itsx_profile": 0,
        "annotated_components": 1,
        "explicit_its_cassette": 1,
        "annotated_flank_edges": 1,
        "annotated_its2": 1,
        "exact_annotated_anchor": 2,
    }
    for group in sorted(members):
        options = members[group]
        if len({item.species for item in options}) != 1:
            raise CollectionError(f"{group}: accepted specimen group contains conflicting species labels.")
        chosen = min(options, key=lambda item: (
            method_rank.get(item.interval.method, 3),
            not bool(item.row.get("voucher_id")),
            item.accession,
        ))
        result[chosen.species].append(chosen)
    for species in result:
        result[species].sort(key=lambda item: item.accession)
    return result


def _accepted_specimen_metadata(candidates: list[Candidate]):
    """Collect all accepted accessions, haplotype groups, and hashes linked to each verified active specimen."""
    accessions_by_specimen: dict[str, set[str]] = defaultdict(set)
    haplotypes_by_specimen: dict[str, set[str]] = defaultdict(set)
    hashes_by_specimen: dict[str, set[str]] = defaultdict(set)
    for item in candidates:
        if (item.benchmark_scope == "active" and item.status == "accepted"
                and item.specimen_independence == "verified" and item.specimen_group):
            accessions_by_specimen[item.specimen_group].add(item.accession)
            if item.haplotype_group:
                haplotypes_by_specimen[item.specimen_group].add(item.haplotype_group)
            for digest in ({item.its_hash} | item.alternative_its_hashes):
                if digest:
                    hashes_by_specimen[item.specimen_group].add(digest)
    return accessions_by_specimen, haplotypes_by_specimen, hashes_by_specimen


def _same_specimen(left: Candidate, right: Candidate) -> bool:
    return (
        left.specimen_group == right.specimen_group
        or left.accession == right.accession
        or left.accession.split(".")[0] == right.accession.split(".")[0]
        or not left.specimen_keys.isdisjoint(right.specimen_keys)
    )


def build_loso_folds(candidates: list[Candidate]) -> list[dict[str, str]]:
    """Generate deterministic Leave-One-Specimen-Out (LOSO) candidate evaluation folds."""
    units = specimen_units(candidates)
    pool = [item for species in sorted(units) for item in units[species]]
    accessions_by_specimen, haplotypes_by_specimen, hashes_by_specimen = _accepted_specimen_metadata(candidates)
    folds: list[dict[str, str]] = []
    for index, query in enumerate(pool, start=1):
        references = [ref for ref in pool if not _same_specimen(query, ref)]
        if any(_same_specimen(query, ref) for ref in references):
            raise CollectionError(f"{query.accession}: specimen leaked into LOSO reference library.")
        same_species_refs = [ref for ref in references if ref.species == query.species]
        eligible = len(same_species_refs) >= 1
        query_haplotypes = haplotypes_by_specimen[query.specimen_group] | {query.haplotype_group}
        query_hashes = hashes_by_specimen[query.specimen_group]
        known_barcode = any(
            bool(haplotypes_by_specimen[ref.specimen_group] & query_haplotypes)
            or bool(hashes_by_specimen[ref.specimen_group] & query_hashes)
            for ref in references
        )
        excluded = sorted(accessions_by_specimen[query.specimen_group])
        folds.append(dict(
            fold_id=f"loso_{index:03d}",
            scenario="loso",
            species=query.species,
            query_sequence_id=query.row["sequence_id"],
            query_accession=query.accession,
            query_specimen_group=query.specimen_group,
            query_haplotype_group=query.haplotype_group,
            eligible="true" if eligible else "false",
            ineligible_reason="" if eligible else "no_same_species_reference_after_specimen_exclusion",
            barcode_status="known_barcode" if known_barcode else "unseen_barcode",
            same_species_reference_count=str(len(same_species_refs)),
            total_reference_count=str(len(references)),
            excluded_accessions="|".join(excluded),
            reference_sequence_ids="|".join(ref.row["sequence_id"] for ref in references) if eligible else "",
        ))
    return folds


def build_loho_folds(candidates: list[Candidate]) -> list[dict[str, str]]:
    """Generate deterministic Leave-One-Haplotype-Out (LOHO) candidate evaluation folds."""
    units = specimen_units(candidates)
    pool = [item for species in sorted(units) for item in units[species]]
    accessions_by_specimen, haplotypes_by_specimen, hashes_by_specimen = _accepted_specimen_metadata(candidates)
    folds: list[dict[str, str]] = []
    for index, query in enumerate(pool, start=1):
        query_haplotypes = haplotypes_by_specimen[query.specimen_group] | {query.haplotype_group}
        query_hashes = hashes_by_specimen[query.specimen_group]
        references = []
        excluded = set(accessions_by_specimen[query.specimen_group])
        for ref in pool:
            shares_haplotype = (
                bool(haplotypes_by_specimen[ref.specimen_group] & query_haplotypes)
                or bool(hashes_by_specimen[ref.specimen_group] & query_hashes)
            )
            if _same_specimen(query, ref) or shares_haplotype:
                excluded.update(accessions_by_specimen[ref.specimen_group])
            else:
                references.append(ref)
        if any(
            _same_specimen(query, ref)
            or bool(haplotypes_by_specimen[ref.specimen_group] & query_haplotypes)
            or bool(hashes_by_specimen[ref.specimen_group] & query_hashes)
            for ref in references
        ):
            raise CollectionError(f"{query.accession}: specimen or haplotype leaked into LOHO reference library.")
        same_species_refs = [ref for ref in references if ref.species == query.species]
        eligible = len(same_species_refs) >= 1
        folds.append(dict(
            fold_id=f"loho_{index:03d}",
            scenario="loho",
            species=query.species,
            query_sequence_id=query.row["sequence_id"],
            query_accession=query.accession,
            query_specimen_group=query.specimen_group,
            query_haplotype_group=query.haplotype_group,
            eligible="true" if eligible else "false",
            ineligible_reason="" if eligible else "insufficient_haplotype_diversity",
            barcode_status="unseen_barcode",
            same_species_reference_count=str(len(same_species_refs)),
            total_reference_count=str(len(references)),
            excluded_accessions="|".join(sorted(excluded)),
            reference_sequence_ids="|".join(ref.row["sequence_id"] for ref in references) if eligible else "",
        ))
    return folds


def summarize_evaluation_feasibility(candidates: list[Candidate]) -> list[dict]:
    """Summarize verified specimen, haplotype, LOSO, and LOHO feasibility per species."""
    units = specimen_units(candidates)
    loso = build_loso_folds(candidates)
    loho = build_loho_folds(candidates)
    rows = []
    for species in sorted(units):
        specimens = units[species]
        sp_loso = [row for row in loso if row["species"] == species]
        sp_loho = [row for row in loho if row["species"] == species]
        loso_ok = [row for row in sp_loso if row["eligible"] == "true"]
        loho_ok = [row for row in sp_loho if row["eligible"] == "true"]
        haplotypes = {item.haplotype_group for item in specimens if item.haplotype_group}
        uncertain_with_its = sum(
            1 for item in candidates
            if item.species == species and item.interval and item.status != "rejected"
            and item.specimen_independence == "uncertain"
        )
        rows.append(dict(
            species=species,
            verified_specimens=len(specimens),
            unique_specimen_haplotypes=len(haplotypes),
            uncertain_specimen_with_its=uncertain_with_its,
            loso_eligible_specimens=len(loso_ok),
            loso_known_barcode=sum(row["barcode_status"] == "known_barcode" for row in loso_ok),
            loso_unseen_barcode=sum(row["barcode_status"] == "unseen_barcode" for row in loso_ok),
            loso_feasible="yes" if len(loso_ok) >= 2 else "no",
            loho_eligible_specimens=len(loho_ok),
            loho_feasible="yes" if len(loho_ok) >= 2 and len(haplotypes) >= 2 else "no",
            shortfall_to_8_specimens=max(0, PROVISIONAL_SPECIMEN_TARGET_MIN - len(specimens)),
            shortfall_to_12_specimens=max(0, PROVISIONAL_SPECIMEN_TARGET_MAX - len(specimens)),
        ))
    return rows


def validate_final_dataset(candidates: list[Candidate], expected_species: set[str]
                           ) -> tuple[list[Candidate], list[dict[str, str]], list[dict[str, str]]]:
    """Validate the active verified-specimen reference pool and its deterministic LOSO/LOHO folds."""
    if not expected_species or len(expected_species) < 2:
        raise CollectionError("Final dataset publication requires at least two active species.")
    units = specimen_units(candidates)
    if set(units) != expected_species:
        missing = ", ".join(sorted(expected_species - set(units))) or "none"
        extra = ", ".join(sorted(set(units) - expected_species)) or "none"
        raise CollectionError(f"Active species mismatch for final dataset (missing: {missing}; extra: {extra}).")

    pool = [item for species in sorted(units) for item in units[species]]
    if any(item.marker != "full" for item in pool):
        raise CollectionError("Final dataset publication requires the approved full-ITS marker.")

    shortages = [f"{species} ({len(items)})" for species, items in sorted(units.items()) if len(items) < 2]
    if shortages:
        raise CollectionError("Final dataset requires at least 2 verified specimens per active species for LOSO: "
                              + ", ".join(shortages) + ".")

    seen_ids: set[str] = set()
    seen_accessions: set[str] = set()
    seen_stems: set[str] = set()
    seen_specimens: set[str] = set()
    seen_specimen_keys: set[str] = set()
    for item in pool:
        identifier = item.row["sequence_id"]
        stem = item.accession.split(".")[0]
        if (item.benchmark_scope != "active" or item.species not in expected_species
                or item.status != "accepted" or item.specimen_independence != "verified"
                or not identifier or any(char.isspace() for char in identifier)
                or not item.sequence or set(item.sequence) - DNA
                or not item.specimen_group or not item.haplotype_group):
            raise CollectionError(f"Invalid final reference record: {identifier or item.accession}.")
        if (identifier in seen_ids or item.accession in seen_accessions or stem in seen_stems
                or item.specimen_group in seen_specimens or not seen_specimen_keys.isdisjoint(item.specimen_keys)):
            raise CollectionError(f"Duplicate sequence, accession, or biological specimen in final pool: {identifier}.")
        seen_ids.add(identifier)
        seen_accessions.add(item.accession)
        seen_stems.add(stem)
        seen_specimens.add(item.specimen_group)
        seen_specimen_keys.update(item.specimen_keys)

    by_id = {item.row["sequence_id"]: item for item in pool}
    _, haplotypes_by_specimen, hashes_by_specimen = _accepted_specimen_metadata(candidates)
    loso_folds = build_loso_folds(candidates)
    loho_folds = build_loho_folds(candidates)

    for scenario, folds in (("loso", loso_folds), ("loho", loho_folds)):
        if len(folds) != len(pool):
            raise CollectionError(f"Unexpected {scenario.upper()} fold count: {len(folds)} != {len(pool)}.")
        for fold in folds:
            query_id = fold["query_sequence_id"]
            if query_id not in by_id:
                raise CollectionError(f"{fold['fold_id']}: query {query_id} is absent from final reference pool.")
            query = by_id[query_id]
            ref_ids = [ref_id for ref_id in fold["reference_sequence_ids"].split("|") if ref_id]
            if fold["eligible"] != "true":
                if ref_ids:
                    raise CollectionError(f"{fold['fold_id']}: ineligible fold must not list reference sequences.")
                continue
            if query_id in ref_ids or any(ref_id not in by_id for ref_id in ref_ids):
                raise CollectionError(f"{fold['fold_id']}: invalid or self-leaking reference IDs.")
            same_species = 0
            query_haps = haplotypes_by_specimen[query.specimen_group] | {query.haplotype_group}
            query_hashes = hashes_by_specimen[query.specimen_group]
            for ref_id in ref_ids:
                ref = by_id[ref_id]
                if _same_specimen(query, ref):
                    raise CollectionError(f"{fold['fold_id']}: same-specimen leakage for {query_id}.")
                if scenario == "loho" and (
                    bool(haplotypes_by_specimen[ref.specimen_group] & query_haps)
                    or bool(hashes_by_specimen[ref.specimen_group] & query_hashes)
                ):
                    raise CollectionError(f"{fold['fold_id']}: haplotype leakage for {query_id}.")
                if ref.species == query.species:
                    same_species += 1
            if same_species < 1 or same_species != int(fold["same_species_reference_count"]):
                raise CollectionError(f"{fold['fold_id']}: same-species reference count mismatch.")
    return pool, loso_folds, loho_folds


def write_final_dataset(candidates: list[Candidate], expected_species: set[str],
                        processed: Path, tables: Path) -> list[dict]:
    """Publish the final verified reference library, metadata, and deterministic LOSO/LOHO fold manifests."""
    pool, loso_folds, loho_folds = validate_final_dataset(candidates, expected_species)
    fasta_text = "".join(f'>{item.row["sequence_id"]}\n{item.sequence}\n' for item in pool)
    expected = {item.row["sequence_id"]: item.sequence for item in pool}
    parsed = {entry.id: str(entry.seq) for entry in SeqIO.parse(io.StringIO(fasta_text), "fasta")}
    if parsed != expected:
        raise CollectionError("FASTA serialization mismatch in final reference.fasta.")

    metadata = []
    for item in pool:
        row = {key: item.row[key] for key in ("sequence_id", "accession", "source", "category",
                                              "voucher_id", "source_url", "retrieved_at")}
        row.update(species=item.species, length_bp=len(item.sequence), region="ITS_full", split="reference")
        metadata.append(row)

    feasibility = {row["species"]: row for row in summarize_evaluation_feasibility(candidates)}
    summary = []
    for species in sorted(expected_species):
        items = [item for item in candidates if item.species == species]
        accepted = [item for item in items if item.status == "accepted"]
        extracted = [item for item in items if item.interval]
        specimens = [item for item in pool if item.species == species]
        lengths = [len(item.sequence) for item in specimens]
        eval_row = feasibility[species]
        taxonomy_holds = sum(
            1 for item in items
            if item.taxonomy.get("decision") == "hold" or "exact_match_to_taxonomy_hold" in item.reasons
        )
        summary.append(dict(
            species=species,
            category=specimens[0].row["category"],
            raw_records=len(items),
            extracted_complete_its=len(extracted),
            accepted_records=len(accepted),
            verified_specimens=eval_row["verified_specimens"],
            unique_haplotypes=eval_row["unique_specimen_haplotypes"],
            uncertain_specimen_with_its=eval_row["uncertain_specimen_with_its"],
            remaining_taxonomy_holds=taxonomy_holds,
            loso_eligible_specimens=eval_row["loso_eligible_specimens"],
            loso_known_barcode=eval_row["loso_known_barcode"],
            loso_unseen_barcode=eval_row["loso_unseen_barcode"],
            loso_feasible=eval_row["loso_feasible"],
            loho_eligible_specimens=eval_row["loho_eligible_specimens"],
            loho_feasible=eval_row["loho_feasible"],
            min_its_bp=min(lengths),
            max_its_bp=max(lengths),
        ))

    atomic_write(processed / "reference.fasta", fasta_text)
    write_table(processed / "metadata.csv", METADATA_FIELDS, metadata)
    write_table(processed / "loso_folds.csv", EVALUATION_FOLD_FIELDS, loso_folds)
    write_table(processed / "loho_folds.csv", EVALUATION_FOLD_FIELDS, loho_folds)
    write_table(tables / "p04_final_dataset_summary.csv", FINAL_SUMMARY_FIELDS, summary)
    return summary
