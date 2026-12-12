"""Bounded, provenance-first candidate batches using the existing P03 collector."""

from collections import Counter
from itertools import zip_longest
from pathlib import Path

from src.data.download_sequences import (
    ACCESSION, CollectionError, candidate_exclusions, collect_species, configure_entrez, load_manifest,
    load_species, read_table, search_accessions, write_table,
)

SUPPLEMENT_PATH = "data/raw/supplementary"
QUERY_FIELDS = ("species", "study_filter", "diversity_filter", "evidence_url")
SELECTION_FIELDS = ("accession", "species", "marker", "query", "evidence_url")
BATCH_FIELDS = ("species", "marker", "selected", "retrieved", "cached", "failed")


def accession_stem(accession: str) -> str:
    return accession.split(".", 1)[0].strip()


def candidate_batch(species: str, marker: str, lead: dict[str, str], blocked: set[str], limit: int) -> list[dict]:
    if limit == 0:
        return []
    full = '("internal transcribed spacer 1"[Title] AND "internal transcribed spacer 2"[Title])'
    its2 = '("internal transcribed spacer 2"[Title] OR ITS2[Title])'
    region = full if marker == "full" else its2
    common = f'"{species}"[Organism:noexp] AND {region}'
    filters = [lead["study_filter"], lead["diversity_filter"]]
    queries = [f"{common} AND ({scope}) NOT refseq[filter]" for scope in filters]
    hits = [search_accessions(query, min(3 * limit, 150))[1] for query in queries]
    result = []
    seen = set(blocked)
    for pair in zip_longest(*hits):
        for accession, query in zip(pair, queries):
            if not accession or not ACCESSION.fullmatch(accession) or accession.startswith("NR_"):
                continue
            stem = accession_stem(accession)
            if stem in seen or candidate_exclusions([accession]):
                continue
            seen.add(stem)
            result.append(dict(accession=accession, species=species, marker=marker, query=query,
                               evidence_url=lead["evidence_url"]))
            if len(result) == limit:
                return result
    return result


def collect_supplement(data: Path, marker: str, selected_species: str | None, limit: int) -> list[dict]:
    """Save selections before fetch and resume them in a separate archive."""
    catalog = load_species(data / "species.csv")
    species = [item for item in catalog if selected_species is None or item.name == selected_species]
    if not species or not 1 <= limit <= 50:
        raise CollectionError("Use an approved species and a supplementary cap from 1 to 50.")
    leads = {row["species"]: row for row in read_table(data / "p04r2_collection_queries.csv", QUERY_FIELDS)}
    configure_entrez()
    directory = data / "raw" / "supplementary"
    selection_path = directory / "selection.csv"
    manifest_path = directory / "manifest.csv"
    original = load_manifest(data / "raw" / "manifest.csv")
    added = load_manifest(manifest_path, SUPPLEMENT_PATH)
    selections = read_table(selection_path, SELECTION_FIELDS) if selection_path.exists() else []
    selected_stems = {accession_stem(row["accession"]) for row in selections}
    if (len(selected_stems) != len(selections) or selected_stems & {accession_stem(acc) for acc in original}
            or any(not ACCESSION.fullmatch(row["accession"]) or candidate_exclusions([row["accession"]])
                   or row["marker"] not in {"full", "its2"} or row["species"] not in leads
                   or row["accession"].startswith("NR_") for row in selections)):
        raise CollectionError("Supplementary selection has an excluded or duplicate accession.")
    if added.keys() - {row["accession"] for row in selections}:
        raise CollectionError("Supplementary manifest contains an accession outside the saved selection.")
    blocked = {accession_stem(acc) for acc in original | added}
    for row in [*original.values(), *added.values()]:
        blocked.update(accession_stem(alias) for alias in row["accession_aliases"].split(" | ") if alias)
    controls = data / "its_qc_references.csv"
    if controls.exists():
        from src.data.preprocessing import QC_REFERENCE_FIELDS

        for row in read_table(controls, QC_REFERENCE_FIELDS):
            blocked.update(accession_stem(row[key]) for key in ("accession", "original_accession") if row[key])
    blocked.update(accession_stem(row["accession"]) for row in selections)

    summaries = []
    for item in species:
        saved = [row for row in selections if (row["species"], row["marker"]) == (item.name, marker)]
        if len(saved) > limit:
            raise CollectionError(f"{item.name}: saved selection exceeds the requested cap.")
        new = candidate_batch(item.name, marker, leads[item.name], blocked, limit - len(saved))
        selections.extend(new)
        blocked.update(accession_stem(row["accession"]) for row in new)
        write_table(selection_path, SELECTION_FIELDS, selections)
        counts = Counter()
        if saved or new:
            _, counts = collect_species(item, [row["accession"] for row in saved + new],
                                        directory, manifest_path, added, raw_path=SUPPLEMENT_PATH)
        summaries.append(dict(species=item.name, marker=marker, selected=len(saved) + len(new),
                              retrieved=counts["retrieved"], cached=counts["cached"], failed=counts["failed"]))
    count_path = directory / f"{marker}_collection.csv"
    existing = read_table(count_path, BATCH_FIELDS) if count_path.exists() else []
    merged = {row["species"]: row for row in existing + summaries}
    write_table(count_path, BATCH_FIELDS, merged.values())
    return summaries
