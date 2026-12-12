"""Bounded, publication-first candidate batches using the existing P03 collector."""

from collections import Counter
from itertools import zip_longest
from pathlib import Path

from src.data.download_sequences import (
    ACCESSION, SPECIES_FIELDS, CollectionError, Species, candidate_exclusions, collect_species, configure_entrez,
    load_manifest, load_species, read_table, search_accessions, write_table,
)

SUPPLEMENT_PATH = "data/raw/supplementary"
QUERY_FIELDS = ("species", "study_filter", "diversity_filter", "evidence_url")
SELECTION_FIELDS = ("accession", "species", "marker", "query", "evidence_url")
BATCH_FIELDS = ("species", "marker", "selected", "retrieved", "cached", "failed")
CURATED_CANDIDATE_FIELDS = (
    "accession_stem", "species", "voucher_id", "origin",
    "source_publication", "source_url", "taxonomy_evidence", "resolution_mode",
)
CURATED_CANDIDATE_FILES = ("p04r4_chlorophyllum_candidates.csv",)
REPLACEMENT_SPECIES_CATALOG = {
    "Chlorophyllum molybdites": dict(
        species="Chlorophyllum molybdites",
        category="poisonous",
        taxonomy_source_url="https://www.ncbi.nlm.nih.gov/taxonomy/34430",
        category_source_url="https://pubmed.ncbi.nlm.nih.gov/1406900/",
    ),
}


def accession_stem(accession: str) -> str:
    return accession.split(".", 1)[0].strip()


def load_curated_candidates(data: Path, species: str) -> list[dict[str, str]]:
    """Load peer-reviewed candidate leads for a species when a curated table exists."""
    rows: list[dict[str, str]] = []
    for filename in CURATED_CANDIDATE_FILES:
        path = data / filename
        if not path.exists():
            continue
        for row in read_table(path, CURATED_CANDIDATE_FIELDS):
            if row["species"] == species:
                rows.append(row)
    return rows


COMPLETE_FLANK_CLAUSE = (
    '("small subunit"[Title] OR 18S[Title]) AND ("large subunit"[Title] OR 28S[Title]) '
    'AND "complete sequence"[Title]'
)


def resolve_curated_accessions(data: Path, species: str, marker: str,
                               blocked: set[str], limit: int) -> list[dict]:
    """Resolve curated publication accession stems and voucher leads to live NCBI versions."""
    if limit <= 0:
        return []
    curated = load_curated_candidates(data, species)
    if not curated:
        return []
    result: list[dict] = []
    seen = set(blocked)
    flank_filter = f" AND {COMPLETE_FLANK_CLAUSE}" if marker == "full" else ""

    # 1. Resolve curated publication accession stems in exact priority order,
    #    requiring complete-flank titles for full ITS so partial trimmed deposits do not consume slots.
    lookup_rows = [row for row in curated if row["resolution_mode"] == "accession_lookup" and row["accession_stem"]]
    pending_stems = []
    meta_by_stem: dict[str, dict[str, str]] = {}
    for row in lookup_rows:
        stem = accession_stem(row["accession_stem"])
        if stem and stem not in seen and stem not in meta_by_stem:
            meta_by_stem[stem] = row
            pending_stems.append(stem)

    resolved_by_stem: dict[str, str] = {}
    for start in range(0, len(pending_stems), 8):
        batch = pending_stems[start:start + 8]
        stem_query = " OR ".join(f"{stem}[ACCN]" for stem in batch)
        query = f"({stem_query}){flank_filter}" if flank_filter else stem_query
        _, hits = search_accessions(query, max(len(batch) * 2, 16))
        for accession in hits:
            if not ACCESSION.fullmatch(accession) or accession.startswith("NR_") or candidate_exclusions([accession]):
                continue
            stem = accession_stem(accession)
            if stem in meta_by_stem and stem not in resolved_by_stem:
                resolved_by_stem[stem] = accession

    for stem in pending_stems:
        accession = resolved_by_stem.get(stem)
        if not accession or stem in seen:
            continue
        seen.add(stem)
        row = meta_by_stem[stem]
        result.append(dict(
            accession=accession, species=species, marker=marker,
            query=f"{stem}[ACCN]", evidence_url=row["source_url"],
        ))
        if len(result) == limit:
            return result

    # 2. Query any publication vouchers whose GenBank accession stems were not in the main article text.
    voucher_rows = [row for row in curated if row["resolution_mode"] == "voucher_query" and row["voucher_id"]]
    if voucher_rows and len(result) < limit:
        voucher_terms = " OR ".join(f'"{row["voucher_id"]}"[All Fields]' for row in voucher_rows)
        query = f'"{species}"[Organism:noexp] AND ({voucher_terms}){flank_filter} NOT refseq[filter]'
        _, hits = search_accessions(query, max((limit - len(result)) * 3, 25))
        evidence_url = voucher_rows[0]["source_url"]
        for accession in hits:
            if not ACCESSION.fullmatch(accession) or accession.startswith("NR_") or candidate_exclusions([accession]):
                continue
            stem = accession_stem(accession)
            if stem in seen:
                continue
            seen.add(stem)
            result.append(dict(
                accession=accession, species=species, marker=marker,
                query=query, evidence_url=evidence_url,
            ))
            if len(result) == limit:
                return result
    return result


def candidate_batch(species: str, marker: str, lead: dict[str, str], blocked: set[str], limit: int) -> list[dict]:
    if limit <= 0:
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
    if not species and selected_species in REPLACEMENT_SPECIES_CATALOG:
        entry = REPLACEMENT_SPECIES_CATALOG[selected_species]
        species = [Species(entry["species"], entry["category"])]
    if not species or not 1 <= limit <= 50:
        raise CollectionError("Use an approved or candidate replacement species and a supplementary cap from 1 to 50.")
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
        remaining = limit - len(saved)
        curated = resolve_curated_accessions(data, item.name, marker, blocked, remaining)
        blocked.update(accession_stem(row["accession"]) for row in curated)
        fallback = candidate_batch(item.name, marker, leads[item.name], blocked, remaining - len(curated))
        new = curated + fallback
        selections.extend(new)
        blocked.update(accession_stem(row["accession"]) for row in fallback)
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


def finalize_species_replacement(data: Path, retired: str, replacement: str,
                                 verified_specimens: int, min_specimens: int = 8) -> list[dict[str, str]]:
    """Update data/species.csv only after the replacement passes live specimen feasibility."""
    if verified_specimens < min_specimens:
        raise CollectionError(
            f"Cannot finalize {replacement}: {verified_specimens} verified specimens is below the minimum {min_specimens}."
        )
    if replacement not in REPLACEMENT_SPECIES_CATALOG:
        raise CollectionError(f"No verified catalog metadata recorded for replacement species: {replacement}.")
    catalog_path = data / "species.csv"
    rows = read_table(catalog_path, SPECIES_FIELDS)
    names = [row["species"] for row in rows]
    if replacement in names:
        return rows
    if retired not in names:
        raise CollectionError(f"Retired species {retired} is not present in {catalog_path.name}.")
    updated = [
        REPLACEMENT_SPECIES_CATALOG[replacement] if row["species"] == retired else row
        for row in rows
    ]
    write_table(catalog_path, SPECIES_FIELDS, updated)
    load_species(catalog_path)
    return updated
