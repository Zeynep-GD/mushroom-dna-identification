"""Collect bounded NCBI candidate pools and preserve GenBank evidence for P04."""

import csv
import hashlib
import io
import json
import os
import re
import tempfile
from collections import Counter
from dataclasses import dataclass
from datetime import date, datetime, timezone
from email.utils import parsedate_to_datetime
from http.client import HTTPException
from itertools import zip_longest
from pathlib import Path
from time import monotonic, sleep
from urllib.error import HTTPError

from Bio import Entrez, SeqIO
from Bio.Seq import reverse_complement
from Bio.SeqFeature import ExactPosition, SimpleLocation
from Bio.SeqRecord import SeqRecord

SPECIES_FIELDS = ("species", "category", "taxonomy_source_url", "category_source_url")
MANIFEST_FIELDS = (
    "sequence_id", "accession", "source", "requested_species", "reported_species", "category",
    "length_bp", "voucher_id", "isolate_id", "strain_id", "region", "source_url", "retrieved_at",
    "raw_file", "preliminary_status", "notes", "description", "its_features", "culture_collection",
    "collection_location", "collection_date", "reference", "accession_aliases",
    "file_sha256", "raw_sequence_sha256", "its_interval", "its_sha256", "its_group_basis",
)
SUMMARY_FIELDS = (
    "scope", "species", "run_status", "search_date", "primary_hits", "both_spacer_hits",
    "expanded_hits", "unique_candidates", "retrieved", "cached", "failed",
    "likely_complete", "partial", "uncertain", "manual_review", "specimen_label_groups",
    "repeated_specimen_label_groups", "repeated_accession_stems", "raw_exact_groups", "provisional_its_groups",
    "repeated_provisional_its_groups", "unite_verification_links", "unite_sequences_added",
    "notes",
)
UNITE_FIELDS = (
    "species", "unite_sequence_id", "species_hypothesis", "unite_version",
    "gap_pct", "linked_accession", "retrieved_at", "source_url", "unite_taxon_label",
    "sh_taxon_label", "notes",
)
ACCESSION = re.compile(r"[A-Z][A-Z0-9_]*[0-9]\.[1-9][0-9]*")
PROJECT_MASTER = re.compile(r"(?:[A-Z]{4}0{8}|[A-Z]{6}0{9,11})\.[1-9][0-9]*")
SPECIES_NAME = re.compile(r"[A-Z][a-z]+ [a-z][a-z-]+")
PAGE_SIZE = 25
BATCH_SIZE = 8
REQUEST_SPACING = 0.5
MAX_ATTEMPTS = 4
_next_request_at = 0.0


class CollectionError(Exception):
    """An actionable error that can be reported without leaking request URLs."""


@dataclass(frozen=True)
class Species:
    name: str
    category: str


def read_table(path: Path, fields: tuple[str, ...]) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        if tuple(reader.fieldnames or ()) != fields:
            raise CollectionError(f"Unexpected CSV header in {path.name}.")
        rows = list(reader)
    if any(None in row or None in row.values() for row in rows):
        raise CollectionError(f"Malformed CSV row in {path.name}.")
    return rows


def load_species(path: Path) -> list[Species]:
    rows = read_table(path, SPECIES_FIELDS)
    species = []
    seen = set()
    for row in rows:
        name, category = row["species"], row["category"]
        if not SPECIES_NAME.fullmatch(name) or name in seen:
            raise CollectionError(f"Invalid or repeated species name in {path.name}.")
        if category not in {"edible", "poisonous"} or any(
            not row[field].startswith("https://") for field in SPECIES_FIELDS[2:]
        ):
            raise CollectionError(f"Invalid category or source links in {path.name} for {name}.")
        species.append(Species(name, category))
        seen.add(name)
    if not species:
        raise CollectionError(f"No species listed in {path.name}.")
    return species


def search_queries(species: str, extended: bool = False) -> dict[str, str]:
    if not SPECIES_NAME.fullmatch(species):
        raise CollectionError("A binomial scientific name is required for the NCBI query.")
    taxon = f'"{species}"[Organism:noexp]'
    primary = taxon + ' AND ("internal transcribed spacer"[Title] OR ITS1[Title] OR ITS2[Title])'
    both = primary + (
        ' AND ((ITS1[Title] AND ITS2[Title]) OR '
        '("internal transcribed spacer 1"[Title] AND "internal transcribed spacer 2"[Title]))'
    )
    queries = {"both_spacer": both, "primary": primary}
    if extended:
        queries["expanded"] = taxon + (
            ' AND ("internal transcribed spacer"[Title] OR ITS[Title] OR ITS1[Title]'
            ' OR ITS2[Title] OR "ribosomal RNA"[Title] OR "ribosomal DNA"[Title] OR rDNA[Title])'
        )
    return queries


def configure_entrez() -> None:
    email = os.environ.get("NCBI_EMAIL", "").strip()
    if not re.fullmatch(r"[^\s@]+@[^\s@]+\.[^\s@]+", email):
        raise CollectionError("Set NCBI_EMAIL to your real contact email before using NCBI.")
    Entrez.email = email
    Entrez.api_key = os.environ.get("NCBI_API_KEY", "").strip() or None
    Entrez.tool = "mushroom_its_collection"
    # Let the collector see Retry-After instead of letting Biopython retry first.
    Entrez.max_tries = 1


def retry_after_seconds(value: str) -> float:
    if value.isascii() and value.isdecimal():
        return int(value)
    try:
        target = parsedate_to_datetime(value)
        if target.tzinfo is None:
            target = target.replace(tzinfo=timezone.utc)
        return max(0, (target - datetime.now(timezone.utc)).total_seconds())
    except (ValueError, TypeError, OverflowError):
        return 0


def request_entrez(request, **params) -> str:
    """Space serial requests and retry only temporary HTTP and transport errors."""
    global _next_request_at
    # Keep this setting here too so direct callers use the same retry policy.
    Entrez.max_tries = 1
    for attempt in range(MAX_ATTEMPTS):
        delay = _next_request_at - monotonic()
        if delay > 0:
            sleep(delay)
        _next_request_at = monotonic() + REQUEST_SPACING
        backoff = 2 ** (attempt + 1)
        try:
            with request(**params) as handle:
                return handle.read()
        except HTTPError as error:
            retryable = error.code in (408, 429) or 500 <= error.code < 600
            if not retryable:
                error.close()
                raise
            retry_after = retry_after_seconds(error.headers.get("Retry-After", "").strip()) if error.headers else 0
            error.close()
            backoff = max(backoff, retry_after)
            _next_request_at = monotonic() + backoff
            if attempt == MAX_ATTEMPTS - 1:
                raise
        except (OSError, HTTPException):
            _next_request_at = monotonic() + backoff
            if attempt == MAX_ATTEMPTS - 1:
                raise


def search_accessions(query: str, limit: int) -> tuple[int, list[str]]:
    """Page through at most limit results, using accession.version IDs."""
    selected = []
    offset = 0
    first_count = None
    while first_count is None or offset < min(first_count, limit):
        try:
            text = request_entrez(Entrez.esearch, db="nuccore", term=query, idtype="acc", retmode="json",
                                  retstart=offset, retmax=min(PAGE_SIZE, limit - offset))
            payload = json.loads(text)["esearchresult"]
            count = int(payload["count"])
            ids = payload["idlist"]
            if count < 0 or not isinstance(ids, list) or any(
                not isinstance(item, str) or not ACCESSION.fullmatch(item) for item in ids
            ):
                raise ValueError
        except HTTPError as error:
            raise CollectionError(f"NCBI search failed (HTTP {error.code}).") from None
        except (OSError, HTTPException, ValueError, KeyError, TypeError):
            raise CollectionError("NCBI search failed or returned an invalid response.") from None
        if first_count is None:
            first_count = count
        if not ids:
            if offset < min(first_count, limit):
                raise CollectionError("NCBI search returned an unexpectedly empty page.")
            break
        selected.extend(ids)
        offset += len(ids)
    return first_count or 0, list(dict.fromkeys(selected))[:limit]


def parse_record(raw: str) -> SeqRecord:
    if not raw.startswith("LOCUS ") or raw.rstrip().splitlines()[-1].strip() != "//":
        raise CollectionError("GenBank record is missing its LOCUS line or terminator.")
    try:
        record = SeqIO.read(io.StringIO(raw), "genbank")
        locus = re.match(r"LOCUS\s+\S+\s+(\d+)\s+bp\b", raw)
        if (not locus or len(record) != int(locus[1]) or not ACCESSION.fullmatch(record.id)
                or not len(record) or not str(record.seq)):
            raise ValueError
    except ValueError:
        raise CollectionError("GenBank record has invalid sequence or accession data.") from None
    return record


def fetch_records(accessions: list[str]) -> dict[str, tuple[str, SeqRecord]]:
    """Keep original flat-file entries, keyed by the version NCBI reports."""
    try:
        text = request_entrez(Entrez.efetch, db="nuccore", id=",".join(accessions), rettype="gb", retmode="text")
    except HTTPError as error:
        raise CollectionError(f"NCBI fetch failed (HTTP {error.code}).") from None
    except (OSError, HTTPException, ValueError):
        raise CollectionError("NCBI fetch failed or returned unreadable text.") from None
    result = {}
    duplicate_ids = set()
    lines = []
    # A flat-file // line separates records. Save each complete block verbatim.
    for line in text.splitlines(keepends=True):
        if not lines and not line.strip():
            continue
        lines.append(line)
        if line.strip() != "//":
            continue
        raw = "".join(lines)
        lines.clear()
        try:
            record = parse_record(raw)
        except CollectionError:
            continue
        if record.id in result:
            duplicate_ids.add(record.id)
        if record.id in accessions:
            result[record.id] = (raw, record)
    for accession in duplicate_ids:
        del result[accession]
    return result


def normalized_region_label(text: str) -> str:
    return re.sub(r"\bits\s+(?=[12]\b)", "its", text.lower().replace("internal transcribed spacer", "its"))


def sequence_hash(sequence: str) -> str:
    return hashlib.sha256(min(sequence, str(reverse_complement(sequence))).encode()).hexdigest()


def inspect_record(record: SeqRecord, raw: str, species: Species, retrieved_at: str) -> dict[str, str]:
    source = next((feature.qualifiers for feature in record.features if feature.type == "source"), {})

    def value(*keys: str) -> str:
        return next((" | ".join(source[key]) for key in keys if source.get(key)), "")

    descriptions = []
    bounds = {}
    partial_feature = False
    for feature in record.features:
        if feature.type not in {"rRNA", "misc_RNA", "misc_feature", "gene"}:
            continue
        label = " ".join(part for key in ("product", "note", "standard_name", "gene")
                         for part in feature.qualifiers.get(key, ()))
        normalized = normalized_region_label(label)
        if not re.search(r"\bits[12]?\b|5\.8s", normalized):
            continue
        descriptions.append(f"{feature.type} {feature.location}: {label}")
        markers = [marker for marker in ("its1", "5.8s", "its2") if marker in normalized]
        location = feature.location
        if len(markers) == 1 and markers[0] in {"its1", "its2"}:
            partial_feature |= ("partial" in normalized or isinstance(location, SimpleLocation)
                                and (type(location.start) is not ExactPosition
                                     or type(location.end) is not ExactPosition))
        if (len(markers) == 1 and isinstance(location, SimpleLocation)
                and type(location.start) is ExactPosition and type(location.end) is ExactPosition
                and location.strand in (1, -1) and not location.ref and "partial" not in normalized):
            bounds.setdefault(markers[0], []).append(location)

    title = normalized_region_label(record.description)
    target = re.search(r"\bits(?:1|2)\b.*", title)
    span = re.split(r"\b(?:and\s+)?(?:large subunit|lsu|25s|26s|28s)\b", target[0], maxsplit=1)[0] if target else ""
    partial = partial_feature or bool(span and "partial" in span)
    feature_labels = normalized_region_label(" ".join(descriptions))
    title_complete = "complete" in span and all(marker in span for marker in ("its1", "5.8s", "its2"))

    sequence = str(record.seq).upper()
    bounded = ""
    interval = ""
    if len(bounds) == 3 and all(len(matches) == 1 for matches in bounds.values()):
        parts = [bounds[marker][0] for marker in ("its1", "5.8s", "its2")]
        if len({part.strand for part in parts}) == 1 and parts[0].strand == -1:
            parts.reverse()
        if (len({part.strand for part in parts}) == 1
                and all(first.end == second.start for first, second in zip(parts, parts[1:]))
                and parts[-1].end <= len(sequence)):
            bounded = sequence[int(parts[0].start):int(parts[-1].end)]
            interval = f"{int(parts[0].start) + 1}..{int(parts[-1].end)}"

    notes = []
    region = "uncertain"
    if partial:
        region = "partial"
        notes.append("Submitted description indicates a partial ITS component.")
    elif bounded or (title_complete and all(marker in feature_labels for marker in ("its1", "5.8s", "its2"))):
        region = "likely_complete"
        if not bounded:
            notes.append("Aggregate annotation supports the claim; exact ITS boundaries need review.")
    else:
        notes.append("Features and description do not establish the complete ITS interval.")
    reported = record.annotations.get("organism", "")
    if reported.casefold() != species.name.casefold():
        notes.append("Reported organism differs from the requested species.")
    if species.name == "Amanita muscaria":
        notes.append("Verify voucher and published lineage for A. muscaria sensu stricto.")
    if set(sequence) - set("ACGT"):
        notes.append("Raw record contains non-ACGT bases; check the ITS interval.")
    voucher = value("specimen_voucher", "bio_material")
    isolate = value("isolate")
    strain = value("strain")
    culture = value("culture_collection")
    if not (voucher or isolate or strain or culture):
        notes.append("No specimen, isolate or culture identifier supplied.")
    manual = (reported.casefold() != species.name.casefold() or species.name == "Amanita muscaria"
              or bool(set(sequence) - set("ACGT")) or not (voucher or isolate or strain or culture))
    references = record.annotations.get("references", [])
    reference = ""
    if references:
        ref = references[0]
        reference = ref.title
        if ref.pubmed_id:
            reference += f" (PMID {ref.pubmed_id})"
    accession = record.id
    usable_interval = bounded and not partial and set(bounded) <= set("ACGT")
    return dict(
        sequence_id=f"ncbi_{accession}", accession=accession, source="ncbi",
        requested_species=species.name, reported_species=reported, category=species.category,
        length_bp=str(len(record)), voucher_id=voucher, isolate_id=isolate, strain_id=strain,
        region=region, source_url=f"https://www.ncbi.nlm.nih.gov/nuccore/{accession}",
        retrieved_at=retrieved_at, raw_file=f"data/raw/ncbi/{accession}.gb",
        preliminary_status="manual_review" if manual else region, notes=" ".join(notes),
        description=record.description, its_features=" | ".join(descriptions),
        culture_collection=culture, collection_location=value("geo_loc_name", "country"),
        collection_date=value("collection_date"), reference=reference,
        accession_aliases=" | ".join(record.annotations.get("accessions", [])[1:]),
        file_sha256=hashlib.sha256(raw.encode()).hexdigest(),
        raw_sequence_sha256=sequence_hash(sequence),
        its_interval=interval,
        its_sha256=sequence_hash(bounded) if usable_interval else "",
        its_group_basis="annotated_interval" if usable_interval else "",
    )


def atomic_write(path: Path, content: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", newline="", dir=path.parent,
                                     suffix=".tmp", delete=False) as handle:
        temporary = Path(handle.name)
        try:
            handle.write(content)
            handle.close()
            # Windows may briefly block an atomic replace while another process holds the file.
            for attempt, delay in enumerate((0.2, 0.5, 0)):
                try:
                    temporary.replace(path)
                    break
                except PermissionError as error:
                    if attempt == 2 or getattr(error, "winerror", None) not in (5, 32, 33):
                        raise
                    sleep(delay)
        finally:
            temporary.unlink(missing_ok=True)


def write_table(path: Path, fields: tuple[str, ...], rows) -> None:
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    atomic_write(path, buffer.getvalue())


def annotate_unite(records: list[dict[str, str]], verification: list[dict[str, str]]) -> None:
    """Link public UNITE records without adding them as independent sequences."""
    links = {(row["species"], row["linked_accession"]): row for row in verification}
    for row in records:
        stem = row["accession"].split(".")[0]
        match = links.get((row["requested_species"], stem))
        if not match:
            continue
        label = match["sh_taxon_label"]
        note = (f'UNITE {match["unite_version"]} links accession stem {stem} to '
                f'{match["species_hypothesis"]} ({label}, {match["gap_pct"]}% gap).')
        if label != row["requested_species"]:
            row["preliminary_status"] = "manual_review"
            note += " Review the SH label and voucher before assigning this species."
        if note not in row["notes"]:
            row["notes"] = f'{row["notes"]} {note}'.strip()


def load_manifest(path: Path, raw_path: str = "data/raw/ncbi") -> dict[str, dict[str, str]]:
    catalog = {}
    if not path.exists():
        return catalog
    for row in read_table(path, MANIFEST_FIELDS):
        accession = row["accession"]
        if (not ACCESSION.fullmatch(accession) or accession in catalog or row["source"] != "ncbi"
                or row["sequence_id"] != f"ncbi_{accession}"
                or row["raw_file"] != f"{raw_path}/{accession}.gb"
                or not re.fullmatch(r"[0-9a-f]{64}", row["file_sha256"])):
            raise CollectionError("Manifest has an invalid path, checksum or repeated accession.")
        try:
            date.fromisoformat(row["retrieved_at"])
            if int(row["length_bp"]) <= 0:
                raise ValueError
        except ValueError:
            raise CollectionError("Manifest has an invalid date or sequence length.") from None
        catalog[accession] = row
    return catalog


def load_cached(path: Path, species: Species, prior: dict[str, str] | None) -> dict[str, str]:
    try:
        raw = path.read_bytes().decode("utf-8")
    except (OSError, UnicodeError):
        raise CollectionError("Local GenBank file is unreadable; preserve it for review.") from None
    record = parse_record(raw)
    if record.id != path.stem or (prior and hashlib.sha256(raw.encode()).hexdigest() != prior["file_sha256"]):
        raise CollectionError("Local GenBank version or checksum has changed; preserve it for review.")
    retrieved = prior["retrieved_at"] if prior else datetime.fromtimestamp(path.stat().st_mtime).date().isoformat()
    return inspect_record(record, raw, species, retrieved)


def priority_accessions(evidence_path: Path, species: Species) -> list[str]:
    with evidence_path.open(encoding="utf-8", newline="") as handle:
        rows = [row for row in csv.DictReader(handle) if row["species"] == species.name]
    ranked = []
    if species.name == "Amanita phalloides":
        ranked.extend(row["accession_version"] for row in rows if "interval anchor" in row["reason"])
    if species.name in {"Amanita muscaria", "Amanita phalloides"}:
        # Keep one comparison from the prior audit in the bounded pilot.
        audit = next((row["accession_version"] for row in rows
                      if ("exact" in row["reason"].lower() and row["preliminary_assessment"]
                          in {"held_for_review", "excluded_matching_its", "excluded_exact_duplicate"})), "")
        if audit:
            ranked.append(audit)
    ranked.extend(row["accession_version"] for row in rows
                  if row["preliminary_assessment"] == "preliminarily_suitable")
    return list(dict.fromkeys(accession for accession in ranked if ACCESSION.fullmatch(accession)))


def candidate_exclusions(accessions: list[str]) -> dict[str, str]:
    return {acc: "project_master_no_individual_sequence" for acc in accessions if PROJECT_MASTER.fullmatch(acc)}


def make_selection(species: Species, limit: int, evidence: Path, extended: bool) -> dict:
    """Save the selected accessions and any master records skipped during selection."""
    accessions = priority_accessions(evidence, species)
    exclusions = candidate_exclusions(accessions)
    accessions = [acc for acc in accessions if acc not in exclusions][:max(1, limit - 1)]
    queries = {}
    pages = []
    for kind, term in search_queries(species.name, extended).items():
        count, found = search_accessions(term, limit + 5)
        queries[kind] = {"query": term, "count": count}
        pages.append(found)
    for hits in zip_longest(*pages):
        accessions.extend(accession for accession in hits if accession is not None)
    exclusions.update(candidate_exclusions(accessions))
    return {"search_date": date.today().isoformat(), "queries": queries,
            "accessions": [acc for acc in dict.fromkeys(accessions) if acc not in exclusions][:limit],
            "exclusions": exclusions}


def add_replacements(plan: dict, species: Species, limit: int, already_archived: set[str],
                     excluded_count: int) -> None:
    """Fill only slots vacated by project masters, using the both-spacer query."""
    originals = plan["accessions"]
    replacements = plan.setdefault("replacements", [])
    needed = excluded_count - len(replacements)
    if needed <= 0:
        return
    term = search_queries(species.name)["both_spacer"]
    count, candidates = search_accessions(term, limit + 10)
    skipped = candidate_exclusions(candidates)
    plan["exclusions"].update(skipped)
    blocked = already_archived | set(originals) | set(replacements) | skipped.keys()
    blocked_stems = {acc.split(".")[0] for acc in blocked}
    for accession in candidates:
        stem = accession.split(".")[0]
        if stem not in blocked_stems:
            replacements.append(accession)
            blocked_stems.add(stem)
            needed -= 1
            if needed == 0:
                break
    plan["replacement_search"] = {"query": term, "count": count, "search_date": date.today().isoformat()}


def collect_species(species: Species, accessions: list[str], raw_dir: Path,
                    manifest_path: Path, manifest: dict[str, dict[str, str]], *,
                    raw_path: str = "data/raw/ncbi") -> tuple[list[dict[str, str]], Counter]:
    if len(accessions) != len(set(accessions)) or any(not ACCESSION.fullmatch(acc) for acc in accessions):
        raise CollectionError("Selection contains a repeated or invalid accession version.")
    records = []
    pending = []
    counts = Counter()
    for accession in accessions:
        prior = manifest.get(accession)
        path = raw_dir / f"{accession}.gb"
        if PROJECT_MASTER.fullmatch(accession) and not path.exists() and not prior:
            print(f"{accession}: excluded project master without an individual sequence.")
            counts["excluded"] += 1
            continue
        if prior and (prior["requested_species"], prior["category"]) != (species.name, species.category):
            note = f"Also selected for {species.name} ({species.category}); reconcile the catalog labels and preserve both claims."
            if note not in prior["notes"]:
                prior["notes"] = f'{prior["notes"]} {note}'.strip()
                prior["preliminary_status"] = "manual_review"
            print(f"{accession}: selected for conflicting requested species or categories.")
            counts["failed"] += 1
        elif path.exists():
            try:
                row = load_cached(path, species, prior)
            except CollectionError as error:
                print(f"{accession}: {error}")
                counts["failed"] += 1
                continue
            if prior and prior["preliminary_status"] == "manual_review":
                row["preliminary_status"], row["notes"] = prior["preliminary_status"], prior["notes"]
            row["raw_file"] = f"{raw_path}/{accession}.gb"
            manifest[accession] = row
            records.append(row)
            counts["cached"] += 1
        else:
            # Manifest entries for missing files remain as provenance if a retry fails.
            pending.append(accession)
    if counts["cached"] or counts["failed"]:
        write_table(manifest_path, MANIFEST_FIELDS, (manifest[key] for key in sorted(manifest)))
    for start in range(0, len(pending), BATCH_SIZE):
        batch = pending[start:start + BATCH_SIZE]
        try:
            fetched = fetch_records(batch)
        except CollectionError as error:
            print(f"{species.name} ({', '.join(batch)}): {error}")
            counts["failed"] += len(batch)
            continue
        for accession in batch:
            if accession not in fetched:
                print(f"{accession}: NCBI did not return one valid record for the requested version.")
                counts["failed"] += 1
                continue
            raw, record = fetched[accession]
            row = inspect_record(record, raw, species, date.today().isoformat())
            row["raw_file"] = f"{raw_path}/{accession}.gb"
            if accession in manifest and row["file_sha256"] != manifest[accession]["file_sha256"]:
                print(f"{accession}: redownload differs from the archived checksum; review the earlier manifest entry.")
                counts["failed"] += 1
                continue
            atomic_write(raw_dir / f"{accession}.gb", raw)
            manifest[accession] = row
            records.append(row)
            counts["retrieved"] += 1
        write_table(manifest_path, MANIFEST_FIELDS, (manifest[key] for key in sorted(manifest)))
        print(f"{species.name}: {counts['retrieved']} new, {counts['cached']} cached, {counts['failed']} failed.")
    if records:
        attach_exact_its_matches(records, raw_dir)
        annotate_repeated_specimens(records)
        write_table(manifest_path, MANIFEST_FIELDS, (manifest[key] for key in sorted(manifest)))
    return records, counts


def attach_exact_its_matches(records: list[dict[str, str]], raw_dir: Path) -> None:
    """Flag exact containment of an annotated ITS anchor within likely full records."""
    # This local comparison never edits the GenBank file or infers novel ITS boundaries.
    anchors = {}
    for row in records:
        if row["its_group_basis"] != "annotated_interval" or row["reported_species"] != row["requested_species"]:
            continue
        raw = (raw_dir / f'{row["accession"]}.gb').read_bytes().decode("utf-8")
        start, end = map(int, row["its_interval"].split(".."))
        fragment = str(parse_record(raw).seq).upper()[start - 1:end]
        anchors.setdefault(row["its_sha256"], (fragment, str(reverse_complement(fragment)), row["accession"]))
    if not anchors:
        return
    for row in records:
        if row["region"] != "likely_complete" or row["its_interval"] or row["reported_species"] != row["requested_species"]:
            continue
        raw = (raw_dir / f'{row["accession"]}.gb').read_bytes().decode("utf-8")
        sequence = str(parse_record(raw).seq).upper()
        matches = [(digest, accession) for digest, (forward, reverse, accession) in anchors.items()
                   if forward in sequence or reverse in sequence]
        if len(matches) == 1:
            digest, accession = matches[0]
            row["its_sha256"] = digest
            row["its_group_basis"] = "exact_anchor_match"
            note = f"Exact match to the annotated ITS interval of {accession}; confirm grouping in P04."
            if note not in row["notes"]:
                row["notes"] = f'{row["notes"]} {note}'.strip()


def specimen_label(row: dict[str, str]) -> tuple[str, str] | None:
    for field in ("voucher_id", "culture_collection", "strain_id", "isolate_id"):
        label = re.sub(r"[^a-z0-9]", "", row[field].lower())
        if label:
            return field, label
    return None


def annotate_repeated_specimens(records: list[dict[str, str]]) -> None:
    note = "Primary specimen label is repeated in this selection; confirm specimen identity in P04."
    labels = Counter(label for row in records if (label := specimen_label(row)))
    for row in records:
        row["notes"] = row["notes"].replace(f" {note}", "").removeprefix(note).strip()
        if labels[specimen_label(row)] > 1:
            row["notes"] = f'{row["notes"]} {note}'.strip()


def group_counts(records: list[dict[str, str]]) -> dict[str, int]:
    specimens = Counter(label for row in records if (label := specimen_label(row)))
    stems = Counter(row["accession"].rsplit(".", 1)[0] for row in records)
    raw = Counter(row["raw_sequence_sha256"] for row in records)
    its = Counter(row["its_sha256"] for row in records if row["its_sha256"])
    return dict(specimen_label_groups=len(specimens),
                repeated_specimen_label_groups=sum(n > 1 for n in specimens.values()),
                repeated_accession_stems=sum(n > 1 for n in stems.values()),
                raw_exact_groups=sum(n > 1 for n in raw.values()), provisional_its_groups=len(its),
                repeated_provisional_its_groups=sum(n > 1 for n in its.values()))
