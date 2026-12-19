"""Audit and extract nuclear ITS from the saved P03 archive, entirely offline."""

import re
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path

from Bio.Seq import reverse_complement
from Bio.SeqFeature import ExactPosition, SimpleLocation
from Bio.SeqRecord import SeqRecord

import config
from src.data.download_sequences import (
    UNITE_FIELDS, CollectionError, Species, candidate_exclusions, inspect_record, load_manifest,
    load_species, normalized_region_label, parse_record, read_table, sequence_hash,
)
from src.data.supplementary_collection import (
    REPLACEMENT_SPECIES_CATALOG, SELECTION_FIELDS, SUPPLEMENT_PATH, accession_stem,
)

DNA = frozenset("ACGT")
IUPAC_DNA = DNA | frozenset("RYSWKMBDHVN")
COMPONENT = re.compile(r"\bits[\s_-]*([12]|i{1,2})\b|\b5\s*[.,]\s*8\s*s\b", re.IGNORECASE)
FLANK = re.compile(r"\b(?:18s|ssu|small subunit|25s|26s|28s|lsu|large subunit)\b")
COMPONENTS = ("ITS1", "5.8S", "ITS2")
ARCHIVE_SIZE_PER_SPECIES = 50
APPROVED_CATEGORIES = {
    "Agaricus bisporus": "edible", "Pleurotus ostreatus": "edible", "Lentinula edodes": "edible",
    "Agaricus xanthodermus": "poisonous", "Amanita phalloides": "poisonous", "Amanita muscaria": "poisonous",
}
TAXON_EVIDENCE_FIELDS = ("accession", "decision", "reason", "evidence_url")
QC_REFERENCE_FIELDS = (
    "accession", "organism", "voucher", "original_accession", "role", "source_url", "profile_status",
    "extraction_method", "its_coordinates", "raw_sequence_sha256", "normalized_its_sha256", "note",
)
QC_REFERENCE_ROLES = frozenset({
    "qc_only", "archive_provenance", "parameter_tuning", "identification_library", "evaluation_query",
})
SPECIMEN_EVIDENCE_FIELDS = ("accession", "specimen_group", "evidence_url", "reason")
REFERENCE_EXCLUSION_FIELDS = ("accession", "species", "reason")
MUSCARIA_STUDY = "https://pubmed.ncbi.nlm.nih.gov/18547823/"
MAX_FLANK_JUNCTION_SHIFT_BP = 10


@dataclass(frozen=True)
class Interval:
    start: int
    end: int
    strand: int
    method: str
    evidence: str
    flank_start: int | None = None
    flank_end: int | None = None

    def extract(self, sequence: str) -> str:
        fragment = sequence[self.start:self.end]
        return str(reverse_complement(fragment)) if self.strand == -1 else fragment


@dataclass
class Candidate:
    row: dict[str, str]
    interval: Interval | None = None
    sequence: str = ""
    ambiguous_fraction: float | None = None
    its_hash: str = ""
    specimen_keys: set[str] = field(default_factory=set)
    specimen_group: str = ""
    specimen_independence: str = "uncertain"
    haplotype_group: str = ""
    leakage_group: str = ""
    status: str = "accepted"
    reasons: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    taxonomy: dict[str, str] = field(default_factory=dict)
    annotation_interval: Interval | None = None
    itsx_interval: Interval | None = None
    itsx_status: str = "not_run"
    itsx_components: tuple[str, ...] = ()
    method_comparison: str = ""
    boundary_decision: str = ""
    alternative_its_hashes: set[str] = field(default_factory=set)
    qc_reference_accessions: tuple[str, ...] = ()
    qc_reference_roles: tuple[str, ...] = ()
    qc_reference_match_type: str = ""
    specimen_evidence_url: str = ""
    specimen_evidence_reason: str = ""
    marker: str = "full"
    benchmark_scope: str = "active"

    @property
    def accession(self) -> str:
        return self.row["accession"]

    @property
    def species(self) -> str:
        return self.row["requested_species"]

    def flag(self, status: str, reason: str) -> None:
        self.reasons.append(reason)
        if status == "rejected" or self.status == "accepted":
            self.status = status


def active_species_catalog(data: Path, replacements: dict[str, str] | None = None) -> dict[str, str]:
    """Load the active species catalog and optionally apply an in-memory replacement preview."""
    active = {item.name: item.category for item in load_species(data / "species.csv")}
    for retired, replacement in (replacements or {}).items():
        if retired not in active:
            raise CollectionError(f"Retired species {retired} is not in the active catalog.")
        if replacement not in REPLACEMENT_SPECIES_CATALOG and replacement not in active:
            raise CollectionError(f"Replacement species {replacement} has no verified catalog entry.")
        del active[retired]
        active[replacement] = (REPLACEMENT_SPECIES_CATALOG[replacement]["category"]
                               if replacement in REPLACEMENT_SPECIES_CATALOG else active[replacement])
    return active


def apply_reference_exclusions(candidates: list[Candidate], ledger: Path) -> None:
    """Apply approved accession-version exclusions after extraction and grouping."""
    by_accession = {item.accession: item for item in candidates}
    seen = set()
    for row in read_table(ledger, REFERENCE_EXCLUSION_FIELDS):
        accession = row["accession"]
        item = by_accession.get(accession)
        if (
            item is None or accession in seen or item.species != row["species"]
            or not row["reason"].strip()
        ):
            raise CollectionError(f"Invalid or repeated reference exclusion for {accession}.")
        seen.add(accession)
        item.flag("rejected", row["reason"])


def read_archive(data: Path, plans: dict) -> list[tuple[dict[str, str], SeqRecord]]:
    """Require exact agreement among the frozen P03 selection, manifest and raw files."""
    # Validate data/species.csv syntax while preserving historical P03 archive integrity even after species replacement.
    load_species(data / "species.csv")
    historical_catalog = {name: Species(name, category) for name, category in APPROVED_CATEGORIES.items()}
    raw_dir = data / "raw" / "ncbi"
    manifest = load_manifest(raw_dir.parent / "manifest.csv")
    expected = {}
    for item in historical_catalog.values():
        plan = plans.get(f"approved|{item.name}|{ARCHIVE_SIZE_PER_SPECIES}|False")
        if plan is None:
            raise CollectionError(f"Saved approved selection missing for {item.name}.")
        masters = candidate_exclusions(plan["accessions"])
        if not masters.keys() <= plan.get("exclusions", {}).keys():
            raise CollectionError(f"Unrecorded project master exclusion for {item.name}.")
        selected = [acc for acc in plan["accessions"] if acc not in masters] + plan.get("replacements", [])
        if len(set(selected)) != ARCHIVE_SIZE_PER_SPECIES or expected.keys() & set(selected):
            raise CollectionError(f"Saved selection count or accession uniqueness failed for {item.name}.")
        expected.update(dict.fromkeys(selected, item))
    for label, available in (("manifest", set(manifest)), ("raw files", {p.stem for p in raw_dir.glob("*.gb")})):
        if available != expected.keys():
            missing = ", ".join(sorted(expected.keys() - available)) or "none"
            extra = ", ".join(sorted(available - expected.keys())) or "none"
            raise CollectionError(f"Saved selection and {label} differ. Missing: {missing}; extra: {extra}.")
    return [(manifest[accession], checked_record(raw_dir, manifest[accession], item))
            for accession, item in sorted(expected.items())]


def checked_record(raw_dir, row, species) -> SeqRecord:
    accession = row["accession"]
    try:
        raw = (raw_dir / f"{accession}.gb").read_bytes().decode("utf-8")
        record = parse_record(raw)
    except (CollectionError, OSError, UnicodeError) as error:
        raise CollectionError(f"{accession}: {error}") from error
    observed = inspect_record(record, raw, species, row["retrieved_at"])
    # Group notes and preliminary flags may have been augmented by P03.
    for key in ("accession", "requested_species", "reported_species", "category", "source_url", "length_bp",
                "file_sha256", "raw_sequence_sha256", "voucher_id", "isolate_id", "strain_id",
                "culture_collection", "collection_location", "collection_date", "reference", "region"):
        if row[key] != observed[key]:
            raise CollectionError(f"{accession}: raw record and manifest disagree on {key}.")
    if record.id != accession:
        raise CollectionError(f"{accession}: GenBank record reports {record.id}.")
    return record


def read_supplement(data: Path, archive: list[tuple[dict[str, str], SeqRecord]]
                    ) -> list[tuple[dict[str, str], SeqRecord]]:
    """Verify downloaded supplementary files separately from the frozen selection."""
    directory = data / "raw" / "supplementary"
    manifest = load_manifest(directory / "manifest.csv", SUPPLEMENT_PATH)
    if not manifest:
        raise CollectionError("No downloaded supplementary records are available.")
    entries = read_table(directory / "selection.csv", SELECTION_FIELDS)
    selections = {entry["accession"]: entry["species"] for entry in entries}
    catalog = {item.name: item for item in load_species(data / "species.csv")}
    for name, entry in REPLACEMENT_SPECIES_CATALOG.items():
        catalog.setdefault(name, Species(entry["species"], entry["category"]))
    blocked = {accession_stem(row["accession"]) for row, _ in archive}
    if (len(selections) != len(entries) or not manifest.keys() <= selections.keys()
            or set(manifest) != {path.stem for path in directory.glob("*.gb")}):
        raise CollectionError("Supplementary raw records, manifest and selection disagree.")
    records = []
    for accession, row in sorted(manifest.items()):
        species = selections[accession]
        stem = accession_stem(accession)
        if stem in blocked or species not in catalog:
            raise CollectionError(f"{accession}: repeated or unexpected supplementary accession.")
        blocked.add(stem)
        records.append((row, checked_record(directory, row, catalog[species])))
    return records


def feature_annotations(record: SeqRecord):
    for feature in record.features:
        if feature.type in {"rRNA", "misc_RNA", "misc_feature", "gene"}:
            label = normalized_region_label(" ".join(
                value for key in ("product", "note", "standard_name", "gene")
                for value in feature.qualifiers.get(key, ())))
            yield feature.location, label


def marker_names(label: str) -> set[str]:
    aliases = {"1": "ITS1", "i": "ITS1", "2": "ITS2", "ii": "ITS2", "": "5.8S"}
    return {aliases[marker.lower()] for marker in COMPONENT.findall(label)}


def single_interval(record: SeqRecord, partial: bool = False) -> tuple[Interval | None, str]:
    """Require adjacent, same-strand features or explicitly bounded rRNA flanks."""
    if partial:
        return None, "partial_its"
    features = defaultdict(set)
    aggregates = []
    for location, label in feature_annotations(record):
        markers = marker_names(label)
        if markers == set(COMPONENTS):
            aggregates.append(location)
            continue
        if not markers:
            if re.search(r"\b(?:18s|ssu|small subunit)\b", label):
                markers = {"SSU"}
            elif re.search(r"\b(?:25s|26s|28s|lsu|large subunit)\b", label):
                markers = {"LSU"}
        if len(markers) == 1:
            name = next(iter(markers))
            if (not isinstance(location, SimpleLocation) or location.ref or location.ref_db
                    or location.strand not in (1, -1)
                    or not isinstance(location.start, int) or not isinstance(location.end, int)):
                if name in COMPONENTS:
                    return None, "inconsistent_features"
                continue
            if name in COMPONENTS:
                if ("partial" in label or type(location.start) is not ExactPosition
                        or type(location.end) is not ExactPosition):
                    return None, "partial_its"
            features[name].add(location_key(location))
    parts = [features[name] for name in COMPONENTS]
    if any(len(items) > 1 for items in parts):
        return None, "inconsistent_features"
    if all(parts):
        parsed = [next(iter(items)) for items in parts]
        strand = parsed[0][2]
        genomic = parsed if strand == 1 else parsed[::-1]
        if (any(part[2] != strand for part in genomic)
                or any(left[1] != right[0] for left, right in zip(genomic, genomic[1:]))
                or any(not 0 <= part[0] < part[1] <= len(record) for part in genomic)):
            return None, "inconsistent_features"
        start, end = genomic[0][0], genomic[-1][1]
        annotated = "; ".join(f"{name} [{part[0]}:{part[1]})" for name, part in zip(COMPONENTS, parsed))
        return Interval(start, end, strand, "annotated_components", annotated), ""
    exact_aggregates = set()
    for location, label in feature_annotations(record):
        if (marker_names(label) == set(COMPONENTS) and re.search(r"\bcomplete\b", label) and "partial" not in label
                and not FLANK.search(label) and isinstance(location, SimpleLocation) and not location.ref
                and not location.ref_db and location.strand in (1, -1)
                and type(location.start) is ExactPosition and type(location.end) is ExactPosition
                and 0 <= location.start < location.end <= len(record)):
            exact_aggregates.add(location_key(location))
    # A single feature works only when it explicitly bounds the complete cassette itself.
    if len(exact_aggregates) == 1 and not any(parts):
        start, end, strand, _, _ = next(iter(exact_aggregates))
        return Interval(start, end, strand, "explicit_its_cassette",
                        "Exact single feature explicitly marking a complete ITS1–5.8S–ITS2 cassette."), ""
    if exact_aggregates:
        return None, "inconsistent_features"
    if len(features["SSU"]) == len(features["LSU"]) == len(features["5.8S"]) == 1:
        ssu, lsu, middle = (next(iter(features[name])) for name in ("SSU", "LSU", "5.8S"))
        left, right = (ssu, lsu) if ssu[2] == 1 else (lsu, ssu)
        start, end = left[1], right[0]
        strand = middle[2]
        spacers = [(start, middle[0], strand), (middle[1], end, strand)]
        if strand == -1:
            spacers.reverse()
        agrees = all(not found or next(iter(found))[:3] == expected
                     for found, expected in zip((parts[0], parts[2]), spacers))
        if (left[4] and right[3] and left[2] == right[2] == strand
                and 0 <= start < middle[0] < middle[1] < end <= len(record)
                and agrees and any(covers(location, start, end, strand) for location in aggregates)):
            evidence = f"Exact inward SSU/LSU edges [{start}:{end}) and 5.8S [{middle[0]}:{middle[1]})"
            return Interval(start, end, strand, "annotated_flank_edges", evidence), ""
    return None, "unresolved_boundaries"


def location_key(location: SimpleLocation) -> tuple[int, int, int, bool, bool]:
    return (int(location.start), int(location.end), location.strand,
            type(location.start) is ExactPosition, type(location.end) is ExactPosition)


def annotated_its2(record: SeqRecord) -> tuple[Interval | None, str]:
    """Evaluate annotation of ITS2 independently of partial ITS1 or whole ITS."""
    title = normalized_region_label(record.description)
    after_its2 = re.split(r";|\b(?:28s|26s|25s|lsu|large subunit)\b",
                         title.split("its2")[-1], maxsplit=1)[0]
    if "its2" in title and re.search(r"\bpartial\b", after_its2):
        return None, "partial_its2"
    spans = set()
    for location, label in feature_annotations(record):
        if marker_names(label) != {"ITS2"}:
            continue
        if not isinstance(location, SimpleLocation) or location.ref or location.ref_db:
            return None, "inconsistent_features"
        if ("partial" in label or type(location.start) is not ExactPosition
                or type(location.end) is not ExactPosition):
            return None, "partial_its2"
        if location.strand not in (1, -1) or not 0 <= location.start < location.end <= len(record):
            return None, "inconsistent_features"
        spans.add(location_key(location)[:3])
    if len(spans) == 1:
        start, end, strand = next(iter(spans))
        return Interval(start, end, strand, "annotated_its2", "Exact single ITS2 feature on a supported strand."), ""
    return None, "unresolved_boundaries" if not spans else "inconsistent_features"


def covers(location, start: int, end: int, strand: int) -> bool:
    return (isinstance(location, SimpleLocation) and not location.ref and not location.ref_db
            and location.strand == strand and isinstance(location.start, int) and isinstance(location.end, int)
            and int(location.start) <= start < end <= int(location.end))


def exact_anchor_interval(record: SeqRecord, anchors: dict[str, str]) -> Interval | None:
    """Transfer endpoints only from a unique full exact match inside a compatible feature."""
    raw = normalize(str(record.seq))
    features = list(feature_annotations(record))
    aggregate = [location for location, label in features if marker_names(label) == set(COMPONENTS)]
    # Individually annotated but incomplete components need direct review.
    if any(len(marker_names(label)) == 1 for _, label in features):
        return None
    matches = {}
    for accession, sequence in anchors.items():
        for strand, pattern in ((1, sequence), (-1, str(reverse_complement(sequence)))):
            start = raw.find(pattern)
            while start != -1:
                end = start + len(pattern)
                if any(covers(location, start, end, strand) for location in aggregate):
                    matches.setdefault((start, end, strand), accession)
                start = raw.find(pattern, start + 1)
    if len(matches) == 1:
        (start, end, strand), accession = next(iter(matches.items()))
        return Interval(start, end, strand, "exact_annotated_anchor",
                        f"Full exact match to {accession} inside a strand-compatible ITS aggregate feature.")
    return None


def normalize(sequence: str) -> str:
    return "".join(sequence.split()).upper()


def measure_quality(sequence: str) -> tuple[float | None, list[str]]:
    """Classify the extracted interval using the project's A/C/G/T FASTA contract."""
    if not sequence:
        return None, ["empty_its"]
    invalid = set(sequence) - IUPAC_DNA
    fraction = sum(base in IUPAC_DNA - DNA for base in sequence) / len(sequence)
    failures = []
    if invalid:
        failures.append("invalid_its_characters")
    if fraction > config.MAX_AMBIGUOUS_BASE_FRACTION:
        failures.append("ambiguous_its_bases")
    if ((config.MIN_SEQUENCE_LENGTH_BP is not None and len(sequence) < config.MIN_SEQUENCE_LENGTH_BP)
            or (config.MAX_SEQUENCE_LENGTH_BP is not None and len(sequence) > config.MAX_SEQUENCE_LENGTH_BP)):
        failures.append("its_length_outside_bounds")
    return fraction, failures


def specimen_keys(row: dict[str, str]) -> set[str]:
    """Use institutional or corroborated study identifiers across qualifier fields."""
    keys = set()
    for name in ("voucher_id", "culture_collection", "strain_id", "isolate_id"):
        for value in row.get(name, "").split(" | "):
            text = value.strip().casefold()
            observation = re.search(r"\b(?:inaturalist|inat)\s*[:#]?\s*([0-9]+)\b", text)
            catalogue = re.fullmatch(r"([a-z][a-z-]{1,11})[:\s-]+([a-z0-9][a-z0-9:.-]*\s*[0-9][a-z0-9.:-]*)", text)
            if observation:
                keys.add(f"inaturalist:{observation[1]}")
            elif catalogue and catalogue[1] not in {"isolate", "strain", "sample", "voucher"}:
                number = re.sub(r"[^a-z0-9]", "", catalogue[2])
                # Some GenBank vouchers repeat the collection code after the colon.
                number = number.removeprefix(catalogue[1]) if number.startswith(catalogue[1]) else number
                keys.add(f"{catalogue[1]}:{number}")
            elif re.fullmatch(r"([a-z]\.\s*(?:[a-z]\.\s*)?[a-z]{2,15})\s+([0-9][a-z0-9.-]*)", text):
                study = row.get("reference", "").strip().casefold()
                if study and study not in {"direct submission", "unpublished"}:
                    collector_code = re.sub(r"\s+", "", text)
                    keys.add(f"study:{study}:{collector_code}")
            elif re.fullmatch(r"[a-z]{1,10}[-.]?\d+[a-z]?(?:[-.][a-z0-9]+)*", text):
                study = row.get("reference", "").strip().casefold()
                if not study or study in {"direct submission", "unpublished"}:
                    continue
                if re.search(r"\d{2,}", text):
                    keys.add(f"study:{study}:{text}")
                elif name == "voucher_id" and row.get("collection_location") and row.get("collection_date"):
                    location = row["collection_location"].casefold()
                    keys.add(f'study:{study}:{text}:{location}:{row["collection_date"].casefold()}')
    return keys


def taxonomy_decision(row: dict[str, str], evidence: dict[str, str], link: dict[str, str]) -> dict[str, str]:
    species = row["requested_species"]
    submitted = row["reported_species"]
    label = link.get("sh_taxon_label", "")
    decision = evidence.get("decision", "submitted_label")
    reason = evidence.get("reason", "Submitted organism matches the approved catalog label.")
    source = evidence.get("evidence_url", row["source_url"])
    if submitted != species:
        decision, reason = "hold", "Submitted organism differs from the approved label."
    elif label and label != species and decision != "resolved_sh_conflict":
        decision = "hold"
        if not evidence:
            reason = "UNITE SH label requires voucher-backed review."
    elif species == "Amanita muscaria" and decision not in {"supported", "resolved_sh_conflict"}:
        decision = "hold"
        if not evidence:
            reason, source = "No verified narrow-lineage voucher assignment.", MUSCARIA_STUDY
    return dict(accession=row["accession"], species=species, submitted_species=submitted,
                decision=decision, reason=reason, evidence_url=source, genbank_url=row["source_url"],
                voucher_id=row["voucher_id"], isolate_id=row["isolate_id"], strain_id=row["strain_id"],
                culture_collection=row["culture_collection"], location=row["collection_location"],
                study=row["reference"], unite_sh=link.get("species_hypothesis", ""),
                unite_label=label, unite_url=link.get("source_url", ""))


def shared_groups(candidates: list[Candidate], keys) -> dict[str, list[Candidate]]:
    """Connect candidates transitively whenever they share a nonempty key."""
    root = {item.accession: item.accession for item in candidates}
    first = {}

    def find(accession: str) -> str:
        while accession != root[accession]:
            accession = root[accession]
        return accession

    for item in candidates:
        for key in sorted(keys(item)):
            earlier = first.setdefault(key, item.accession)
            a, b = sorted((find(earlier), find(item.accession)))
            root[b] = a
    groups = defaultdict(list)
    for item in candidates:
        groups[find(item.accession)].append(item)
    return dict(groups)


def group_candidates(candidates: list[Candidate]) -> None:
    """Assign separate specimen groups, haplotype groups, and legacy leakage groups."""
    def specimen_link_keys(item: Candidate) -> set[str]:
        if not item.specimen_keys:
            return set()
        return item.specimen_keys | {f"accession:{item.accession.split('.')[0]}"}

    def haplotype_link_keys(item: Candidate) -> set[str]:
        if not item.its_hash:
            return set()
        return {digest for digest in ({item.its_hash} | item.alternative_its_hashes) if digest}

    def leakage_keys(item: Candidate) -> set[str]:
        keys = item.specimen_keys | {f"accession:{item.accession.split('.')[0]}"}
        if item.its_hash:
            keys.add(f"its:{item.its_hash}")
        keys.update(f"its:{digest}" for digest in item.alternative_its_hashes)
        return keys

    for item in candidates:
        item.specimen_independence = "verified" if item.specimen_keys else "uncertain"
        item.specimen_group = ""
        item.haplotype_group = ""

    # 1. Biological specimen groups (verified specimens only; uncertain records stay unassigned).
    verified = [item for item in candidates if item.specimen_keys]
    for group, members in shared_groups(verified, specimen_link_keys).items():
        conflicting = len({item.species for item in members}) > 1
        for item in members:
            item.specimen_group = group
            if conflicting:
                item.flag("review", "conflicting_labels_in_specimen_group")

    # 2. Haplotype groups (identical normalized ITS sequences, plus boundary-standardized equivalents).
    with_its = [item for item in candidates if item.its_hash]
    for _, members in shared_groups(with_its, haplotype_link_keys).items():
        canonical_hash = min(item.its_hash for item in members)
        haplotype_id = f"hap_{canonical_hash[:12]}"
        conflicting = len({item.species for item in members}) > 1
        for item in members:
            item.haplotype_group = haplotype_id
            if conflicting:
                item.flag("review", "conflicting_labels_in_haplotype_group")

    # 3. Legacy P04-R2 transitive leakage groups preserved for historical comparison and split checks.
    for group, members in shared_groups(candidates, leakage_keys).items():
        conflicting = len({item.species for item in members}) > 1
        for item in members:
            item.leakage_group = group
            if conflicting:
                item.flag("review", "conflicting_labels_in_leakage_group")

    # A documented, unresolved discordant SH is also relevant to any exact copies of that ITS or raw record.
    contested = [item for item in candidates
                 if item.taxonomy.get("decision") == "hold"
                 and item.taxonomy.get("unite_label") not in ("", None, "Agaricomycetes", item.species)]
    contested_its = {digest for item in contested for digest in ({item.its_hash} | item.alternative_its_hashes)
                     if digest}
    contested_raw = {item.row["raw_sequence_sha256"] for item in contested}
    contested_ids = {item.accession for item in contested}
    raw_labels = defaultdict(set)
    for item in candidates:
        raw_labels[item.row["raw_sequence_sha256"]].add(item.species)
    for item in candidates:
        if len(raw_labels[item.row["raw_sequence_sha256"]]) > 1:
            item.flag("review", "identical_raw_with_conflicting_labels")
        if item.accession not in contested_ids and (({item.its_hash} | item.alternative_its_hashes) & contested_its
                                                  or item.row["raw_sequence_sha256"] in contested_raw):
            item.flag("review", "exact_match_to_taxonomy_hold")


def is_supported_flank_variation(annotation: Interval, profile: Interval) -> tuple[bool, str]:
    """Check whether an annotation/ITSx boundary difference is strictly a validated rRNA flank shift."""
    if annotation.strand != profile.strand:
        return False, "Strand disagreement between GenBank annotation and ITSx profile."
    if profile.flank_start is None or profile.flank_end is None:
        return False, "ITSx profile lacks validated flanking rRNA coordinates for standardization."
    if annotation.start > profile.start or annotation.end < profile.end:
        return False, "GenBank annotation does not cover the full ITSx-validated marker interval."
    if annotation.start < profile.flank_start or annotation.end > profile.flank_end:
        return False, "GenBank annotation extends beyond ITSx-validated flanking rRNA boundaries."

    left_shift = profile.start - annotation.start
    right_shift = annotation.end - profile.end
    left_flank = profile.start - profile.flank_start
    right_flank = profile.flank_end - profile.end

    # Map genomic left/right shifts to biological 5' (SSU) and 3' (LSU) flanks.
    if profile.strand == 1:
        five_shift, three_shift = left_shift, right_shift
        five_flank, three_flank = left_flank, right_flank
    else:
        five_shift, three_shift = right_shift, left_shift
        five_flank, three_flank = right_flank, left_flank

    for shift, flank, end_name in ((five_shift, five_flank, "5' SSU"), (three_shift, three_flank, "3' LSU")):
        if shift == 0:
            continue
        if flank <= shift or shift > MAX_FLANK_JUNCTION_SHIFT_BP or shift * 2 >= flank:
            return (
                False,
                f"Annotation {end_name} overhang ({shift} bp of {flank} bp flank) exceeds a local junction convention shift.",
            )

    parts = []
    if five_shift:
        parts.append(f"{five_shift} bp into ITSx-validated 5' SSU flank ({five_flank} bp)")
    if three_shift:
        parts.append(f"{three_shift} bp into ITSx-validated 3' LSU flank ({three_flank} bp)")
    detail = (
        "Standardized to validated ITSx coordinates: same strand, complete marker covered, "
        "and GenBank annotation extends " + " and ".join(parts) + "."
    )
    return True, detail


def reconcile_boundary_decision(annotation: Interval | None, profile: Interval | None,
                                reason: str, itsx_status: str) -> tuple[Interval | None, str, str, str]:
    """Reconcile GenBank annotation and validated ITSx coordinates with explicit justification."""
    if reason in {"partial_its", "partial_its2"}:
        cmp_label = "profile_conflicts_with_partial_annotation" if profile else "partial_annotation"
        return None, reason, cmp_label, "Explicit partial annotation excludes the record."
    if itsx_status in {"possible_chimera", "inconsistent_profile_outputs"}:
        return None, f"itsx_{itsx_status}", "profile_requires_review", f"ITSx reported {itsx_status}."
    if profile and reason == "inconsistent_features":
        return None, reason, "profile_conflicts_with_features", "GenBank component features are internally inconsistent."
    if annotation and profile:
        if (annotation.start, annotation.end, annotation.strand) == (profile.start, profile.end, profile.strand):
            return annotation, "", "agreement", "GenBank annotation and ITSx coordinates agree exactly."
        supported, detail = is_supported_flank_variation(annotation, profile)
        if supported:
            return profile, "", "standardized_to_itsx_flank", detail
        return None, "extraction_methods_disagree", "boundary_or_strand_disagreement", detail
    if profile:
        return profile, "", "itsx_only", "Validated ITSx profile coordinates selected (no standalone GenBank boundaries)."
    if annotation:
        return annotation, "", "annotation_only", "GenBank annotation selected (no complete ITSx profile call)."
    return None, reason, "no_valid_interval", "Neither GenBank annotation nor ITSx supplied a complete interval."


def reconcile_methods(annotation: Interval | None, profile: Interval | None,
                      reason: str, itsx_status: str) -> tuple[Interval | None, str, str]:
    """Keep the 3-tuple reconciliation interface used by callers and unit tests."""
    interval, final_reason, comparison, _ = reconcile_boundary_decision(annotation, profile, reason, itsx_status)
    return interval, final_reason, comparison


def reference_specimen_keys(row: dict[str, str]) -> set[str]:
    """Extract normalized institutional specimen keys from an external QC reference row."""
    voucher = row.get("voucher", "").strip()
    if not voucher:
        return set()
    keys = set()
    for part in re.split(r"\s*/\s*|\s*\|\s*", voucher):
        token = part.strip()
        if not token:
            continue
        keys.update(specimen_keys({"voucher_id": token}))
        compact = re.fullmatch(r"([a-z]{2,10})([0-9][a-z0-9.-]*)", token.casefold())
        if compact and compact[1] not in {"isolate", "strain", "sample", "voucher"}:
            keys.add(f"{compact[1]}:{re.sub(r'[^a-z0-9]', '', compact[2])}")
    return keys


def hold_qc_reference_overlaps(candidates: list[Candidate], path: Path) -> None:
    """Apply role-aware overlap checks for external QC, tuning, and provenance references."""
    if not path.exists():
        return
    accession_refs: dict[str, list[tuple[str, str]]] = defaultdict(list)
    specimen_refs: dict[str, list[tuple[str, str]]] = defaultdict(list)
    barcode_refs: dict[tuple[str, str], list[tuple[str, str]]] = defaultdict(list)
    for row in read_table(path, QC_REFERENCE_FIELDS):
        role = row["role"]
        if role not in QC_REFERENCE_ROLES:
            raise CollectionError(f'{row["accession"]}: unknown role in QC reference table.')
        if role == "archive_provenance":
            continue
        entry = (row["accession"], role)
        for accession in (row["accession"], row["original_accession"]):
            if accession:
                accession_refs[accession.split(".")[0]].append(entry)
        for key in reference_specimen_keys(row):
            specimen_refs[key].append(entry)
        for kind in ("raw_sequence_sha256", "normalized_its_sha256"):
            if row[kind]:
                barcode_refs[(kind, row[kind])].append(entry)

    # Propagate same-specimen aliases across a verified specimen group, and tuning overlaps across leakage groups.
    specimen_alias_by_group: dict[str, set[tuple[str, str]]] = defaultdict(set)
    tuning_by_leakage: dict[str, set[tuple[str, str]]] = defaultdict(set)
    direct_alias: dict[str, set[tuple[str, str]]] = defaultdict(set)
    direct_barcode: dict[str, set[tuple[str, str]]] = defaultdict(set)

    for item in candidates:
        stem = item.accession.split(".")[0]
        aliases = set(accession_refs.get(stem, ()))
        for key in item.specimen_keys:
            aliases.update(specimen_refs.get(key, ()))
        if aliases:
            direct_alias[item.accession].update(aliases)
            if item.specimen_group:
                specimen_alias_by_group[item.specimen_group].update(aliases)

        barcodes = set(barcode_refs.get(("raw_sequence_sha256", item.row["raw_sequence_sha256"]), ()))
        for digest in {item.its_hash} | item.alternative_its_hashes:
            if digest:
                barcodes.update(barcode_refs.get(("normalized_its_sha256", digest), ()))
        if barcodes:
            direct_barcode[item.accession].update(barcodes)
            tuning_hits = {hit for hit in barcodes if hit[1] == "parameter_tuning"}
            if tuning_hits and item.leakage_group:
                tuning_by_leakage[item.leakage_group].update(tuning_hits)

    for item in candidates:
        alias_hits = set(direct_alias.get(item.accession, ()))
        if item.specimen_group:
            alias_hits.update(specimen_alias_by_group.get(item.specimen_group, ()))
        tuning_hits = set(tuning_by_leakage.get(item.leakage_group, ())) if item.leakage_group else set()
        barcode_hits = set(direct_barcode.get(item.accession, ()))
        all_hits = alias_hits | tuning_hits | barcode_hits
        if not all_hits:
            continue
        item.qc_reference_accessions = tuple(sorted({acc for acc, _ in all_hits}))
        item.qc_reference_roles = tuple(sorted({role for _, role in all_hits}))
        if alias_hits:
            item.qc_reference_match_type = "same_specimen_alias"
            item.flag("review", "external_qc_same_specimen_overlap")
        elif tuning_hits:
            item.qc_reference_match_type = "parameter_tuning_overlap"
            item.flag("review", "parameter_tuning_reference_overlap")
        else:
            item.qc_reference_match_type = "qc_only_barcode_match"
            if "qc_only_barcode_match" not in item.warnings:
                item.warnings.append("qc_only_barcode_match")


def audit_archive(data: Path, plans: dict, itsx_prefix: Path | None = None, marker: str = "full",
                  records: list[tuple[dict[str, str], SeqRecord]] | None = None,
                  active_species: set[str] | None = None) -> list[Candidate]:
    if marker not in {"full", "its2"}:
        raise CollectionError(f"Unknown marker: {marker}.")
    records = read_archive(data, plans) if records is None else records
    active_set = (set(active_species) if active_species is not None
                  else {item.name for item in load_species(data / "species.csv")})
    specimen_evidence = {}
    path = data / "its_specimen_evidence.csv"
    if path.exists():
        for entry in read_table(path, SPECIMEN_EVIDENCE_FIELDS):
            accession = entry["accession"]
            if (accession in specimen_evidence or not entry["specimen_group"] or not entry["reason"]
                    or not entry["evidence_url"].startswith("https://")):
                raise CollectionError(f"Invalid or repeated specimen evidence for {accession}.")
            specimen_evidence[accession] = entry
    evidence = {}
    for entry in read_table(data / "its_taxonomy_evidence.csv", TAXON_EVIDENCE_FIELDS):
        accession = entry["accession"]
        if (accession in evidence or entry["decision"] not in {"hold", "supported", "resolved_sh_conflict"}
                or not entry["reason"] or not entry["evidence_url"].startswith("https://")):
            raise CollectionError(f"Invalid or repeated taxonomy evidence for {accession}.")
        evidence[accession] = entry
    if evidence.keys() - {record.id for _, record in records}:
        raise CollectionError("Taxonomy evidence contains accessions outside the saved archive.")
    links = {(row["species"], row["linked_accession"]): row
             for row in read_table(data / "raw" / "unite" / "verification.csv", UNITE_FIELDS)}
    profiles = {}
    if itsx_prefix:
        from src.data.itsx import read_itsx

        profiles = read_itsx(itsx_prefix, {record.id: normalize(str(record.seq)) for _, record in records}, marker)
    intervals = {}
    anchors = defaultdict(dict)
    for row, record in records:
        interval, reason = single_interval(record, row["region"] == "partial")
        intervals[record.id] = (interval, reason)
        if interval:
            sequence = interval.extract(normalize(str(record.seq)))
            if sequence and set(sequence) <= DNA and row["requested_species"] == row["reported_species"]:
                anchors[row["requested_species"]][record.id] = sequence

    candidates = []
    for row, record in records:
        item = Candidate(row, marker=marker,
                         benchmark_scope="active" if row["requested_species"] in active_set else "historical_inactive")
        interval, reason = intervals[record.id]
        raw = normalize(str(record.seq))
        if reason == "unresolved_boundaries" and row["region"] == "likely_complete":
            interval = exact_anchor_interval(record, anchors[item.species])
        full_annotation = interval
        if marker == "its2":
            interval, reason = annotated_its2(record)
        item.annotation_interval = interval
        item.itsx_interval, item.itsx_status, item.itsx_components = profiles.get(record.id, (None, "not_run", ()))
        interval, reason, item.method_comparison, item.boundary_decision = reconcile_boundary_decision(
            item.annotation_interval, item.itsx_interval, reason, item.itsx_status)
        if (marker == "its2" and interval and full_annotation
                and full_annotation.strand == interval.strand
                and (full_annotation.end if interval.strand == 1 else full_annotation.start)
                != (interval.end if interval.strand == 1 else interval.start)):
            other_start, other_end = ((interval.start, full_annotation.end) if interval.strand == 1
                                      else (full_annotation.start, interval.end))
            alternative = (Interval(other_start, other_end, interval.strand, "annotated_lsu_edge", "")
                           if other_start < other_end else None)
            supported, detail = (is_supported_flank_variation(alternative, interval)
                                 if alternative and interval.method == "itsx_profile"
                                 else (False, "Competing LSU boundary could not be standardized to validated ITSx flanks."))
            if supported and alternative:
                item.method_comparison = "standardized_to_itsx_flank"
                item.boundary_decision = detail
                alt_seq = alternative.extract(raw)
                if alt_seq and set(alt_seq) <= DNA:
                    item.alternative_its_hashes.add(sequence_hash(alt_seq))
            else:
                reason = "its2_lsu_boundary_disagreement"
                item.method_comparison = "boundary_or_strand_disagreement"
                item.boundary_decision = detail
                if alternative:
                    for candidate_interval in (interval, alternative):
                        sequence = candidate_interval.extract(raw)
                        if sequence and set(sequence) <= DNA:
                            item.alternative_its_hashes.add(sequence_hash(sequence))
                interval = None
        if item.annotation_interval and item.itsx_interval and (
                not interval or item.method_comparison == "standardized_to_itsx_flank"):
            for alternative in (item.annotation_interval, item.itsx_interval):
                sequence = alternative.extract(raw)
                if sequence and set(sequence) <= DNA:
                    item.alternative_its_hashes.add(sequence_hash(sequence))
        item.interval = interval
        if interval:
            item.sequence = interval.extract(raw)
            item.ambiguous_fraction, failures = measure_quality(item.sequence)
            for failure in failures:
                item.flag("rejected", failure)
            if item.sequence and set(item.sequence) <= DNA:
                item.its_hash = sequence_hash(item.sequence)
            if set(raw[:interval.start] + raw[interval.end:]) - DNA:
                item.warnings.append("non_acgt_outside_its")
        else:
            item.flag("rejected" if reason in {"partial_its", "partial_its2"} else "review", reason)
        item.specimen_keys = specimen_keys(row)
        if specimen := specimen_evidence.get(item.accession):
            item.specimen_keys.add(specimen["specimen_group"])
            item.specimen_evidence_url = specimen["evidence_url"]
            item.specimen_evidence_reason = specimen["reason"]
        item.specimen_independence = "verified" if item.specimen_keys else "uncertain"
        if not item.specimen_keys:
            item.flag("review", "specimen_provenance_unresolved")
        item.taxonomy = taxonomy_decision(row, evidence.get(record.id, {}),
                                          links.get((item.species, record.id.split(".")[0]), {}))
        if item.taxonomy["decision"] == "hold":
            item.flag("review", "taxonomy_hold")
        candidates.append(item)
    group_candidates(candidates)
    reference_path = data / ("its_qc_references.csv" if marker == "full" else "its2_qc_references.csv")
    if marker == "its2" and not reference_path.exists() and (data / "its_qc_references.csv").exists():
        raise CollectionError("The ITS2 audit requires the marker-specific QC reference overlap ledger.")
    hold_qc_reference_overlaps(candidates, reference_path)
    return candidates
