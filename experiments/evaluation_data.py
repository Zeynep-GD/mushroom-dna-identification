"""Queries and match evidence for evaluation v2 (see docs/evaluation_v2.md).

Alignments are computed once per distinct (query, reference) sequence pair; each
query then selects the references it is allowed to see.
"""

import csv
import tempfile
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

from Bio import SeqIO

import config
from src.data.fasta_reader import load_reference_records
from src.evaluation.benchmark import load_folds, make_fragment
from src.identification.blast_adapter import (
    bit_score_margin, build_database, rank_blast_species, search_database,
)
from src.identification.species_identifier import ALIGNERS

METHODS = ("nw", "sw", "blastn")
PERCENTS = (25, 50, 75)
LENGTHS = (50, 75, 100, 125, 150, 175, 200, 250, 300, 400, 500)


@dataclass
class Query:
    query_id: str
    record_id: str  # parent record; fragments of one record are not independent
    species: str
    group: str  # haplotype or specimen group, the unit of weighting and resampling
    source: str  # "known", "removed" or "outsider"
    kind: str  # "full", "frag25", "frag50", "frag75", "bp" or "real"
    sequence: str
    reference_ids: frozenset = field(default_factory=frozenset)

    @property
    def stratum(self) -> str:
        return self.kind if self.source == "known" else f"{self.source}:{self.kind}"


@dataclass
class Evidence:
    species: str | None
    identity_pct: float = 0.0
    query_coverage_pct: float = 0.0
    margin: float = 0.0
    single_species: bool = False


def cut(sequence: str, length: int, position: str) -> str:
    start = {"start": 0, "middle": (len(sequence) - length) // 2, "end": len(sequence) - length}[position]
    return sequence[start : start + length]


def pieces(record_id: str, sequence: str) -> list[tuple[str, str, str]]:
    """(name, kind, sequence) for the full record and all its fragments."""
    result = [("full", "full", sequence)]
    for percent in PERCENTS:
        length = round(len(sequence) * percent / 100)
        result += [(f"{percent}-{p}", f"frag{percent}", cut(sequence, length, p))
                   for p in ("start", "middle", "end")]
        record = type("Record", (), {"sequence_id": record_id, "sequence": sequence})
        result.append((f"{percent}-seeded", f"frag{percent}", make_fragment(record, percent)[1]))
    for length in LENGTHS:
        if length < len(sequence):
            result += [(f"{length}bp-{p}", "bp", cut(sequence, length, p))
                       for p in ("start", "middle", "end")]
    return result


def read_csv(path: Path) -> list[dict]:
    with open(path, encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def calibration_queries() -> tuple[list[Query], dict[str, int]]:
    """Build the calibration queries. Returns them with counts of unusable records."""
    records = load_reference_records()
    by_id = {r.sequence_id: r for r in records}
    everything = frozenset(by_id)
    qc = read_csv(config.PROCESSED_DATA_DIR / "qc_log_with_supplement.csv")
    qc_by_id = {row["sequence_id"]: row for row in qc}
    queries = []
    for fold in load_folds("loho"):
        record = by_id[fold.query_id]
        group = qc_by_id.get(record.sequence_id, {}).get("haplotype_group") or record.sequence
        removed = frozenset(i for i, r in by_id.items() if r.species != record.species)
        for name, kind, sequence in pieces(record.sequence_id, record.sequence):
            for source, references in (("known", frozenset(fold.reference_ids)), ("removed", removed)):
                queries.append(Query(f"{record.sequence_id}|{name}|{source}", record.sequence_id,
                                     record.species, group, source, kind, sequence, references))

    manifest = {}
    for name in ("manifest.csv", "supplementary/manifest.csv"):
        manifest.update({r["sequence_id"]: r for r in read_csv(config.RAW_DATA_DIR / name)})
    library_species = {r.species for r in records}
    skipped = {"ambiguous bases": 0}
    for row in qc:
        sequence_id, species = row["sequence_id"], row["species"]
        if sequence_id in by_id:
            continue
        partial = row["reason"].startswith("partial_its")
        outsider = species not in library_species
        if outsider and species not in ("Amanita muscaria", "Chlorophyllum molybdites"):
            continue
        if not outsider and not partial:
            continue
        sequence = str(SeqIO.read(config.PROJECT_ROOT / manifest[sequence_id]["raw_file"], "genbank").seq).upper()
        extracted = bool(row["its_start_0based"]) and row["original_strand"] == "1"
        if extracted:
            sequence = sequence[int(row["its_start_0based"]) : int(row["its_end_exclusive"])]
        if set(sequence) - set("ACGT"):
            skipped["ambiguous bases"] += 1
            continue
        group = row["specimen_group"] or sequence_id
        if outsider:
            if partial or not extracted:
                named = [("full", "real", sequence)]
            else:
                named = pieces(sequence_id, sequence)
            for name, kind, piece in named:
                queries.append(Query(f"{sequence_id}|{name}", sequence_id, species, group,
                                     "outsider", kind, piece, everything))
        else:
            allowed = frozenset(i for i in by_id if qc_by_id.get(i, {}).get("specimen_group") != group)
            removed = frozenset(i for i, r in by_id.items() if r.species != species)
            for source, references in (("known", allowed), ("removed", removed)):
                queries.append(Query(f"{sequence_id}|real|{source}", sequence_id, species, group,
                                     source, "real", sequence, references))
    return queries, skipped


def _align(job: tuple[str, str, list[str]]) -> tuple[str, str, list[tuple]]:
    algorithm, query, references = job
    rows = []
    for reference in references:
        a = ALIGNERS[algorithm](query, reference, config.DEFAULT_SCORING)
        rows.append((a.identity_pct, a.query_coverage_pct, a.score))
    return algorithm, query, rows


class Matcher:
    """Turns queries into leading-hit evidence for NW, SW and BLAST+."""

    def __init__(self, records, sequences: list[str]):
        self.records = sorted(records, key=lambda r: r.sequence_id)
        references = sorted({r.sequence for r in self.records})
        unique = sorted(set(sequences))
        jobs = [(algorithm, query, references) for algorithm in ALIGNERS for query in unique]
        self.table = {}
        with ProcessPoolExecutor() as pool:
            for done, (algorithm, query, rows) in enumerate(pool.map(_align, jobs, chunksize=8), 1):
                self.table[algorithm, query] = dict(zip(references, rows))
                if done % 1000 == 0:
                    print(f"  aligned {done}/{len(jobs)} query jobs", flush=True)
        names = {sequence: f"q{index}" for index, sequence in enumerate(unique)}
        with tempfile.TemporaryDirectory() as folder:
            database = build_database(self.records, Path(folder))
            hits = search_database({name: sequence for sequence, name in names.items()}, database)
        self.hits = {sequence: hits[name] for sequence, name in names.items()}

    def evidence(self, method: str, sequence: str, reference_ids: frozenset) -> Evidence:
        if method == "blastn":
            ranked = rank_blast_species([h for h in self.hits[sequence] if h.sequence_id in reference_ids])
            if not ranked:
                return Evidence(None)
            best = ranked[0]
            return Evidence(best.species, best.identity_pct, best.query_coverage_pct,
                            bit_score_margin(ranked), len(ranked) == 1)
        row = self.table[method, sequence]
        matches = []
        for record in self.records:
            if record.sequence_id in reference_ids:
                identity, coverage, score = row[record.sequence]
                matches.append((-(identity * coverage / 100), -score, record.sequence_id,
                                record.species, identity, coverage))
        matches.sort()
        best = matches[0]
        rival = next((m for m in matches if m[3] != best[3]), None)
        margin = float("inf") if rival is None else rival[0] - best[0]
        return Evidence(best[3], best[4], best[5], margin, rival is None)
