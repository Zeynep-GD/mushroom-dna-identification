"""Local NCBI BLAST+ search as an external comparison method (P14, local part).

BLAST+ is a separate program. Put its ``bin`` folder on ``PATH`` or store the
folder in the environment variable ``BLAST_BIN``. Nothing is sent to NCBI.
"""

import os
import shutil
import subprocess
import time
from dataclasses import dataclass
from pathlib import Path

from src.identification.species_identifier import IDENTIFIED, UNKNOWN, decide_status
from src.models import ReferenceRecord

DATABASE_NAME = "references"
# Word size 11 ("-task blastn") suits moderately similar sequences better than
# the default megablast. Only the plus strand is searched and low-complexity
# regions stay unmasked, so all methods compare the same bases.
BLASTN_OPTIONS = ["-task", "blastn", "-strand", "plus", "-dust", "no", "-evalue", "10",
                  "-max_target_seqs", "5000", "-num_threads", "1"]  # fmt: skip
# A search of this small library takes well under a second.
BLAST_TIMEOUT_SECONDS = 120
OUTPUT_FIELDS = "qseqid sseqid nident length qstart qend slen sstart send evalue bitscore"


class BlastError(RuntimeError):
    """BLAST+ is missing or a BLAST+ command failed."""


@dataclass
class BlastDatabase:
    """A database folder together with the references stored in it."""

    directory: Path
    references: dict[str, ReferenceRecord]
    build_ms: float


@dataclass
class BlastHit:
    """The best local match (HSP) between a query and one reference.

    Coordinates are zero-based and half-open, as in ``AlignmentResult``.
    """

    sequence_id: str
    species: str
    category: str
    identity_pct: float
    query_coverage_pct: float
    reference_coverage_pct: float
    bit_score: float
    evalue: float
    query_start: int
    query_end: int
    reference_start: int
    reference_end: int


@dataclass
class BlastIdentification:
    """Same outcome as ``IdentificationResult``, with BLAST hits as evidence."""

    status: str
    predicted_species: str | None
    hits: list[BlastHit]  # One best hit per species, in ranked order.


def find_program(name: str) -> str:
    """Return the path of a BLAST+ program or raise a clear error."""
    folder = os.environ.get("BLAST_BIN")
    path = shutil.which(name, path=folder) if folder else shutil.which(name)
    if path is None:
        raise BlastError(
            f"{name} was not found. Install NCBI BLAST+ and add its bin folder to PATH "
            "or set the BLAST_BIN environment variable to that folder."
        )
    return path


def run_program(name: str, arguments: list[str], directory: Path, text: str) -> str:
    """Run a BLAST+ program inside ``directory`` and return its output.

    Files are named relative to ``directory`` because BLAST+ splits database
    paths at spaces.
    """
    environment = {**os.environ, "BLAST_USAGE_REPORT": "false"}
    environment.pop("BLASTDB", None)  # never fall back to a database elsewhere
    try:
        completed = subprocess.run(
            [find_program(name), *arguments],
            cwd=directory,
            input=text,
            capture_output=True,
            encoding="utf-8",
            errors="replace",
            env=environment,
            timeout=BLAST_TIMEOUT_SECONDS,
        )
    except subprocess.TimeoutExpired as error:
        raise BlastError(f"{name} did not finish within {BLAST_TIMEOUT_SECONDS} seconds.") from error
    if completed.returncode != 0:
        raise BlastError(f"{name} failed: {completed.stderr.strip()}")
    return completed.stdout


def blast_version() -> str:
    """Return the version line of ``blastn``, for example ``blastn: 2.17.0+``."""
    return run_program("blastn", ["-version"], Path.cwd(), "").splitlines()[0]


def to_fasta(sequences: dict[str, str]) -> str:
    """Format sequences as FASTA. BLAST+ ends an identifier at the first space."""
    for name in sequences:
        if not name or any(character.isspace() for character in name):
            raise ValueError(f"sequence identifiers must not be empty or contain spaces: {name!r}")
    return "".join(f">{name}\n{sequence}\n" for name, sequence in sequences.items())


def build_database(references: list[ReferenceRecord], directory: Path) -> BlastDatabase:
    """Create a nucleotide database that contains exactly the given references.

    ``makeblastdb`` 2.17.0 writes a correct database in a folder whose path has
    a space, but its own final check then fails. The stored identifiers are
    therefore read back, and they decide whether the build succeeded.
    """
    if not references:
        raise ValueError("at least one reference is required")
    by_id = {record.sequence_id: record for record in references}
    if len(by_id) != len(references):
        raise ValueError("reference sequence_ids must be unique")
    fasta = to_fasta({name: record.sequence for name, record in by_id.items()})
    started = time.perf_counter()
    build_error = None
    try:
        run_program(
            "makeblastdb",
            ["-in", "-", "-dbtype", "nucl", "-title", DATABASE_NAME, "-out", DATABASE_NAME],
            directory,
            fasta,
        )
    except BlastError as error:
        build_error = error
    build_ms = 1000 * (time.perf_counter() - started)

    try:
        stored = stored_identifiers(directory)
    except BlastError as error:
        raise build_error or error
    if sorted(stored) != sorted(by_id):
        raise build_error or BlastError("the BLAST database does not match the references")
    return BlastDatabase(directory, by_id, build_ms)


def stored_identifiers(directory: Path) -> list[str]:
    """Return the sequence identifiers stored in the database."""
    arguments = ["-db", DATABASE_NAME, "-entry", "all", "-outfmt", "%t"]
    return run_program("blastdbcmd", arguments, directory, "").split()


def search_database(queries: dict[str, str], database: BlastDatabase) -> dict[str, list[BlastHit]]:
    """Search all queries and keep the best HSP for each query and reference.

    The best HSP has the highest bit score. A query without hits gets an empty
    list.
    """
    output = run_program(
        "blastn",
        ["-db", DATABASE_NAME, "-outfmt", f"6 {OUTPUT_FIELDS}", *BLASTN_OPTIONS],
        database.directory,
        to_fasta(queries),
    )
    best: dict[str, dict[str, BlastHit]] = {name: {} for name in queries}
    for line in output.splitlines():
        row = dict(zip(OUTPUT_FIELDS.split(), line.split("\t")))
        reference = database.references[row["sseqid"]]
        query_start, query_end = int(row["qstart"]) - 1, int(row["qend"])
        reference_start, reference_end = int(row["sstart"]) - 1, int(row["send"])
        hit = BlastHit(
            sequence_id=reference.sequence_id,
            species=reference.species,
            category=reference.category,
            identity_pct=100 * int(row["nident"]) / int(row["length"]),
            query_coverage_pct=100 * (query_end - query_start) / len(queries[row["qseqid"]]),
            reference_coverage_pct=100 * (reference_end - reference_start) / int(row["slen"]),
            bit_score=float(row["bitscore"]),
            evalue=float(row["evalue"]),
            query_start=query_start,
            query_end=query_end,
            reference_start=reference_start,
            reference_end=reference_end,
        )
        known = best[row["qseqid"]].get(hit.sequence_id)
        if known is None or hit_order(hit) < hit_order(known):
            best[row["qseqid"]][hit.sequence_id] = hit
    return {name: list(hits.values()) for name, hits in best.items()}


def hit_order(hit: BlastHit) -> tuple:
    """Sort key: bit score, then e-value, query coverage and sequence_id."""
    return (-hit.bit_score, hit.evalue, -hit.query_coverage_pct, hit.sequence_id)


def rank_blast_species(hits: list[BlastHit]) -> list[BlastHit]:
    """Keep the best hit of each species, best species first."""
    best: dict[str, BlastHit] = {}
    for hit in sorted(hits, key=hit_order):
        best.setdefault(hit.species, hit)
    return list(best.values())


def bit_score_margin(ranked: list[BlastHit]) -> float:
    """Return the bit-score lead of the best species in percent of its own score.

    Bit scores grow with the query length. A relative lead stays comparable
    between full and partial queries.
    """
    if len(ranked) < 2:
        return float("inf")
    return 100 * (ranked[0].bit_score - ranked[1].bit_score) / ranked[0].bit_score


def identify_from_hits(
    hits: list[BlastHit],
    min_identity_pct: float,
    min_query_coverage_pct: float,
    min_margin_pct: float,
) -> BlastIdentification:
    """Apply the shared decision rules to the BLAST hits of one query."""
    ranked = rank_blast_species(hits)
    if not ranked:
        return BlastIdentification(UNKNOWN, None, [])
    status = decide_status(
        ranked[0].identity_pct,
        ranked[0].query_coverage_pct,
        bit_score_margin(ranked),
        min_identity_pct,
        min_query_coverage_pct,
        min_margin_pct,
    )
    predicted = ranked[0].species if status == IDENTIFIED else None
    return BlastIdentification(status, predicted, ranked)
