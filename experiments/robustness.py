"""Robustness runs of evaluation v2: sequencing errors, the suspect record and runtime.

    python -m experiments.robustness

Compares the baseline with the frozen policy in config.py. These runs are reported
only; they are not used to choose thresholds.
"""

import random
import statistics
import tempfile
import time
from pathlib import Path

import pandas as pd
from Bio import SeqIO

import config
from experiments.calibration import BASELINE, OUTPUT, Table
from experiments.evaluation_data import METHODS, Matcher, Query, calibration_queries, read_csv
from src.data.fasta_reader import load_reference_records
from src.identification.blast_adapter import build_database, search_database
from src.identification.policy import Policy
from src.identification.species_identifier import align_to_references
from src.models import ReferenceRecord

ERROR_RATES = (0.005, 0.01, 0.02, 0.03, 0.05)
ERROR_TYPES = ("substitution", "insertion", "deletion")
SEEDS = (1, 2, 3)
SUSPECT = "ncbi_QB044644.1"


def frozen_policies() -> dict[str, Policy]:
    return {m: Policy(*values) for m, values in config.APPLICATION_POLICIES.items()}


def damage(sequence: str, kind: str, rate: float, seed: str) -> str:
    """Change exactly round(rate * length) positions with one kind of error."""
    generator = random.Random(seed)
    bases = list(sequence)
    for position in sorted(generator.sample(range(len(bases)), round(rate * len(bases))), reverse=True):
        if kind == "substitution":
            bases[position] = generator.choice([b for b in "ACGT" if b != bases[position]])
        elif kind == "insertion":
            bases.insert(position, generator.choice("ACGT"))
        else:
            del bases[position]
    return "".join(bases)


def sequencing_errors(policies) -> None:
    records = load_reference_records()
    full = [q for q in calibration_queries()[0] if q.kind == "full" and q.source in ("known", "removed")]
    queries = []
    for q in full:
        for kind in ERROR_TYPES:
            for rate in ERROR_RATES:
                for seed in SEEDS:
                    # Identical sequences get identical damage, so copies stay copies.
                    sequence = damage(q.sequence, kind, rate, f"{seed}:{kind}:{rate}:{q.sequence}")
                    queries.append(Query(f"{q.query_id}|{kind}|{rate}|{seed}", q.record_id, q.species,
                                         q.group, q.source, f"{kind}@{rate:g}", sequence, q.reference_ids))
    matcher = Matcher(records, [q.sequence for q in queries])
    rows = []
    for method in METHODS:
        table = Table(queries, matcher, method)
        for label, policy in (("baseline", BASELINE), ("frozen", policies[method])):
            for stratum, values in table.rates(policy).items():
                source, _, kind = stratum.rpartition(":")
                error, rate = kind.split("@")
                rows.append({"method": method, "policy": label, "source": source or "known",
                             "error": error, "rate": float(rate), **values})
    pd.DataFrame(rows).round(4).to_csv(OUTPUT / "sequencing_errors.csv", index=False, lineterminator="\n")


def suspect_record(policies) -> None:
    """Add the excluded record back and check full and quarter-length known queries."""
    records = load_reference_records()
    manifest = {r["sequence_id"]: r for r in read_csv(config.RAW_DATA_DIR / "manifest.csv")}
    row = {r["sequence_id"]: r for r in read_csv(config.PROCESSED_DATA_DIR / "qc_log_with_supplement.csv")}[SUSPECT]
    raw = str(SeqIO.read(config.PROJECT_ROOT / manifest[SUSPECT]["raw_file"], "genbank").seq).upper()
    suspect = ReferenceRecord(SUSPECT, row["species"], "edible",
                              raw[int(row["its_start_0based"]) : int(row["its_end_exclusive"])])
    library = records + [suspect]
    base = [q for q in calibration_queries()[0]
            if q.source == "known" and q.kind in ("full", "frag25") and q.record_id in {r.sequence_id for r in records}]
    out = []
    for label, extra in (("70 records", []), ("71 records", [suspect])):
        queries = [Query(q.query_id, q.record_id, q.species, q.group, q.source, q.kind, q.sequence,
                         q.reference_ids | {r.sequence_id for r in extra}) for q in base]
        if extra:
            others = frozenset(r.sequence_id for r in records)
            queries.append(Query(f"{SUSPECT}|full|known", SUSPECT, suspect.species, SUSPECT, "known",
                                 "full", suspect.sequence, others))
        matcher = Matcher(library if extra else records, [q.sequence for q in queries])
        for method in METHODS:
            table = Table(queries, matcher, method)
            for policy_name, policy in (("baseline", BASELINE), ("frozen", policies[method])):
                for stratum, values in table.rates(policy).items():
                    out.append({"library": label, "method": method, "policy": policy_name,
                                "stratum": stratum, **values})
    pd.DataFrame(out).round(4).to_csv(OUTPUT / "suspect_record.csv", index=False, lineterminator="\n")


def runtime(repeats: int = 5) -> None:
    """Median time to search one full-length query against the whole library."""
    records = load_reference_records()
    sample = {}
    for record in records:
        sample.setdefault(record.species, record)
    rows = []
    with tempfile.TemporaryDirectory() as folder:
        database = build_database(records, Path(folder))
        for species, record in sample.items():
            for method in METHODS:
                times = []
                for _ in range(repeats):
                    started = time.perf_counter()
                    if method == "blastn":
                        search_database({"q": record.sequence}, database)
                    else:
                        align_to_references(record.sequence, records, method, config.DEFAULT_SCORING)
                    times.append(1000 * (time.perf_counter() - started))
                rows.append({"method": method, "query_species": species, "length": len(record.sequence),
                             "median_ms": statistics.median(times), "min_ms": min(times), "max_ms": max(times)})
    build = []
    for _ in range(repeats):
        with tempfile.TemporaryDirectory() as folder:
            build.append(build_database(records, Path(folder)).build_ms)
    rows.append({"method": "blastn database build", "query_species": "all", "length": 0,
                 "median_ms": statistics.median(build), "min_ms": min(build), "max_ms": max(build)})
    pd.DataFrame(rows).round(2).to_csv(OUTPUT / "runtime.csv", index=False, lineterminator="\n")


def main() -> None:
    policies = frozen_policies()
    runtime()  # first, while no alignment pool is busy
    sequencing_errors(policies)
    suspect_record(policies)


if __name__ == "__main__":
    main()
