"""P13: compare NW, SW and local BLAST+ on the LOSO and LOHO folds.

Run from the repository root. BLAST+ must be installed (see
docs/integration_guide.md).

    python -m experiments.identification_benchmark            # full sequences
    python -m experiments.partial_sequence_test               # 75, 50 and 25 %

Every experiment is repeated without ``SUSPECT_RECORD`` as a sensitivity
analysis. The record itself stays in the dataset.
"""

import json
import os
import platform
from importlib.metadata import version

import pandas as pd

import config
from src.data.fasta_reader import load_reference_records
from src.evaluation.benchmark import (
    ALIGNMENT_METHODS,
    BLAST_METHOD,
    PREDICTION_COLUMNS,
    align_all,
    load_folds,
    make_fragment,
    run_alignment_method,
    run_blast_method,
    summarise_scenario,
)
from src.identification.blast_adapter import BLASTN_OPTIONS, blast_version

SCHEMES = ("loso", "loho")
SUSPECT_RECORD = "ncbi_QB044644.1"
OUTPUT_DIR = config.TABLES_DIR / "benchmark"


def describe_environment() -> dict:
    """Record what is needed to interpret the runtimes and repeat the run."""
    return {
        "python": platform.python_version(),
        "operating_system": platform.platform(),
        "processor": platform.processor(),
        "logical_cpus": os.cpu_count(),
        "packages": {name: version(name) for name in ("numpy", "pandas", "scikit-learn")},
        "blast": blast_version(),
        "blastn_options": " ".join(BLASTN_OPTIONS),
        "scoring_nw_sw": vars(config.DEFAULT_SCORING),
        "random_seed": config.RANDOM_SEED,
        "runtime_note": (
            "One thread. NW/SW: sum of the alignments of one query with the references of "
            "its fold. blastn: one process per query, start-up included, database build excluded."
        ),
    }


def save_table(rows: list[dict], path) -> pd.DataFrame:
    table = pd.DataFrame(rows)
    table.to_csv(path, index=False, lineterminator="\n")
    return table


def run_experiment(name: str, lengths: tuple[int, ...]) -> None:
    """Run all methods for the given query lengths and save the tables."""
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    records = load_reference_records()
    species_of = {record.sequence_id: record.species for record in records}
    metric_rows, detail_rows, fold_rows, fragment_rows = [], [], [], []

    for length in lengths:
        queries = {}
        for record in records:
            start, queries[record.sequence_id] = make_fragment(record, length)
            fragment_rows.append(
                {
                    "sequence_id": record.sequence_id,
                    "length_pct": length,
                    "start": start,
                    "end": start + len(queries[record.sequence_id]),
                }
            )
        print(f"{length} % of each sequence: aligning ...", flush=True)
        alignments = {
            method: align_all(queries, records, method, config.DEFAULT_SCORING)
            for method in ALIGNMENT_METHODS
        }

        for excluded in (frozenset(), frozenset({SUSPECT_RECORD})):
            used = [record for record in records if record.sequence_id not in excluded]
            # LOHO references are the records outside the query's own group.
            allowed = {fold.query_id: fold.reference_ids for fold in load_folds("loho", excluded)}
            for scheme in SCHEMES:
                scenario = f"{scheme}_{length}pct"
                if excluded:
                    scenario += "_without_QB044644.1"
                folds = load_folds(scheme, excluded)
                results = {
                    method: run_alignment_method(
                        method, folds, allowed, *alignments[method], species_of
                    )
                    for method in ALIGNMENT_METHODS
                }
                results[BLAST_METHOD] = run_blast_method(folds, allowed, queries, used)

                predictions = [row for rows in results.values() for row in rows]
                pd.DataFrame(predictions)[PREDICTION_COLUMNS].to_csv(
                    OUTPUT_DIR / f"predictions_{scenario}.csv", index=False, lineterminator="\n"
                )
                fold_rows += [{"scenario": scenario, **row} for row in predictions]
                for method, rows in results.items():
                    main, details = summarise_scenario(scenario, method, rows)
                    metric_rows.append(main)
                    detail_rows.append(details)
                    print(
                        f"  {scenario:34} {method:7} accuracy {main['accuracy']:.3f}"
                        f"  macro F1 {main['macro_f1']:.3f}",
                        flush=True,
                    )

    save_table(metric_rows, OUTPUT_DIR / f"{name}_metrics.csv")
    save_table(detail_rows, OUTPUT_DIR / f"{name}_details.csv")
    save_table(fold_rows, OUTPUT_DIR / f"{name}_fold_evidence.csv")
    save_table(fragment_rows, OUTPUT_DIR / f"{name}_fragments.csv")
    (OUTPUT_DIR / f"{name}_environment.json").write_text(
        json.dumps(describe_environment(), indent=2) + "\n", encoding="utf-8"
    )
    print(f"Saved tables in {OUTPUT_DIR.relative_to(config.PROJECT_ROOT)}")


if __name__ == "__main__":
    run_experiment("benchmark", lengths=(100,))
