"""P13: compare NW, SW and local BLAST+ on the LOSO and LOHO folds.

Run from the repository root. BLAST+ must be installed (see
docs/integration_guide.md).

    python -m experiments.identification_benchmark            # full sequences
    python -m experiments.partial_sequence_test               # 75, 50 and 25 %

Both policies use the same active folds and match evidence. The original
71-specimen run and its sensitivity results are archived separately.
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
from src.evaluation.metrics import calculate_metrics

SCHEMES = ("loso", "loho")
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
    start_environment = describe_environment()
    directories = {"nested": OUTPUT_DIR, "application": OUTPUT_DIR / "application"}
    for directory in directories.values():
        directory.mkdir(parents=True, exist_ok=True)
    records = load_reference_records()
    species_of = {record.sequence_id: record.species for record in records}
    saved = {track: {"metrics": [], "details": [], "fold_evidence": [], "confusion": []}
             for track in directories}
    fragment_rows = []
    folds_by_scheme = {scheme: load_folds(scheme) for scheme in SCHEMES}
    allowed = {fold.query_id: fold.reference_ids for fold in folds_by_scheme["loho"]}
    for folds in folds_by_scheme.values():
        if {fold.query_id for fold in folds} != species_of.keys() or any(
            fold.species != species_of[fold.query_id] or not fold.reference_ids <= species_of.keys()
            for fold in folds
        ):
            raise ValueError("Benchmark folds must match the active reference library.")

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

        blast_validation = {}
        for scheme, folds in folds_by_scheme.items():
            scenario = f"{scheme}_{length}pct"
            application = {method: [] for method in (*ALIGNMENT_METHODS, BLAST_METHOD)}
            nested = {
                method: run_alignment_method(
                    method, folds, allowed, *alignments[method], species_of, application[method]
                )
                for method in ALIGNMENT_METHODS
            }
            nested[BLAST_METHOD] = run_blast_method(
                folds, allowed, queries, records, application[BLAST_METHOD], blast_validation
            )
            for track, results in (("nested", nested), ("application", application)):
                predictions = [row for rows in results.values() for row in rows]
                pd.DataFrame(predictions)[PREDICTION_COLUMNS].to_csv(
                    directories[track] / f"predictions_{scenario}.csv",
                    index=False, lineterminator="\n",
                )
                saved[track]["fold_evidence"].extend(
                    {"scenario": scenario, **row} for row in predictions
                )
                for method, rows in results.items():
                    main, details = summarise_scenario(scenario, method, rows)
                    saved[track]["metrics"].append(main)
                    saved[track]["details"].append(details)
                    counts = calculate_metrics(
                        [row["true_species"] for row in rows],
                        [row["predicted_species"] for row in rows],
                    )
                    for species, count_row in zip(counts["species"], counts["confusion_matrix"]):
                        saved[track]["confusion"].extend(
                            dict(scenario=scenario, algorithm=method, true_species=species,
                                 predicted_label=label, count=count)
                            for label, count in zip(counts["prediction_labels"], count_row)
                        )
                    print(
                        f"  {track:11} {scenario:12} {method:7} accuracy {main['accuracy']:.3f}"
                        f"  macro F1 {main['macro_f1']:.3f}",
                        flush=True,
                    )

    for track, directory in directories.items():
        for table, rows in saved[track].items():
            save_table(rows, directory / f"{name}_{table}.csv")
        environment = {**start_environment, "reference_count": len(records), "policy": track}
        if track == "application":
            environment["thresholds"] = {
                "identity_pct": config.MIN_IDENTITY_PCT, "query_coverage_pct": config.MIN_QUERY_COVERAGE_PCT,
                "method_specific_margin": config.MIN_MARGIN,
            }
        (directory / f"{name}_environment.json").write_text(
            json.dumps(environment, indent=2) + "\n", encoding="utf-8"
        )
    save_table(fragment_rows, OUTPUT_DIR / f"{name}_fragments.csv")
    print(f"Saved tables in {OUTPUT_DIR.relative_to(config.PROJECT_ROOT)}")


if __name__ == "__main__":
    run_experiment("benchmark", lengths=(100,))
