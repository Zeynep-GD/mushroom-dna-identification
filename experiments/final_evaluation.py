"""The one-time independent test of the frozen policy (docs/evaluation_v2.md).

    python -m experiments.final_evaluation

Uses the records in data/external/manifest.csv and the policies in config.py.
It refuses to overwrite earlier results: thresholds must not follow this test.
"""

import json
import math
import subprocess

import numpy as np
import pandas as pd

import config
from experiments.calibration import BASELINE, OUTPUT, Table
from experiments.evaluation_data import METHODS, PERCENTS, Matcher, Query, pieces, read_csv
from src.data.fasta_reader import load_reference_records
from src.identification.policy import Policy

RESULT = OUTPUT / "independent_test_summary.csv"
BOOTSTRAPS = 2000


def evaluation_queries(records) -> tuple[list[Query], dict[str, bool], dict[str, bool]]:
    """Full ITS and 25/50/75 percent fragments of every external record."""
    everything = frozenset(r.sequence_id for r in records)
    library = {r.sequence for r in records}
    genera = {r.species.split()[0] for r in records}
    queries, seen_barcode, same_genus = [], {}, {}
    kinds = {"full", *(f"frag{p}" for p in PERCENTS)}
    for row in read_csv(config.DATA_DIR / "external" / "manifest.csv"):
        accession = row["accession"]
        source = "known" if row["group"] == "known" else "outsider"
        seen_barcode[accession] = row["sequence"] in library
        same_genus[accession] = row["species"].split()[0] in genera
        for name, kind, sequence in pieces(accession, row["sequence"]):
            if kind in kinds:
                queries.append(Query(f"{accession}|{name}", accession, row["species"], accession,
                                     source, kind, sequence, everything))
    return queries, seen_barcode, same_genus


def wilson(successes: int, total: int, z: float = 1.96) -> tuple[float, float]:
    rate = successes / total
    centre = (rate + z * z / (2 * total)) / (1 + z * z / total)
    half = z * math.sqrt(rate * (1 - rate) / total + z * z / (4 * total * total)) / (1 + z * z / total)
    return max(0.0, centre - half), min(1.0, centre + half)


def per_record(table: Table, policy: Policy) -> pd.DataFrame:
    named = table.named(policy)
    ambiguous = (table.hit & (table.length >= policy.min_query_length)
                 & (table.identity >= policy.min_identity_pct)
                 & (table.coverage >= policy.min_query_coverage_pct) & (table.margin <= policy.min_margin))
    return pd.DataFrame({
        "record": [q.record_id for q in table.queries], "species": [q.species for q in table.queries],
        "source": [q.source for q in table.queries], "kind": [q.kind for q in table.queries],
        "correct": named & table.right, "wrong_species": named & ~table.right & table.known,
        "false_acceptance": named & ~table.known, "ambiguous": ambiguous,
        "unknown": ~named & ~ambiguous,
    })


def interval(values: pd.DataFrame, column: str) -> tuple[float, float]:
    """Bootstrap interval that resamples whole records inside each species."""
    generator = np.random.default_rng(config.RANDOM_SEED)
    groups = [g.to_numpy() for _, g in values.groupby(["species", "record"])[column].mean().groupby("species")]
    draws = [np.mean([generator.choice(g, len(g)).mean() for g in groups]) for _ in range(BOOTSTRAPS)]
    return tuple(np.percentile(draws, [2.5, 97.5]))


def summarise(rows: pd.DataFrame, subsets: dict[str, pd.Series]) -> list[dict]:
    """One row per subset and query kind, every species with equal weight."""
    result = []
    for subset, mask in subsets.items():
        part = rows[mask]
        for kind, group in [*part.groupby("kind"), ("all fragments", part[part["kind"] != "full"])]:
            if group.empty:
                continue
            outside = group["source"].iloc[0] == "outsider"
            main = "false_acceptance" if outside else "correct"
            rates = group.groupby(["species", "record"])[
                ["correct", "wrong_species", "false_acceptance", "ambiguous", "unknown"]
            ].mean().groupby("species").mean().mean()
            low, high = interval(group, main)
            row = {"subset": subset, "kind": kind, "queries": len(group), "records": group["record"].nunique(),
                   "species": group["species"].nunique(), "measure": main, "rate": rates[main],
                   "low95": low, "high95": high, "events": int(group[main].sum()),
                   "wrong_species": rates["wrong_species"], "wrong_species_events": int(group["wrong_species"].sum()),
                   "ambiguous": rates["ambiguous"], "unknown": rates["unknown"]}
            if kind == "full":  # one query per record, so a binomial interval also applies
                row["wilson_low"], row["wilson_high"] = wilson(int(group[main].sum()), len(group))
            result.append(row)
    return result


def main() -> None:
    existing = sorted(OUTPUT.glob("independent_test_*"))
    if existing:  # also catches a run that stopped half way
        raise SystemExit(f"{existing[0].name} already exists. The independent test is run once.")
    records = load_reference_records()
    queries, seen_barcode, same_genus = evaluation_queries(records)
    matcher = Matcher(records, [q.sequence for q in queries])
    summaries, species_rows, predictions = [], [], []
    for method in METHODS:
        table = Table(queries, matcher, method)
        frozen = Policy(*config.APPLICATION_POLICIES[method])
        for label, policy in (("baseline", BASELINE), ("frozen", frozen)):
            rows = per_record(table, policy)
            known = rows["source"] == "known"
            seen = rows["record"].map(seen_barcode)
            near = rows["record"].map(same_genus)
            subsets = {"known": known, "known, barcode in library": known & seen,
                       "known, new barcode": known & ~seen, "outside": ~known,
                       "outside, same genus": ~known & near, "outside, other genus": ~known & ~near}
            summaries += [{"method": method, "policy": label, **r} for r in summarise(rows, subsets)]
            counts = rows.groupby(["source", "species", "kind"])[
                ["correct", "wrong_species", "false_acceptance", "ambiguous", "unknown"]].sum()
            counts["queries"] = rows.groupby(["source", "species", "kind"]).size()
            species_rows.append(counts.reset_index().assign(method=method, policy=label))
            named = table.named(policy)
            predictions.append(pd.DataFrame({
                "method": method, "policy": label, "query_id": [q.query_id for q in queries],
                "true_species": [q.species for q in queries], "source": [q.source for q in queries],
                "length": table.length, "top_species": [e.species or "" for e in table.evidence],
                "identity_pct": table.identity.round(4), "query_coverage_pct": table.coverage.round(4),
                "margin": table.margin, "outcome": np.where(named, "identified",
                                                            np.where(rows["ambiguous"], "ambiguous", "unknown")),
            }))
    pd.concat(species_rows).to_csv(OUTPUT / "independent_test_species.csv", index=False, lineterminator="\n")
    pd.concat(predictions).to_csv(OUTPUT / "independent_test_predictions.csv", index=False, lineterminator="\n")
    pd.DataFrame(summaries).round(4).to_csv(RESULT, index=False, lineterminator="\n")
    commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True,
                            cwd=config.PROJECT_ROOT).stdout.strip()
    (OUTPUT / "independent_test_run.json").write_text(json.dumps({
        "commit": commit, "policies": config.APPLICATION_POLICIES, "records": len(seen_barcode),
        "queries": len(queries), "records_with_library_barcode": sum(seen_barcode.values()),
    }, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
