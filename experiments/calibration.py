"""Choose the decision policy on the calibration queries (docs/evaluation_v2.md).

    python -m experiments.calibration

Writes to results/tables/evaluation_v2/. The independent test records are not read.
"""

import json
from collections import Counter

import numpy as np
import pandas as pd

import config
from experiments.evaluation_data import METHODS, Matcher, calibration_queries
from src.data.fasta_reader import load_reference_records
from src.identification.policy import Policy

OUTPUT = config.TABLES_DIR / "evaluation_v2"
BASELINE = Policy(config.MIN_IDENTITY_PCT, config.MIN_QUERY_COVERAGE_PCT, config.MIN_MARGIN, 0)
IDENTITY = np.arange(80.0, 100.01, 0.5)
COVERAGE = np.arange(50, 101, 5)
MARGIN = (0, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 5, 7.5, 10)
LENGTH = (0, 50, 75, 100, 125, 150, 175, 200, 225, 250, 300, 350, 400)
TARGET = 0.05
KNOWN = ("full", "frag75", "frag50", "frag25", "real", "bp")


def weights(queries) -> np.ndarray:
    """Equal species inside a stratum, then equal groups, records and positions."""
    per_record, records, groups, species = Counter(), {}, {}, {}
    for q in queries:
        per_record[q.stratum, q.record_id] += 1
        records.setdefault((q.stratum, q.species, q.group), set()).add(q.record_id)
        groups.setdefault((q.stratum, q.species), set()).add(q.group)
        species.setdefault(q.stratum, set()).add(q.species)
    return np.array([
        1 / len(species[q.stratum]) / len(groups[q.stratum, q.species])
        / len(records[q.stratum, q.species, q.group]) / per_record[q.stratum, q.record_id]
        for q in queries
    ])


class Table:
    """The evidence of all queries for one method, as arrays."""

    def __init__(self, queries, matcher, method, without: str | None = None):
        if without:
            queries = [q for q in queries if q.species != without]
            drop = {r.sequence_id for r in matcher.records if r.species == without}
        else:
            drop = set()
        self.queries = queries
        evidence = [matcher.evidence(method, q.sequence, q.reference_ids - drop) for q in queries]
        self.evidence = evidence
        self.identity = np.array([e.identity_pct for e in evidence])
        self.coverage = np.array([e.query_coverage_pct for e in evidence])
        self.margin = np.array([e.margin for e in evidence])
        self.length = np.array([len(q.sequence) for q in queries])
        self.hit = np.array([e.species is not None for e in evidence])
        self.right = np.array([e.species == q.species for e, q in zip(evidence, queries)])
        self.known = np.array([q.source == "known" for q in queries])
        self.weight = weights(queries)
        self.strata = sorted({q.stratum for q in queries})
        self.stratum = np.array([self.strata.index(q.stratum) for q in queries])

    def named(self, policy: Policy) -> np.ndarray:
        return (self.hit & (self.length >= policy.min_query_length)
                & (self.identity >= policy.min_identity_pct)
                & (self.coverage >= policy.min_query_coverage_pct)
                & (self.margin > policy.min_margin))

    def rates(self, policy: Policy) -> dict[str, dict[str, float]]:
        """Weighted outcome rates of every stratum."""
        named = self.named(policy)
        ambiguous = (self.hit & (self.length >= policy.min_query_length)
                     & (self.identity >= policy.min_identity_pct)
                     & (self.coverage >= policy.min_query_coverage_pct)
                     & (self.margin <= policy.min_margin))
        result = {}
        for index, stratum in enumerate(self.strata):
            inside = self.stratum == index
            total = self.weight[inside].sum()

            def rate(mask):
                return float(self.weight[inside & mask].sum() / total)

            row = {"n": int(inside.sum()), "ambiguous": rate(ambiguous), "unknown": rate(~named & ~ambiguous),
                   "named": int((inside & named).sum()), "ambiguous_n": int((inside & ambiguous).sum())}
            if ":" in stratum:
                row["false_acceptance"] = rate(named)
                row["correct_rejection"] = rate(~named)
                row["false_acceptance_n"] = int((inside & named).sum())
            else:
                row["correct"] = rate(named & self.right)
                row["wrong_species"] = rate(named & ~self.right)
                row["correct_n"] = int((inside & named & self.right).sum())
                row["wrong_species_n"] = int((inside & named & ~self.right).sum())
            result[stratum] = row
        return result

    def search(self) -> tuple[Policy, bool]:
        """Apply the selection rule of the protocol. Returns (policy, constraint met)."""
        known = [i for i, s in enumerate(self.strata) if s in KNOWN]
        outside = [i for i, s in enumerate(self.strata) if ":" in s]
        totals = np.bincount(self.stratum, self.weight, len(self.strata))
        share = self.weight / totals[self.stratum]
        bins = np.searchsorted(IDENTITY, self.identity, side="right")  # thresholds passed
        size = len(self.strata) * (len(IDENTITY) + 1)
        cell = self.stratum * (len(IDENTITY) + 1) + bins

        def passing(mask):
            """Weighted share per (stratum, identity threshold) of masked, accepted queries."""
            counts = np.bincount(cell[mask], share[mask], size).reshape(len(self.strata), -1)
            return counts[:, ::-1].cumsum(axis=1)[:, ::-1][:, 1:]

        base = self.rates(BASELINE)
        full_floor = base["full"]["correct"] - 0.01
        wrong_limit = np.mean([base[self.strata[i]]["wrong_species"] for i in known]) + 1e-9
        rows = []
        for length in LENGTH:
            for margin in MARGIN:
                for coverage in COVERAGE:
                    mask = (self.hit & (self.length >= length) & (self.coverage >= coverage)
                            & (self.margin > margin))
                    correct = passing(mask & self.right)
                    wrong = passing(mask & ~self.right)[known].mean(axis=0)
                    accepted = passing(mask)
                    worst = accepted[outside].max(axis=0)
                    objective = correct[known].mean(axis=0)
                    full = correct[self.strata.index("full")]
                    for i, identity in enumerate(IDENTITY):
                        allowed = full[i] >= full_floor and wrong[i] <= wrong_limit
                        rows.append((length, margin, coverage, identity, worst[i], objective[i], allowed))
        grid = np.array(rows, dtype=float)
        length, margin, coverage, identity, worst, objective, allowed = grid.T
        usable = allowed.astype(bool)
        feasible = usable & (worst <= TARGET + 1e-9)
        met = bool(feasible.any())
        if not met:  # report the closest setting instead of relaxing the target silently
            feasible = usable & (np.round(worst, 6) == np.round(worst[usable].min(), 6))
        best = feasible & (np.round(objective, 6) == np.round(objective[feasible].max(), 6))
        for column in (length, margin, coverage):
            best &= column == column[best].min()
        values = identity[best]
        runs = np.split(values, np.flatnonzero(np.diff(values) > 0.51) + 1)
        longest = max(runs, key=len)
        chosen = Policy(float(longest[len(longest) // 2]), float(coverage[best][0]),
                        float(margin[best][0]), int(length[best][0]))
        return chosen, met


def summary(rates: dict) -> dict[str, float]:
    known = [r for s, r in rates.items() if ":" not in s]
    outside = {s: r for s, r in rates.items() if ":" in s}
    worst = max(outside, key=lambda s: outside[s]["false_acceptance"])
    return {
        "objective_mean_correct": float(np.mean([r["correct"] for r in known])),
        "mean_wrong_species": float(np.mean([r["wrong_species"] for r in known])),
        "worst_false_acceptance": outside[worst]["false_acceptance"],
        "worst_stratum": worst,
    }


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    queries, skipped = calibration_queries()
    print(f"{len(queries)} calibration queries; unusable records: {skipped}", flush=True)
    matcher = Matcher(load_reference_records(), [q.sequence for q in queries])

    stratum_rows, summary_rows, chosen, stability = [], [], {}, []
    for method in METHODS:
        table = Table(queries, matcher, method)
        best, met = table.search()
        chosen[method] = {**vars(best), "constraint_met": met}
        print(method, best, "constraint met" if met else "CONSTRAINT NOT MET", flush=True)
        for label, policy in (("baseline", BASELINE), ("selected", best)):
            rates = table.rates(policy)
            summary_rows.append({"method": method, "policy": label, **vars(policy), **summary(rates)})
            stratum_rows += [{"method": method, "policy": label, "stratum": s, **r} for s, r in rates.items()]
        for species in sorted({r.species for r in matcher.records}):
            reduced = Table(queries, matcher, method, without=species)
            partial, partial_met = reduced.search()
            stability.append({"method": method, "left_out": species, **vars(partial), "constraint_met": partial_met})
            held = [q for q in queries if q.species == species]
            held_table = Table.__new__(Table)
            held_table.__init__(held, matcher, method)
            for stratum, row in held_table.rates(partial).items():
                stability[-1][f"{stratum} {'false_acceptance' if ':' in stratum else 'correct'}"] = round(
                    row.get("false_acceptance", row.get("correct")), 4)
        pd.DataFrame([
            {"query_id": q.query_id, "species": q.species, "stratum": q.stratum, "length": len(q.sequence),
             "top_species": e.species or "", "identity_pct": round(e.identity_pct, 4),
             "query_coverage_pct": round(e.query_coverage_pct, 4), "margin": e.margin,
             "single_species_hit": e.single_species}
            for q, e in zip(table.queries, table.evidence)
        ]).to_csv(OUTPUT / f"calibration_evidence_{method}.csv", index=False, lineterminator="\n")

    pd.DataFrame(summary_rows).round(4).to_csv(OUTPUT / "calibration_summary.csv", index=False, lineterminator="\n")
    pd.DataFrame(stratum_rows).round(4).to_csv(OUTPUT / "calibration_strata.csv", index=False, lineterminator="\n")
    pd.DataFrame(stability).to_csv(OUTPUT / "calibration_stability.csv", index=False, lineterminator="\n")
    (OUTPUT / "selected_policy.json").write_text(json.dumps(chosen, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
