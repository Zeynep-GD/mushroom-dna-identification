"""P08: check NW and SW scores against Biopython on the real reference library.

Every pair of distinct reference sequences is aligned, including each sequence
with itself. Run from the repository root:

    python -m experiments.alignment_comparison
"""

import time
from itertools import combinations_with_replacement

import pandas as pd

import config
from src.alignment.biopython_adapter import biopython_score
from src.alignment.needleman_wunsch import needleman_wunsch
from src.alignment.smith_waterman import smith_waterman
from src.data.fasta_reader import load_reference_records

ALGORITHMS = {"nw": needleman_wunsch, "sw": smith_waterman}
OUTPUT_PATH = config.TABLES_DIR / "alignment_validation.csv"


def compare_all_pairs() -> pd.DataFrame:
    """Return one row per algorithm and sequence pair."""
    unique = {}
    for record in load_reference_records():
        unique.setdefault(record.sequence, record)  # keep the first record of each sequence

    rows = []
    for a, b in combinations_with_replacement(unique.values(), 2):
        for name, align in ALGORITHMS.items():
            started = time.perf_counter()
            result = align(a.sequence, b.sequence, config.DEFAULT_SCORING)
            own_ms = 1000 * (time.perf_counter() - started)
            started = time.perf_counter()
            expected = biopython_score(a.sequence, b.sequence, config.DEFAULT_SCORING, name)
            biopython_ms = 1000 * (time.perf_counter() - started)
            rows.append(
                {
                    "algorithm": name,
                    "query_id": a.sequence_id,
                    "reference_id": b.sequence_id,
                    "score": result.score,
                    "biopython_score": expected,
                    "scores_equal": result.score == expected,
                    "identity_pct": round(result.identity_pct, 4),
                    "runtime_ms": round(own_ms, 3),
                    "biopython_score_ms": round(biopython_ms, 3),
                }
            )
    return pd.DataFrame(rows)


def main() -> None:
    table = compare_all_pairs()
    table.to_csv(OUTPUT_PATH, index=False, lineterminator="\n")
    print(
        table.groupby("algorithm").agg(
            pairs=("score", "size"),
            equal_scores=("scores_equal", "sum"),
            median_runtime_ms=("runtime_ms", "median"),
            median_biopython_score_ms=("biopython_score_ms", "median"),
        )
    )
    print(f"Saved {OUTPUT_PATH.relative_to(config.PROJECT_ROOT)}")
    if not table["scores_equal"].all():
        raise SystemExit("Some scores differ from Biopython.")


if __name__ == "__main__":
    main()
