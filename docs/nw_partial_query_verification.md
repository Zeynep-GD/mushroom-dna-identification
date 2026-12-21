# P15 — Needleman–Wunsch partial-query verification

The audit used the active 70-specimen P14-FINAL benchmark at `e92cb8c`. No algorithm,
threshold, dataset or saved result changed. Global NW consumed both sequences end to end.
Every partial NW query had 100% query coverage, yet every fixed-policy result failed the
95% identity gate. Alignment gaps count in the identity denominator. Full-span coverage
measures how much of the submitted query entered the alignment, even when the query is a fragment.

## Observed distributions and decisions

The saved nested and fixed tracks have the same pre-threshold NW evidence. Entries in the
identity and margin columns are min / median / max. Both schemes have 70 queries per length.
All 420 query coverage values equal 100%, and therefore pass the coverage gate in both tracks.
Margin failures are measured independently at the applicable threshold. The decision logic
returns UNKNOWN when identity or coverage fails, even if margin also fails.

| Fold | Length | Identity (%) | Margin (rank-score points) | Fixed identity only / identity + margin | Nested identified / unknown / ambiguous |
| --- | ---: | --- | --- | --- | --- |
| LOSO | 75% | 71.58 / 74.96 / 75.17 | 3.48 / 10.84 / 18.27 | 70 / 0 | 69 / 1 / 0 |
| LOHO | 75% | 71.58 / 74.87 / 75.17 | 3.48 / 10.78 / 18.14 | 70 / 0 | 69 / 1 / 0 |
| LOSO | 50% | 49.70 / 50.08 / 53.70 | 0.10 / 2.79 / 9.04 | 57 / 13 | 50 / 0 / 20 |
| LOHO | 50% | 49.70 / 50.00 / 53.70 | 0.10 / 2.76 / 9.04 | 57 / 13 | 51 / 0 / 19 |
| LOSO | 25% | 25.00 / 25.21 / 28.28 | 0.02 / 0.22 / 0.91 | 0 / 70 | 0 / 70 / 0 |
| LOHO | 25% | 25.00 / 25.21 / 28.28 | 0.02 / 0.22 / 0.91 | 0 / 70 | 0 / 70 / 0 |

All six fixed scenarios were **0 identified / 70 unknown / 0 ambiguous**. Across both fold
schemes, 254 rows failed only identity and 166 failed both identity and margin. In the nested
track, the two 75% failures and all 140 failures at 25% were identity-only. All 39 abstentions
at 50% were margin-only. One named prediction at 50% was incorrect per scheme.
[Fixed evidence](../results/tables/benchmark/application/partial_fold_evidence.csv) · [Nested evidence](../results/tables/benchmark/partial_fold_evidence.csv)

## Alignment and reference checks

All 210 fragment coordinates (one per specimen and length) reproduced the seeded,
contiguous slices at the saved start and end positions with the expected rounded length.
All 140 fold memberships matched the active specimen and haplotype map. LOSO excluded the
query specimen. LOHO also excluded its assigned haplotype group.
[Fragment coordinates](../results/tables/benchmark/partial_fragments.csv) · [LOSO](../data/processed/loso_folds.csv) · [LOHO](../data/processed/loho_folds.csv)

Six targeted reruns for query `MH856148.1` reproduced the saved winner identity and margin.
The table counts alignment columns directly from the returned strings. Removing gaps
recovered the entire original query and reference in every example. Query and reference
coverage were both 100%. The count-derived scores (2 × matches − mismatches − 2 × gaps)
also matched independent Biopython global scores. Coordinates are zero-based half-open.

| Length | Query slice | LOSO / LOHO top accession | Matches / mismatches / gaps | Columns | Identity | Score |
| --- | --- | --- | --- | --- | --- | --- |
| 75% | [75:562) | MH863182.1 / PV109338.1 | 487 / 0 / 162 | 649 | 75.0385% | 650 |
| 50% | [317:641) | MH863182.1 / PV109338.1 | 324 / 0 / 325 | 649 | 49.9230% | −2 |
| 25% | [129:291) | MH395968.1 / MH395968.1 | 161 / 1 / 425 | 587 | 27.4276% | −529 |

The 75% example matches all 487 submitted bases yet has 487/649 identity. Even with an
exact fragment, identity cannot exceed query length divided by reference length when
the reference is longer. The observed result is mathematically expected. The UI keeps
the approved full-ITS defaults and explains why a local method can be more informative for fragments.

## Addendum (21 December 2026): the leading species can also be wrong

The explanation above covers why every partial NW query fails the identity gate. It
does not mean that NW still ranks the right species first. End gaps cost points for
every uncovered reference base, so shorter references are favoured. In the saved
partial benchmark the top-ranked species was correct for 70 of 70 queries at 75%,
57 of 70 at 50% and only 15 of 70 at 25%, where most queries went to *Pleurotus
ostreatus*, the species with the shortest ITS. Lowering the NW identity threshold
therefore does not make NW usable for fragments. NW was left unchanged.
