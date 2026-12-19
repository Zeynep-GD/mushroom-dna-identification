# P09 — Global ITS similarity and distance

## Active release after P14-FINAL

The active library has 70 specimens. Run `python -m scripts.run_analysis` for the active library
or append `--reuse-historical` to reuse the verified historical 70-specimen pair values. Both
matrices are 70 × 70 with 2,415 pairs. Mean identity is 99.56% within species and 69.60% between.

[Active similarity CSV](../results/tables/p09_active_similarity_matrix.csv) ·
[Active distance CSV](../results/tables/p09_active_distance_matrix.csv) ·
[Species similarity](../results/tables/p09_active_similarity_species_summary.csv) ·
[Species distance](../results/tables/p09_active_distance_species_summary.csv) ·
[Active specimen heatmap](../results/figures/p09_sequence_similarity.png) ·
[Release and QC rationale](final_dataset_and_blast_validation.md)

## Historical P09 reproduction (pre-P14-FINAL)

The following results and commands describe the previous release at `88f643d`. The historical
70 sensitivity output was numerically reused for the active release after verification.


From the repository root with the project environment activated:

```powershell
python -m scripts.run_analysis
python -m pytest -q -rs -p no:cacheprovider --basetemp=".venv/pytest-local-$([guid]::NewGuid())"
```

PowerShell can also invoke `.\.venv\Scripts\python.exe` directly in place of `python`.
The analysis runs offline, reads the finalized library, and writes only P09 tables and figures.
The measured run took **28.11 s**, of which **23.93 s** was alignment. The integrated baseline
passed 131 tests and the final suite passed 142. In both runs three pre-existing tests were
automatically skipped because the local BLAST+ executables were unavailable.

The processed files retained their pre-run SHA-256 hashes. The 300 original GenBank files
matched their manifest hashes. For the 30 supplementary files, all committed Git blobs
matched the manifest. The Windows checkout already used CRLF for those files and matched
the same hashes after normalizing to LF in memory. The verification left both archives untouched.

## Inputs and method

`load_reference_records()` verified 71 specimens across five species, including 35 edible
and 36 poisonous records. The FASTA contains 33 literal sequence strings. These correspond
to 32 assigned haplotype groups in the [P04-FINAL map](../results/tables/p04_final_specimen_haplotype_map.csv),
which groups the 592 bp and 594 bp boundary equivalents in `hap_80baf9c48aae`. Each specimen keeps its own ID and matrix row,
including specimens with identical strings.

| Species | Specimens | Within-species pairs | Mean identity |
| --- | ---: | ---: | ---: |
| *Agaricus bisporus* | 12 | 66 | 99.13% |
| *Agaricus xanthodermus* | 12 | 66 | 99.63% |
| *Amanita phalloides* | 24 | 276 | 99.70% |
| *Lentinula edodes* | 9 | 36 | 99.52% |
| *Pleurotus ostreatus* | 14 | 91 | 94.69% |

- `build_similarity_matrix(records: list[ReferenceRecord], scoring: ScoringConfig) -> pd.DataFrame`
  uses the existing `needleman_wunsch(query, reference, scoring)` and `AlignmentResult.identity_pct`.
  The shared scoring is +2 for a match, −1 for a mismatch and −2 per gap base. Identity is
  `100 × matches / alignment columns`, counting matches, mismatches and gaps in the denominator.
- Rows and columns are sorted by species and then sequence ID. The lexicographically smaller
  ID is always the NW query, and the one computed identity is mirrored. For example, `AACA`
  against `CCCAAC` gives 42.86% identity and the reverse gives 33.33% at the same optimal
  score (−2). The existing traceback gives precedence to diagonal, up and then left.
- `build_distance_matrix(similarity: pd.DataFrame) -> pd.DataFrame` uses
  `1 − identity / 100`. The diagonals are 100% identity and zero distance. Distance is
  normalized global-alignment dissimilarity. P10 will calculate a separate p-distance
  from a multiple sequence alignment.
- Summary tables use each unordered non-self pair once and report population standard
  deviation. Pooled means weight specimen pairs equally. Pairs share specimens, so the
  statistics are descriptive. Repeated barcodes and unequal species sizes affect these means.

## Results and sensitivity to QB044644.1

| Scenario | Matrices | Within pairs | Within mean (range), % | Between pairs | Between mean (range), % |
| --- | ---: | ---: | --- | ---: | --- |
| A — full library | 71 × 71 | 535 | 98.76 (66.31–100.00) | 1,950 | 69.42 (59.01–92.68) |
| B — exclude QB044644.1 for analysis | 70 × 70 | 522 | 99.56 (96.13–100.00) | 1,893 | 69.60 (63.87–92.68) |

The 144 *A. bisporus*–*A. xanthodermus* pairs form the closest between-species stratum
(mean 91.76%, range 88.81–92.68%, mean distance 0.08238). Both within-species minima,
96.13% and 98.46%, exceed their highest cross-species identity. The two species have
different edibility labels in the catalog. This ITS comparison describes species relationships
within the reference library.

Scenario B resolves the accession through the metadata and subsets both matrices from A.
It removes 13 within-species pairs and 57 between-species pairs. The 13 remaining
*P. ostreatus* specimens have a within-species mean of 99.37% (up 4.68 percentage points),
with a minimum of 98.30% (up from 66.31%). The other four within-species strata are unchanged.
QB044644.1's closest library specimen is *P. ostreatus* `ncbi_QB228936.1` at 67.02%.
Its 13 same-label comparisons range from 66.31% to 67.02%. Its closest other-species
comparison is 65.78%, with *A. xanthodermus*.

All 13 within-species identities at or below the full library's maximum between-species
identity involve QB044644.1. The pooled identity range intersection spans 66.31–92.68%
in A. It disappears in B, with a 3.45 percentage-point gap between the highest
between-species and lowest within-species identities. This gap describes the retained
specimens and cannot establish a classifier threshold or performance on unseen species.
Earlier remote BLAST diagnostics raised possible mislabeling or contamination. The accession
remains in the shared library and the main analysis pending joint review. [Prior evidence](data_quality_notes.md)

## Outputs

| Tables | Scenario A | Scenario B |
| --- | --- | --- |
| Sequence identity | [CSV](../results/historical/pre_p14_final/results/tables/p09_A_full_similarity_matrix.csv) | [CSV](../results/historical/pre_p14_final/results/tables/p09_B_without_QB044644.1_similarity_matrix.csv) |
| Sequence distance | [CSV](../results/historical/pre_p14_final/results/tables/p09_A_full_distance_matrix.csv) | [CSV](../results/historical/pre_p14_final/results/tables/p09_B_without_QB044644.1_distance_matrix.csv) |
| Species identity statistics | [CSV](../results/historical/pre_p14_final/results/tables/p09_A_full_similarity_species_summary.csv) | [CSV](../results/historical/pre_p14_final/results/tables/p09_B_without_QB044644.1_similarity_species_summary.csv) |
| Species distance statistics | [CSV](../results/historical/pre_p14_final/results/tables/p09_A_full_distance_species_summary.csv) | [CSV](../results/historical/pre_p14_final/results/tables/p09_B_without_QB044644.1_distance_species_summary.csv) |

The [stratum comparison](../results/historical/pre_p14_final/results/tables/p09_sensitivity_species_comparison.csv) reports
both scenarios and changes in stratum means. The [range overlap table](../results/historical/pre_p14_final/results/tables/p09_sensitivity_overlap.csv)
reports pooled counts, means, ranges and boundary counts. The [accession relationships table](../results/historical/pre_p14_final/results/tables/p09_QB044644.1_relationships.csv)
ranks all 70 library neighbors of QB044644.1 by global identity.

- Specimen heatmaps show the full library grouped by species with all sequence IDs displayed.
  [Identity](../results/historical/pre_p14_final/results/figures/p09_sequence_similarity.png) · [Distance](../results/historical/pre_p14_final/results/figures/p09_sequence_distance.png)
- Species heatmaps show each stratum mean. Diagonal cells use distinct within-species pairs.
  Both heatmap levels use corresponding color limits of 55–100% identity and 0–0.45 distance.
  [Identity](../results/historical/pre_p14_final/results/figures/p09_species_similarity.png) · [Distance](../results/historical/pre_p14_final/results/figures/p09_species_distance.png)
- The flagged accession plot shows each reference comparison and the median within each label.
  [QB044644.1 relationships](../results/historical/pre_p14_final/results/figures/p09_QB044644.1_relationships.png)

P10 requires local MAFFT verification, a documented policy for gap columns in MSA p-distance,
and the planned Biopython Neighbor Joining workflow. Application thresholds and whether BLAST
filters before ranking or checks the winning hit remain pending joint review.
[Integration guide](integration_guide.md) · [Decision log](decisions.md)
