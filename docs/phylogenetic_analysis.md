# P10 — Full ITS alignment and Neighbor-Joining

## Active release after P14-FINAL

The active library uses 70 specimens, 802 alignment columns, a 70 × 70 p-distance matrix,
and a signed, unrooted 70-tip NJ tree. Run `python -m scripts.run_phylogeny` with MAFFT configured.
Add `--reuse-historical` to validate and reuse the archived 70-specimen sensitivity alignment.
The runner recomputes comparable-site counts, distances and the signed tree from that alignment.

[Active FASTA](../results/trees/p10_active_aligned.fasta) · [p-distance CSV](../results/tables/p10_active_p_distance.csv) ·
[Site counts](../results/tables/p10_active_comparable_positions.csv) · [Newick](../results/trees/p10_active_nj.nwk) ·
[PNG](../results/figures/p10_active_nj.png) · [SVG](../results/figures/p10_active_nj.svg) ·
[Active alignment quality](../results/tables/p10_alignment_quality.csv) · [Release and QC rationale](final_dataset_and_blast_validation.md)

## Historical P10 setup and reproduction

The scenario results below describe the previous release at `88f643d`. On the current branch
the same entry point produces the active analysis above.


P10 ran on Windows with Python 3.12.10 and the official MAFFT all-in-one package,
which reported `v7.526 (2024/Apr/26)`. Install the project's Python requirements
before running P10. From the repository root, the following installs MAFFT
inside the ignored virtual environment without changing PATH or requiring
administrator privileges. The first three commands are only needed for setup.
[Official MAFFT Windows distribution](https://mafft.cbrc.jp/alignment/software/windows_without_cygwin.html)

```powershell
New-Item -ItemType Directory -Force .venv/mafft-tool | Out-Null
Invoke-WebRequest 'https://mafft.cbrc.jp/alignment/software/mafft-7.526-win64-signed.zip' -OutFile '.venv/mafft-tool/mafft-7.526-win64-signed.zip'
Expand-Archive '.venv/mafft-tool/mafft-7.526-win64-signed.zip' -DestinationPath '.venv/mafft-tool'
$env:MAFFT_EXE = (Resolve-Path '.venv/mafft-tool/mafft-win/mafft.bat').Path
& $env:MAFFT_EXE --version
.\.venv\Scripts\python.exe -m scripts.run_phylogeny
.\.venv\Scripts\python.exe -m pytest -q -rs -p no:cacheprovider --basetemp=".venv/pytest-local-$([guid]::NewGuid())"
```

The analysis also accepts `--mafft <launcher>` or finds `mafft` on PATH.
It runs offline after setup. Scenario A uses the published reference FASTA.
Scenario B creates a temporary FASTA in the same input order with only the
metadata-resolved QB044644.1 specimen omitted. The argument order for both
invocations is `--auto --nuc --thread 1 --inputorder <input FASTA>`. The input
basenames are `reference.fasta` and `reference_without_QB044644_1.fasta`.
MAFFT selected L-INS-i independently in both runs. The quality table records
the version, options, counts, and runtimes. The diagnostics retain MAFFT's strategy output.

## Validation and distance

- `run_mafft(input_fasta: Path, executable: Path, timeout: float = 300) -> subprocess.CompletedProcess[str]`
  captures aligned FASTA on stdout and MAFFT diagnostics on stderr. `mafft_version(executable: Path, timeout: float = 30) -> str`
  verifies the tool before analysis.
- `validate_alignment(text: str, expected: dict[str, str]) -> dict[str, str]`
  checks unique and exact specimen IDs, DNA/IUPAC symbols and gaps, equal aligned lengths,
  and preservation of the original ungapped sequence after case normalization.
  Exports are ordered by species and specimen ID.
- `build_msa_distance_matrices(aligned: dict[str, str]) -> tuple[pd.DataFrame, pd.DataFrame]`
  divides nucleotide mismatches by the number of columns where both specimens have A/C/G/T.
  Gaps and ambiguous bases are excluded for that pair. A pair with no comparable sites
  raises an error. Pairwise deletion gives different denominators across pairs, so the
  companion matrix saves the actual site count. Its diagonal gives each specimen's valid
  base count. P09 aligns each pair globally and includes gap columns in its identity
  denominator. P10 measures mismatches within a shared MSA using comparable columns.
- `build_nj_tree(distances: pd.DataFrame) -> Tree` sends the lower triangle of the validated
  matrix to Biopython's `DistanceMatrix` and `DistanceTreeConstructor.nj`. The Newick trees
  preserve all specimen IDs and signed branch lengths. Both are unrooted. The display
  origin is arbitrary, and branch lengths describe p-distance units. No bootstrap
  support was calculated. [Biopython phylogenetics documentation](https://biopython.org/docs/latest/Tutorial/chapter_phylo.html)

## Alignment and tree results

| Metric | A — full library | B — without QB044644.1 |
| --- | ---: | ---: |
| Specimens and NJ leaves | 71 | 70 |
| Matrix size | 71 × 71 | 70 × 70 |
| Unordered non-self pairs | 2,485 | 2,415 |
| Aligned columns | 847 | 802 |
| Gap cells | 16,014 (26.63%) | 12,651 (22.53%) |
| Gap proportion per specimen | 20.66–30.70% | 16.21–26.81% |
| Ungapped invariant / variable nucleotide columns | 222 / 418 | 258 / 350 |
| Comparable sites, min / median / max | 520 / 563 / 667 | 540 / 563 / 667 |
| Pooled mean p-distance, within / between labels | 0.01064 / 0.31373 | 0.00205 / 0.30530 |
| Negative edges (all below −10⁻¹²) | 26 | 24 |
| Most negative edge | −0.00034407 | −0.00026134 |

The least comparable pair in A was KT003193.1 and QB044644.1 (520 sites,
61.39% of the alignment). In B it was KT003193.1 and MH395968.1 (540 sites,
67.33%). All pairs were retained. Removing QB044644.1 changed 1,789 of the
2,415 retained p-distances and 1,421 site counts. The largest absolute changes
were 0.01498 and three sites. Of 55 nonzero, nontrivial splits in A projected
onto the common tips, 49 were shared with B's 53. This comparison ignores
zero-length and near-zero (≤10⁻¹² absolute length) internal edges and reports
descriptive agreement. Negative branch lengths result from fitting NJ to these
distances and are shown with dashed red edges when visible at the plot scale.

Both *Agaricus* species formed separate clusters within a shared *Agaricus*
split in both trees. Their 144 interspecies pairs averaged **0.07791** p-distance
in both scenarios, against within-species means of **0.00303** for *A. bisporus*
and **0.00370** for *A. xanthodermus*. *A. phalloides* (0.00070 within) and
*L. edodes* (0.00416 within) also formed distinct clusters in both trees.
Their between-species mean changed from 0.39097 to 0.38367. The same broad
split separated the *Agaricus* + *Lentinula* groups from the *Amanita* +
core *Pleurotus* groups after projecting A onto the common specimens.

The 13 other *P. ostreatus* specimens clustered together in both trees.
QB044644.1 sat outside that cluster in A on the longest terminal branch
(0.20823). Its closest MSA pair was the same-label PV501046.1 (0.34750 over
541 positions). Mean within-label *P. ostreatus* p-distance fell from
**0.05391** to **0.00363** in B. The record stays in the main library and
scenario A. The unusual position supports a provenance review alongside
existing evidence. [QB044644.1 diagnostic evidence](data_quality_notes.md)

## Cross-check against P09 and the specimen map

P09's saved tables confirm full-library mean identities of 98.76% within and
69.42% between species, compared with 99.56% and 69.60% in its sensitivity
analysis. The two *Agaricus* species averaged 91.76% identity. QB044644.1's
nearest global match was QB228936.1 at 67.02%, and its exclusion raised
within-*P. ostreatus* identity from 94.69% to 99.37%. P10 agrees on the close
*Agaricus* relationship and unusual *Pleurotus* record. Its closest flagged
neighbor differs under the MSA and comparable-site policy. [P09 report](genetic_similarity.md)

The reference loader verified 71 specimens (12 *A. bisporus*, 12 *A. xanthodermus*,
24 *A. phalloides*, 9 *L. edodes* and 14 *P. ostreatus*). A single group explains
the **33 literal strings and 32 assigned haplotypes**. In *A. phalloides* group
`hap_80baf9c48aae`, KT003193.1 is 594 bp because its inherited GenBank endpoint
retains the first two bases (`AC`) of the 3′ LSU flank. ITSx lacked enough
flanking evidence to independently standardize that anchor. These 18 published
members have the identical 592 bp prefix from the validated ITSx boundary:
OQ200155.1–OQ200159.1, PP156287.1, PV529713.1, PV544749.1, PV544750.1,
PV544753.1, PV544755.1–PV544757.1, PV659656.1, PV804301.1, PZ271462.1,
PZ382592.1 and PZ466496.1. The additional standardized candidate PX306931.1
remains outside the published library on provenance review. The existing grouping
keeps the two boundary versions together for LOHO. Both strings and all approved
specimens were preserved. [Preprocessing decisions](data_preprocessing.md) · [Specimen–haplotype map](../results/tables/p04_final_specimen_haplotype_map.csv)

## Files and review

| Output | A — full library | B — without QB044644.1 |
| --- | --- | --- |
| Aligned FASTA | [FASTA](../results/historical/pre_p14_final/results/trees/p10_A_full_aligned.fasta) | [FASTA](../results/historical/pre_p14_final/results/trees/p10_B_without_QB044644_1_aligned.fasta) |
| p-distance | [CSV](../results/historical/pre_p14_final/results/tables/p10_A_full_p_distance.csv) | [CSV](../results/historical/pre_p14_final/results/tables/p10_B_without_QB044644_1_p_distance.csv) |
| Comparable sites | [CSV](../results/historical/pre_p14_final/results/tables/p10_A_full_comparable_positions.csv) | [CSV](../results/historical/pre_p14_final/results/tables/p10_B_without_QB044644_1_comparable_positions.csv) |
| Unrooted tree | [Newick](../results/historical/pre_p14_final/results/trees/p10_A_full_nj.nwk) | [Newick](../results/historical/pre_p14_final/results/trees/p10_B_without_QB044644_1_nj.nwk) |
| Tree figures | [PNG](../results/historical/pre_p14_final/results/figures/p10_A_full_nj.png) · [SVG](../results/historical/pre_p14_final/results/figures/p10_A_full_nj.svg) | [PNG](../results/historical/pre_p14_final/results/figures/p10_B_without_QB044644_1_nj.png) · [SVG](../results/historical/pre_p14_final/results/figures/p10_B_without_QB044644_1_nj.svg) |
| MAFFT diagnostics | [Text](../results/historical/pre_p14_final/results/trees/p10_A_full_mafft_diagnostics.txt) | [Text](../results/historical/pre_p14_final/results/trees/p10_B_without_QB044644_1_mafft_diagnostics.txt) |

Summary evidence includes [alignment quality](../results/historical/pre_p14_final/results/tables/p10_alignment_quality.csv),
[species distances](../results/historical/pre_p14_final/results/tables/p10_species_summary.csv),
[species sensitivity](../results/historical/pre_p14_final/results/tables/p10_sensitivity_species_comparison.csv),
[retained-pair sensitivity](../results/historical/pre_p14_final/results/tables/p10_sensitivity_retained_pairs.csv)
and [flagged specimen distances](../results/historical/pre_p14_final/results/tables/p10_QB044644_1_relationships.csv).

The complete pytest suite passed 142 tests before P10 and 157 after P10,
including a local MAFFT smoke test with spaces in the FASTA path. Three pre-existing
BLAST+ integration tests were skipped in both runs because the executables were absent.
The published run took **45.82 s** end to end, including **14.29 s** for A and
**25.84 s** for B in MAFFT. The finalized FASTA, metadata, fold manifests and
earlier experimental outputs were unchanged.

The trees summarize a single marker from this library. Pairwise deletion and
alignment uncertainty can change distances, and uncorrected p-distance ignores
multiple substitutions at the same site. Short internal edges and repeated
barcodes limit resolution. The trees do not estimate divergence times, validate
a classifier, or infer a toxicity category. QB044644.1 taxonomy and inclusion,
identification thresholds, BLAST ranking/filtering and local availability,
remaining P14 work, and P15–P18 shared tasks remain open for team review.
