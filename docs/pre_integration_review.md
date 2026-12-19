# P14-R — Scientific decision review and pre-integration audit

19 December 2026 · `zeynep` · Clean starting commit `1709b43`

This review records the **pre-revision** evidence and recommendations. P14-FINAL records
the team's later decisions, rebuilt data and external BLAST results.
[Finalization report](final_dataset_and_blast_validation.md)

## Verified baseline

The reference loader returned 71 specimens from five species. The counts were 12 *Agaricus bisporus*,
14 *Pleurotus ostreatus*, 9 *Lentinula edodes*, 12 *Agaricus xanthodermus*, and 24 *Amanita phalloides*
(35 edible, 36 poisonous). The FASTA has 33 literal strings and the specimen map assigns 32 haplotype
groups. Both fold manifests have 71 eligible queries. Their reference IDs match the allowed specimen
and haplotype groups exactly. The P09/P10 artifacts and P13 benchmark evidence are present. The
installed MAFFT launcher reported v7.526. Historical P13 evidence records BLAST+ 2.17.0 on Duhan's
machine. Zeynep's adapter could locate none of `blastn`, `makeblastdb`, or `blastdbcmd`.
[Benchmark environment](../results/historical/pre_p14_final/results/tables/benchmark/benchmark_environment.json) · [P10 run evidence](../results/historical/pre_p14_final/results/tables/p10_alignment_quality.csv)

## QB044644.1

| Evidence | Finding and scope |
| --- | --- |
| Original record and metadata | The archived 740 bp Sanger consensus is a direct, unpublished submission labeled *P. ostreatus* (taxon 5322), isolate BBC-PO1 from decayed wood in Bengaluru. It names the collector and date but lists no voucher, culture accession, or chromatograms. The specimen/QC status comes from the recorded isolate provenance. Taxonomy is recorded as `submitted_label`. |
| Marker and QC | GenBank annotates the whole record as one composite rRNA feature. ITSx independently locates SSU 1–32, ITS1 33–302, 5.8S 303–461, ITS2 462–666, and LSU 667–740 in 1-based coordinates. The accepted 634 bp plus-strand interval is 33–666 inclusive. All component FASTAs match the raw bases. The archived ITSx full output has one extra verified LSU base outside the chosen interval. The accepted interval has zero ambiguous bases. No linked UNITE accession or curated taxonomy review entry was found for this accession in the checked files. |
| P09/P10, same sequence | The closest global match is QB228936.1 at 67.02%. Within-*P. ostreatus* identity rises from 94.69% to 99.37% without it. P10 puts QB044644.1 outside the other 13 *P. ostreatus* tips on the longest terminal branch (0.208234). Independent realignment without it lowers mean within-label p-distance from 0.05391 to 0.00363. These analyses reuse the same ITS consensus. |
| Local P13, full-length LOHO | All three methods abstained. NW and SW ranked *P. ostreatus* first (67.02% and 70.59% identity). Local BLAST ranked an *A. xanthodermus* HSP first at 86.03% identity and 42.11% query coverage. The short local match has limited diagnostic value. |
| External evidence | Duhan's dated diagnostic note reports approximately 97–99% remote `core_nt` identity to several *Chalciporus rubinellus* records (EU685111 at 99.05%) and one 100% hit, OM779115, labeled *P. ostreatus*. The repository has the note but no raw hit export, RID, coverage, or full settings to reproduce those percentages. Published literature lists EU685111 as *C. rubinellus*, voucher 191/81. The culture catalogue lists OM779115 as NCT117 under *P. ostreatus* but has inconsistent higher taxonomy fields. These sources document hit provenance and competing labels. None identifies BBC-PO1's voucher. Public NCBI accession pages could not be opened in this review. |

[GenBank archive](../data/raw/ncbi/QB044644.1.gb) · [ITSx coordinates](../results/itsx/p04r4.positions.txt) · [QC log](../results/historical/pre_p14_final/data/processed/qc_log.csv) · [UNITE evidence](../data/raw/unite/verification.csv) · [Duhan's diagnostic notes](data_quality_notes.md) · [Published voucher table](https://pmc.ncbi.nlm.nih.gov/articles/PMC6968548/) · [NCT117 culture catalogue](https://nct.ac.in/ncccc/pleurotus-ostreatus/)

Incorrect labeling and contamination are plausible. The concordant ITS components and clean
consensus make a wrong marker, gross boundary error, or widespread ambiguous bases less likely
explanations. Consensus alone cannot rule out a poor trace, a mixed template, a chimera beyond
the available checks, or a sample swap. Unusual biological variation remains possible, although
the gap to the 13 other same-label specimens and the recorded external hits weaken that explanation.
Independent evidence would come from the source voucher, raw traces, a repeat extraction, or
another locus linked to the same specimen.

| Option | Consequence |
| --- | --- |
| A. Keep 71 only | Preserves the benchmark and its challenging record. Pooled *Pleurotus* summaries remain strongly influenced by one uncertain label. |
| B. Exclude under an independently justified rule | Could improve label validity if voucher or sequence evidence supports exclusion under a rule applied across the library. Excluding this record solely because it is misclassified would inflate the apparent benchmark performance. A decision under a defensible rule would require versioning and revalidating affected results. |
| C. Keep 71 primary and report the 70 sensitivity analysis | Preserves published evidence and shows the effect of the uncertain accession. The reduced results remain conditional on a known, post-hoc omission. |

**Recommend C.** High confidence that the record is anomalous in this library and merits review.
Low confidence in assigning its true species or distinguishing labeling from contamination.

## The 33 strings and 32 groups

Group `hap_80baf9c48aae` contains 19 published *A. phalloides* specimens. The 594 bp KT003193.1 insert
from voucher GDGM 41101 follows contiguous GenBank ITS annotations at 3–596 inclusive. Its ITSx
profile lacked the SSU flank, so QC retained the annotation. The same prefix occurs in the other
18 published members at 592 bp. Their validated same-strand ITSx/GenBank disagreements were local
3′ LSU boundary offsets. KT003193.1's extra terminal `AC` is the start of that flank under those
alternatives. The P10 report lists all 18 shorter specimens. PX306931.1 is a further short
candidate in the map and was excluded from the library on specimen provenance. The grouping code
links selected and documented alternative sequence hashes transitively. This evidence strongly
supports a boundary-normalization explanation for the two strings.
[Archived accession](../data/raw/ncbi/KT003193.1.gb) · [Boundary evidence](../results/tables/p04r3_boundary_decisions.csv) · [Specimen map](../results/historical/pre_p14_final/results/tables/p04_final_specimen_haplotype_map.csv) · [P10 member list](phylogenetic_analysis.md#cross-check-against-p09-and-the-specimen-map)

For those 19 queries, LOSO holds out one biological specimen and leaves 23 same-species references,
including 18 boundary-equivalent group members. It correctly counts these folds as known-barcode.
LOHO excludes all 19 group members from each queried group fold, leaving 52 total references and
five same-species references. Splitting by literal string now would allow the 592/594 bp equivalents
to leak into each other's LOHO reference sets. Grouping could conservatively remove genuinely distinct
haplotypes if an endpoint equivalence were wrong. The exact prefix and independently verified flank
offsets make that risk low for this group. **Recommend retaining the grouping and folds.** A future
jointly approved boundary-normalized release could trim and revalidate the anchor while retaining the
group. A literal-string split has poorer support. [LOSO](../results/historical/pre_p14_final/data/processed/loso_folds.csv) · [LOHO](../results/historical/pre_p14_final/data/processed/loho_folds.csv)

## Thresholds and benchmark evidence

`config.py` leaves `MIN_IDENTITY_PCT`, `MIN_QUERY_COVERAGE_PCT`, and `MIN_MARGIN` at `None`.
NW and SW require explicit numeric arguments. Both rank by identity × query coverage / 100, then
alignment score, then sequence ID. They keep the best reference per species. The winner is
`unknown` if either gate is missed and `ambiguous` if its lead over the next species is at or below
the margin. A single species hit has infinite lead. NW has 100% query coverage by construction.
BLAST applies the same outcome logic to its HSP identity, coverage, and relative bit-score lead.

P13 selected thresholds independently per method, length, scenario, and outer fold using only its
allowed reference pool. Inner rounds exclude the inner query's specimen/haplotype, then simulate
an unseen species by withholding that species. The objective weights species equally and balances
correct names with withheld names. Every saved full-length fold selected **95 / 0 / 0**. The partial
presets vary. For example, 25% LOHO uses identity 65 for NW, 98 for SW, and 98–99 for BLAST. BLAST
selects coverage 80 there. This is internal nested selection. LOSO can intentionally retain another
specimen with the same barcode, and the removed-species round is a proxy without independent
unknown-species queries. [Implementation](../src/evaluation/benchmark.py) · [Full evidence](../results/historical/pre_p14_final/results/tables/benchmark/benchmark_fold_evidence.csv) · [Partial evidence](../results/historical/pre_p14_final/results/tables/benchmark/partial_fold_evidence.csv)

Each cell gives accuracy (%) in NW / SW / BLAST order. Full scenarios have 71 queries and
reduced scenarios 70. All methods receive the same seeded fragment for each query and length.

| Query length | Full LOSO | Full LOHO | Reduced LOSO | Reduced LOHO |
| --- | --- | --- | --- | --- |
| 100% | 98.59 / 98.59 / 98.59 | 98.59 / 98.59 / 98.59 | 100 / 100 / 100 | 100 / 100 / 100 |
| 75% | 97.18 / 97.18 / 97.18 | 97.18 / 97.18 / 97.18 | 98.57 / 98.57 / 98.57 | 98.57 / 98.57 / 98.57 |
| 50% | 69.01 / 97.18 / 95.77 | 70.42 / 97.18 / 95.77 | 70.00 / 98.57 / 97.14 | 71.43 / 98.57 / 97.14 |
| 25% | 0 / 97.18 / 95.77 | 0 / 97.18 / 95.77 | 0 / 98.57 / 97.14 | 0 / 98.57 / 97.14 |

Full-length full-library LOSO returned 48/48 known and 22/23 unseen correctly for each method.
Reduced LOSO returned 48/48 and 22/22. LOHO is entirely unseen-barcode by design. At 50% in the
full LOSO library, known/unseen accuracies were 70.83%/65.22% (NW), 100%/91.30% (SW), and
100%/86.96% (BLAST). At 25% NW withheld all names. One seeded fragment per length, repeated
barcodes, and closely related folds limit generalization. The 70-query scores describe sensitivity,
and the full-length ceiling does not distinguish the methods. [Benchmark metrics](../results/historical/pre_p14_final/results/tables/benchmark/benchmark_metrics.csv) · [Partial metrics](../results/historical/pre_p14_final/results/tables/benchmark/partial_metrics.csv) · [Barcode strata](../results/historical/pre_p14_final/results/tables/benchmark/partial_details.csv)

**Recommend a joint freeze of 95% identity, 80% query coverage, and margin 1 for the full-ITS
demo only.** The 95% value is an internal starting point. The separate coverage gate handles short
local matches, and the no-hit rule still applies.
The 80% and 1 settings are precautionary, with no independently calibrated operating point.
A 94%-identity winner is withheld even with full coverage. A 99%-identity match covering only
40% of the query is likewise withheld. Two passing NW/SW species at rank scores 96.0 and 95.2
are ambiguous. For BLAST margin 1 means a relative 1% bit-score lead, a different unit.
Coverage 80 rejects a small regional local hit but tells nothing about whether a submitted
fragment spans full ITS. Global NW with this preset can reject valid fragments due to gap
columns. Keep the partial-query benchmark as historical evidence. For quantitative validation
of any frozen app rules, set them before testing on new, voucher-backed specimens. If independent
data stay unavailable, continue method-specific nested LOSO/LOHO evaluation with the outer fold
untouched and label it internal. A rank-evidence-only view is an alternative while approval is pending.

## Local BLAST rule and external P14 work

- `build_database` gives `makeblastdb -in - -dbtype nucl -title references -out references` only
  the supplied FASTA, with unique IDs, then compares IDs returned by `blastdbcmd -entry all -outfmt %t`.
  It uses a local directory and disables telemetry. P13 builds the exact manifest-selected database
  for each outer fold. Inner queries search that database, then their holdouts are removed from
  the hits. Bit scores are independent of search-space size, but E-values and hit truncation
  need not be equivalent to independently rebuilding every inner database.
- `blastn -db references` uses `-task blastn -strand plus -dust no -evalue 10 -max_target_seqs 5000
  -num_threads 1`. Fields are `qseqid sseqid nident length qstart qend slen sstart send evalue bitscore`.
  Identity is 100 × identical bases / HSP columns. Query and reference coverage are each 100 ×
  aligned coordinate span / sequence length, with the inclusive BLAST coordinates converted
  to half-open coordinates. The parser assumes increasing endpoints. The shown results are
  for the project's forward-oriented sequences. Test orientation behavior explicitly before claiming
  support for other input orientations.
- HSPs are ranked by descending bit score, ascending E-value, descending query coverage, then
  sequence ID. One HSP survives per subject, without joining segments, then one subject per
  species. The lead is 100 × (best bit score − runner-up bit score) / best bit score. The
  E-value search cutoff and tie-break precede the application gates. The saved BLAST
  `rank_score` column is a shared identity × coverage reporting field. Actual BLAST rank uses
  bit score. Raw scores are method-specific. Runtime tables compare NW/SW alignment work
  with BLAST query process startup included and database build reported separately.

The plan's older Section 7 proposes filter-first BLAST and refers to static validation/test files.
The actual adapter ranks first, and benchmark input uses LOSO/LOHO manifests. For example, if
species A has 220 bits, 94% identity, and 95% coverage, while B has 200 bits, 98% identity,
and 90% coverage, filter-first at 95/80 could report B if it is the sole survivor. Under the current
rule it returns unknown because the strongest hit misses identity. **Recommend keeping rank-first
for this release**, including one HSP per subject and an explicit method-specific margin. It matches
the NW/SW abstention order and preserves the experiment's interpretation. Reversing the order or
combining multiple HSPs would change the decision rule and require fresh validation.
[Local adapter](../src/identification/blast_adapter.py) · [Integration guide](integration_guide.md)

P14 local code, Duhan's local benchmark, and the reference-ID/manifest audit are present. Local
Windows executable verification on Zeynep's machine and a reproducible external evidence set remain
open. No `experiments/blast_comparison.py` or systematic remote hit export exists. After approval,
check one curated query per active species (MH856148.1, PP998784.1, KT003193.1, MH856832.1,
PV501046.1) plus targeted QB044644.1. Use the published ITS intervals, one recorded nucleotide
database and task, and a small labeled set of top hits. Save accessions with versions, query hash
and coordinates, date, database/version or snapshot, parameters, RID if issued, raw TSV and hit
identity, coverage, length, bit score and E-value. Mark exact self hits and aliases, group duplicate
specimen records, and trace the best non-self taxa to curated vouchers and publications. Compare
QB044644.1 with the other same-label control and suitable *Chalciporus* vouchers, recording conflicting
labels. Submit jobs only with team approval. Keep these accession checks separate from local accuracy.

### Windows BLAST+ verification commands

When approved, use NCBI's x64 Windows archive for 2.17.0 to match the recorded benchmark. The
commands keep the software inside ignored `.venv` and set `BLAST_BIN` for the current shell.
[NCBI download directory](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/) · [NCBI package formats](https://www.ncbi.nlm.nih.gov/books/NBK62345/)

```powershell
$root = New-Item -ItemType Directory -Force '.venv/blast-tool'
$archive = Join-Path $root.FullName 'ncbi-blast-2.17.0+-x64-win64.tar.gz'
$url = 'https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.17.0/ncbi-blast-2.17.0+-x64-win64.tar.gz'
Invoke-WebRequest $url -OutFile $archive
Invoke-WebRequest "$url.md5" -OutFile "$archive.md5"
$expected = [regex]::Match((Get-Content -Raw "$archive.md5"), '[a-fA-F0-9]{32}').Value
if ((Get-FileHash -Algorithm MD5 $archive).Hash -ne $expected) { throw 'BLAST+ archive checksum mismatch' }
tar.exe -xzf $archive -C $root.FullName
if ($LASTEXITCODE -ne 0) { throw 'BLAST+ extraction failed' }
$env:BLAST_BIN = (Resolve-Path '.venv/blast-tool/ncbi-blast-2.17.0+/bin').Path
foreach ($tool in 'blastn','makeblastdb','blastdbcmd') { & (Join-Path $env:BLAST_BIN "$tool.exe") -version }
.\.venv\Scripts\python.exe -m pytest -q -rs -p no:cacheprovider tests/test_blast_adapter.py --basetemp=".venv/pytest-local-$([guid]::NewGuid())"
```

The skipped tests are `test_search_reports_coordinates_identity_and_coverage` (space-containing
database path, exact and one-mismatch fragment metrics, coordinate conversion, no-hit outcome),
`test_database_contains_only_the_given_references` (exact stored IDs and no excluded search hits),
and `test_failed_command_is_reported` (real missing-database subprocess error).

## P09/P10 artifacts and integration readiness

Both sets of matrices use the same canonical IDs, symmetric values and expected diagonals. Full
matrices are 71 × 71 with 2,485 unique pairs (535 within), sensitivity matrices 70 × 70 with 2,415
(522 within). P09 B is the exact subset of A after removing QB044644.1, and distance equals 1 −
identity/100. P10 B is an independent alignment. The aligned FASTAs preserve every original ungapped
sequence for the included IDs. The 847/802 column alignments have 26.63%/22.53% gap cells and the
lowest pair counts 520/540. Recomputed p-distances and compared-site counts match saved matrices.
Both Newick files reload as unrooted, with exactly the expected terminals. [P09](genetic_similarity.md) · [P10](phylogenetic_analysis.md)

| Negative branch estimates | Full tree | Reduced tree |
| --- | ---: | ---: |
| Count, all terminal | 26 | 24 |
| Most negative | −0.00034407 | −0.00026134 |
| Median negative value | −0.000000638 | −0.000000330 |
| Absolute magnitude below 0.00001 | 17/26 | 17/24 |
| Absolute magnitude below 0.0001 | 25/26 | 22/24 |

The estimates are small on the tree's roughly 0.4-wide plotted scale. Some are well above floating-point
roundoff and reflect fitting NJ to non-additive distances, consistent with pairwise deletion and varying
alignment denominators. They do not indicate negative evolutionary change. The figures draw them
as dashed red segments at their signed lengths. Most are barely visible at page scale. **Recommend
retaining the signed Newick and current figures**, with a numerical note in the UI and zoomable SVGs.
Adjusting lengths just to make tiny edges visible would distort the branch-length scale. The P10 tree
colors and labels match across scenarios. P09 heatmaps color the measured value and the QB dot plot
uses its own species palette, so those colors should not be treated as a shared UI key. Dense
specimen labels require zoom, while species-level heatmaps and the benchmark curve are readable at
normal width. Single-marker topology and unequal group sizes limit biological interpretation.

| Use | Existing interface or output |
| --- | --- |
| Reference and input | `load_reference_records()`, `load_reference_metadata()`, `normalize_dna_sequence()`, and `parse_fasta_text()`. Use their strict A/C/G/T mode for NW/SW and define the handling of multiple uploaded records. |
| On-demand comparison | `needleman_wunsch(query, reference, scoring)`, `smith_waterman(query, reference, scoring)`, then `identify_species(query, references, algorithm, scoring, ...)` for ranked outcomes. APIs return `predicted_species=None` when withholding a name. CSVs put the status string in that field. |
| Optional local BLAST | `find_program`, `build_database`, `search_database`, `identify_from_hits`. Verify all three executables. Reuse a database keyed to reference revision if enabled. Expose unavailable state. |
| Precomputed analysis | Use P09 species heatmaps first, with specimen CSVs and full-size figures on demand. Show the P10 PNG/SVG trees, alignment quality and Newick downloads. Label full and sensitivity outputs separately. Avoid running pairwise matrices, MAFFT or benchmark folds on interactive requests. |
| Evaluation | `calculate_metrics(y_true, y_pred)` and frozen `results/tables/benchmark/` evidence. Display the existing LOSO/LOHO, full/partial and scenario distinctions. Avoid recalibrating or comparing raw alignment scores in the app. |

The backend is ready for a P15 display-only view once the team opens that task. Named interactive
identification needs numeric rules approved and wired explicitly. Local BLAST is optional pending
installation and smoke tests. P16 should exercise a clean checkout, malformed and ambiguous inputs,
the no-hit path, clearly distinguished scenarios, and graceful BLAST absence. The current app is a
welcome page. The README still includes historical P01 startup wording and the old 76-test milestone.
The plan's older static-split and filter-first wording should be reconciled after the team rules.

**Audit tests** ran in 9.05 s, with **157 passed, 0 failed, 3 skipped**. The real MAFFT smoke test
passed. All 300 P03 raw files matched their manifest. All 30 supplementary committed blobs matched
their manifest, with an existing CRLF-only conversion in the Windows working copies. The finalized
dataset, manifests, experiment code and saved outputs were unchanged against the starting revision.
No expensive benchmark or phylogeny was rerun.

## Team decisions in priority order

| Priority | Current behavior and evidence | Options and recommendation | Effect on existing evidence | Approval |
| --- | --- | --- | --- | --- |
| 1. QB044644.1 | Primary 71 plus sensitivity 70. Unpublished label and discordant analyses. | Keep only A, exclude under independent QC, or retain both. **Retain both**, with the primary 71 and an explicit accession flag. | Preserves comparable baseline results. Exclusion requires a versioned dataset and reruns. | Joint |
| 2. App thresholds and partial inputs | App unset. Full nested benchmark selected 95/0/0. Partial folds choose different gates. | Evidence-only pending approval, provisional 95/80/1 for full ITS, or more calibration first. **Freeze provisional full-ITS gates after approval**, then evaluate on new data. | Keeps P13 historical results tied to their actual rules. App results have their own rule label. | Joint |
| 3. BLAST ranking and availability | Code ranks first, plan proposes filtering first. Three local executable tests skip. | Retain ranking or change it with validation. **Keep rank-first and verify local executables**, leaving BLAST optional until Zeynep's smoke tests pass. | Preserves P13 decision order. A changed order would need new performance estimates. | Joint for rule and availability |
| 4. Finish P14 external checks | Dated preliminary note with no archived remote hit table. Reference-ID/manifest audit complete. | Defer or run the small accession-based comparison. **Approve the scoped external comparison** and record raw results and provenance. | Adds a QC evidence layer without pooling remote results into P13. | Joint before job submission |
| 5. Boundary-equivalent haplotype | 19 members, exact 592 bp prefix and one 594 bp boundary variant. | Keep grouping, normalize the anchor in a new release, or split literal strings. **Keep grouping and publication**, so the 592/594 bp variants stay together in LOHO. | Existing FASTA, folds and experiments remain comparable. Normalizing a future release requires revalidation. | Joint before any change |
| 6. Trees and P15–P18 | Signed unrooted trees, precomputed analyses and no UI integration. | Keep signed outputs or add a separately labeled visualization adjustment. **Keep current artifacts**, add zoom and context, and confirm the P15/P16 handoff and remaining P17/P18 schedule. | Displays existing evidence as produced. UI integration remains a separate task. | Joint |
