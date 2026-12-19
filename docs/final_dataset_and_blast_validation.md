# P14-FINAL — Active ITS dataset and BLAST validation

19 December 2026 · Zeynep and Duhan · Starting revision `88f643d` on `zeynep`

## Approved reference revision

The team approved excluding QB044644.1 from the active library while preserving its submitted
taxonomy, archived GenBank record, ITSx evidence and prior results. Verification matched the
740 bp GenBank file and canonical raw-sequence hash against the collection manifest, resolved
the exact accession version through metadata, and compared the published 634 bp ITS against
the forward raw slice at bases 33–666. ITS1 (33–302), 5.8S (303–461), and ITS2 (462–666)
matched their archived ITSx FASTAs. The published ITS matches the forward slice and differs
from its reverse complement. The hash convention canonicalizes strands for grouping, while
the extracted sequence preserves the validated forward orientation. No preprocessing defect
was found. The accession has an unpublished isolate label and no deposited voucher was found
in the archived record. The conservative exclusion concerns unresolved taxonomy or provenance.
[Archived GenBank](../data/raw/ncbi/QB044644.1.gb) · [ITSx positions](../results/itsx/p04r4.positions.txt) · [Pre-integration evidence](pre_integration_review.md)

Publication applies the versioned [exclusion ledger](../data/reference_exclusions.csv) after
extraction and grouping. The QC log retains the accession, sequence evidence and submitted
label with status `rejected` and reason `p14_unresolved_taxonomy_or_provenance`. The
species remains active. The 330 raw records and original ITSx artifacts stay in place.
The historical 71-specimen release and its distinct 70-specimen sensitivity artifacts
are stored in the [pre-revision archive](../results/historical/pre_p14_final/README.md).

| Species | Category | Specimens | Assigned haplotype groups |
| --- | --- | ---: | ---: |
| *Agaricus bisporus* | Edible | 12 | 6 |
| *Pleurotus ostreatus* | Edible | 13 | 9 |
| *Lentinula edodes* | Edible | 9 | 7 |
| *Agaricus xanthodermus* | Poisonous | 12 | 5 |
| *Amanita phalloides* | Poisonous | 24 | 4 |
| **Total** | **34 edible, 36 poisonous** | **70** | **31** |

There are **32 literal DNA strings**. The 594 bp KT003193.1 annotation and the identical
592 bp ITSx prefix in 18 other specimens remain together in `hap_80baf9c48aae`. The
two additional terminal bases are a documented boundary equivalent. Rebuilt LOSO and
LOHO manifests each have 70 eligible queries. LOSO has 48 known-barcode and 22 unseen-barcode
queries. LOHO has 70 unseen-barcode queries and removes the full boundary-equivalent
group wherever relevant. Every fold retains its query species.
[Composition](../results/tables/p04_final_dataset_summary.csv) · [QC log](../data/processed/qc_log.csv) · [Haplotype map](../results/tables/p04_final_specimen_haplotype_map.csv) · [LOSO](../data/processed/loso_folds.csv) · [LOHO](../data/processed/loho_folds.csv)

## Active P09 and P10

The canonical P09 run reuses the archived reduced matrix after verifying the original
specimen sequences, metadata, order, and shared NW scoring (+2/−1/−2). Both matrices
are 70 × 70 with 2,415 unique pairs. Mean identity is **99.56%** within species
(522 pairs) and **69.60%** between species (1,893 pairs). The largest between-species
identity is 92.68%. The lowest within-species identity is 96.13%.
[P09 method and active files](genetic_similarity.md)

P10 reuses the archived independently realigned 70-specimen FASTA. The reuse check
confirmed MAFFT v7.526, `--auto --nuc --thread 1 --inputorder`, and all 70 species-ordered
ungapped inputs. P10 recalculates p-distance and comparable-site counts and rebuilds the
unrooted 70-tip NJ tree. The alignment has **802 columns** and **22.53% gaps**.
Mean distances are 0.00205 within species and 0.30530 between species. Both matrices
are 70 × 70. The tree retains **24 negative terminal branches**, minimum −0.00026134,
and current PNG/SVG figures label the active reference library.
[P10 method and active files](phylogenetic_analysis.md)

## Identification and local evaluation

The provisional full-ITS application settings are **95% identity / 80% query coverage / margin 1**.
Passing identity and coverage includes exact equality. A lead of 1 is still ambiguous.
NW/SW use rank-score points, with rank score = identity × query coverage / 100.
BLAST uses 100 × (best species bit score − runner-up species bit score) / best species bit
score. BLAST ranks by bit score, then E-value, query coverage and sequence ID. It retains one
HSP per reference and one reference per species before applying the winner's gates. A weak
winner remains unknown rather than yielding to a lower-ranked hit. NW/SW also rank before
the final decision. Their raw alignment scores and BLAST bit scores have different meanings.
Strict query validation and the existing result models are unchanged.

**Track A** uses the existing inner-fold procedure on the regenerated LOSO/LOHO reference sets.
It excludes the held-out specimen from calibration and, for LOHO, its entire group. The inner
rounds withhold a validation haplotype and simulate an unseen species. **Track B** applies
the fixed application policy to the same outer-fold alignments and hits. It evaluates a
policy chosen with prior knowledge of this library and provides no independent accuracy estimate.
Both use the same deterministic contiguous fragments and unchanged full-length references.
Published confusion tables include unknown and ambiguous columns. Overall accuracy and macro
metrics count either outcome as a failure to name the known species. Identification rate
uses all queries as denominator. Accuracy among named predictions uses only named outcomes.
Named outcomes, barcode strata, and timings are available in each track's detail tables.
[Track A](../results/tables/benchmark/benchmark_details.csv) · [Track B](../results/tables/benchmark/application/benchmark_details.csv)

For full-length ITS, all three methods named **70/70** correctly in both schemes and both tracks.
There were zero unknown, ambiguous, or incorrectly named full-length predictions, with macro F1 1.00
in each cell. Full-length LOSO correctly named all 48 known and 22 unseen barcode queries.
Full-length LOHO correctly named all 70 unseen barcode queries. Each cell below gives the number
correctly named out of 70 in NW / SW / BLAST order.

| Query length | Track A, LOSO | Track A, LOHO | Track B, LOSO | Track B, LOHO |
| --- | --- | --- | --- | --- |
| 100% | 70 / 70 / 70 | 70 / 70 / 70 | 70 / 70 / 70 | 70 / 70 / 70 |
| 75% | 69 / 69 / 69 | 69 / 69 / 69 | 0 / 70 / 70 | 0 / 70 / 70 |
| 50% | 49 / 69 / 68 | 50 / 69 / 68 | 0 / 69 / 69 | 0 / 69 / 69 |
| 25% | 0 / 69 / 68 | 0 / 69 / 68 | 0 / 69 / 70 | 0 / 69 / 70 |

Under the fixed policy, NW returned unknown for every partial query. At 50%, SW and BLAST
each returned one unknown in both schemes. At 25%, SW returned one ambiguous in each scheme.
No fixed-policy prediction was incorrectly named. In the nested track, NW incorrectly
named one 50% query per scheme and abstained on the remaining unsuccessful queries.
The full and partial runs took **358.09 s** and **420.96 s**. Full-length LOSO mean query
times were 692.9 ms NW, 739.7 ms SW and 48.8 ms BLAST. BLAST query process startup is
included and database preparation is logged separately. The fixed preset is scoped to full ITS.
Global NW includes gap columns and can reject fragments that local methods identify. This
five-species benchmark includes repeated barcodes and has no independent out-of-library species.
[Nested partial evidence](../results/tables/benchmark/partial_details.csv) ·
[Fixed partial evidence](../results/tables/benchmark/application/partial_details.csv) ·
[Confusion tables](../results/tables/benchmark/partial_confusion.csv)

The official Windows BLAST+ **2.17.0+** package was extracted into ignored `.venv/blast-tool/`
and checked against NCBI's published archive checksum. Python successfully invoked
`makeblastdb`, `blastdbcmd` and `blastn`. All three previously skipped executable tests
passed. Use the executable directory in `BLAST_BIN` or PATH.
[Official pinned download](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.17.0/) · [Setup commands](pre_integration_review.md#windows-blast-verification-commands)

## External NCBI validation

One scoped six-query web search returned 10 hit clusters per query (77 accession
descriptions across 60 clusters). Query records were chosen to cover the five active species
with culture/strain, voucher or isolate provenance available in the archive, plus the excluded
accession as a diagnostic. The inputs are the extracted ITS strings. The date was 19 December
2026, RID **JD8T0GUF014**, BLASTN 2.18.0+, database `core_nt`, word size 11, E-value cutoff
0.05, match/mismatch +2/−3, gap open/extend 5/2 and lookup masking on. No organism filter
was applied. The result export retains accession versions, names, settings, alignment
coordinates and scores. The derived table gives identity from the best HSP and query coverage
as the union across HSPs in each cluster. It flags exact accession self hits and retains
all cluster members with their labels. Cluster members and identical barcodes are not counted
as independent specimens.
[Search](https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&RID=JD8T0GUF014) · [Query FASTA](../results/tables/p14_external/queries.fasta) · [Provenance](../results/tables/p14_external/query_manifest.csv) · [Search settings](../results/tables/p14_external/search.json) · [Original JSON](../results/tables/p14_external/JD8T0GUF014-Alignment.json) · [Hit table](../results/tables/p14_external/hits.csv)

| Query | First listed non-self accession | Reported species | Identity / coverage | E-value / bits |
| --- | --- | --- | --- | --- |
| MH856148.1, 649 bp | PV109216.1 | *A. bisporus* var. *bisporus*, CIRM-BRFM 2742 | 100% / 100% | 0 / 1171.67 |
| PP998784.1, 651 bp | PP782119.1 | *A. xanthodermus*, isolate 1a | 100% / 100% | 0 / 1175.28 |
| KT003193.1, 594 bp | PV544757.1 | *A. phalloides*, voucher Ap9 | 100% / 100% | 0 / 1072.49 |
| MH856832.1, 667 bp | PQ613360.1 | *L. edodes*, voucher JBRI-M19-890 | 100% / 100% | 0 / 1204.13 |
| PV501046.1, 587 bp | QB373726.1 | *P. floridanus*, isolate ICDF | 99.83% / 100% | 0 / 1055.36 |
| QB044644.1, 634 bp (diagnostic) | OM779115.1 | *P. ostreatus*, strain NCT117 | 100% / 100% | 0 / 1144.62 |

Several hits tie. The active *Pleurotus* representative also had a same-label hit at **99.83% /
100%** (QB440024.1), tied with the *P. floridanus* hit. The diagnostic QB044644.1 matched
OM779115.1 and ON853614.1 over all 634 bases in one hit cluster and had a self-hit. The next
cluster includes *C. rubinellus* EU685111.1 (voucher 191/81), **99.05% identity at 100% coverage**,
and *P. ostreatus* MW192494.1 (voucher 44). Distinct labels within nearly identical clusters
document an external annotation conflict. They cannot establish whether the submitted isolate
was mislabeled, contaminated, or has another provenance problem. The absence of its voucher
or trace evidence still matters. This small lookup is a cross-check of accession labels and
barcodes. It is separate from the local benchmark and does not estimate accuracy on new species.
[Published EU685111 voucher provenance](https://pmc.ncbi.nlm.nih.gov/articles/PMC6968548/) · [NCT117 catalogue](https://nct.ac.in/ncccc/pleurotus-ostreatus/)

## Reproduce and hand off

From the repository root after installing the workspace-local tools:

```powershell
$env:BLAST_BIN = (Resolve-Path '.venv/blast-tool/ncbi-blast-2.17.0+/bin').Path
$env:MAFFT_EXE = (Resolve-Path '.venv/mafft-tool/mafft-win/mafft.bat').Path
.\.venv\Scripts\python.exe -m scripts.prepare_data --publish-final
.\.venv\Scripts\python.exe -m scripts.run_analysis --reuse-historical
.\.venv\Scripts\python.exe -m scripts.run_phylogeny --reuse-historical
.\.venv\Scripts\python.exe -m experiments.identification_benchmark
.\.venv\Scripts\python.exe -m experiments.partial_sequence_test
.\.venv\Scripts\python.exe -m experiments.benchmark_figures
.\.venv\Scripts\python.exe -m pytest -q -rs -p no:cacheprovider --basetemp=".venv/pytest-local-$([guid]::NewGuid())"
```

The standard analysis commands without `--reuse-historical` compute pair identities and
the MAFFT alignment from the active reference FASTA. To repeat the external search, upload
the versioned query FASTA to NCBI Nucleotide BLAST, select `core_nt`, **Somewhat similar
sequences (blastn)** and the settings recorded above. Set **Max target sequences** to 10.
Download **Download All → Single-file JSON** and keep the returned RID and date. External
database contents can change.
[Official NCBI search](https://blast.ncbi.nlm.nih.gov/Blast.cgi?PAGE_TYPE=BlastSearch&PROGRAM=blastn)

P15 can use `load_reference_records()`, the strict query validator, existing identification
APIs with numeric defaults from `config.py`, and the active P09/P10 and benchmark artifacts.
P16 can check optional BLAST availability and ensure active and historical views stay distinct.
Both tasks remain unstarted. The academic ITS results carry no claim about edibility or
toxicity, and the application thresholds do not generalize beyond the evidence reviewed.

The pre-change suite had 156 passes, three expected BLAST skips, and one Windows MAFFT version
timeout during tool setup. The final suite with both executable paths configured passed
**164 tests in 7.55 s**, with zero failures and skips. A repeat publication matched all
11 checked output hashes byte-for-byte. All 330 raw files match their manifest SHA-256.
The supplementary checkout copies were restored to the exact committed LF bytes. Ninety-one
historical files were verified against their original Git blobs, accounting for Windows text
line endings. Both benchmark tracks used their regenerated folds and identical match evidence.
Git diff checks passed.
