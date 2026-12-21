# Shared technical decisions

## P01 foundation

- **Repository layout.** Import shared code through `src` and run commands from the repository root. Keep the initial Streamlit page in `app.py`, future view code in `src/ui`, and future algorithms in their own packages. Package initializers and `.gitkeep` files let both students start from the same layout after checkout.
- **Configuration.** Resolve paths from the location of `config.py` so moving a checkout requires no path edits. `DEFAULT_SCORING` uses the defaults declared in `ScoringConfig`. To try different scores, pass a new `ScoringConfig` to the algorithm. Quality limits are pending P04 and identification thresholds are pending P13. When P11 is implemented, its identification function will take explicit thresholds as specified in the plan.
- **Model and file contracts.** Standard-library dataclasses give both developers shared typed records. Alignment results use zero-based, half-open spans and percentage values from 0 to 100. The data formats remain as defined in Section 3, and Section 5 specifies how an unknown or ambiguous outcome is represented in a predictions CSV.
- **Dependencies and attribution.** Use a Python 3.12 virtual environment with the eight approved direct dependencies. P01 deferred version pins. Streamlit provides page rendering and pytest runs the smoke tests. The team owns the project code and will document its alignment implementations separately from future Biopython comparisons.

## Local P01 verification

On 10 December 2026, all eight direct dependencies installed and imported on Windows x64 using a Python 3.12.10 virtual environment. The shared requirements were unpinned at the time.

| Dependency | Verified version |
| --- | --- |
| biopython | 1.88 |
| numpy | 2.5.5 |
| pandas | 3.1.2 |
| matplotlib | 3.11.2 |
| seaborn | 0.13.2 |
| scikit-learn | 1.10.0 |
| streamlit | 1.68.0 |
| pytest | 9.2.0 |

`python -m pip check` reported no broken requirements. `python -m pytest -q` passed all three tests. `python -m streamlit run app.py` served the app and its health endpoint on the loopback interface. Streamlit's app test verified the rendered title, description, development notice, and consumption warning.

## P02-R evidence and scope proposal

- **Evidence convention.** The two research CSVs retain their original rows and schemas. New records and query snapshots are dated 11 December 2026. Preliminary passes reflect a representative accession screen. Repeated specimens and exact matches of a bounded ITS interval remain linked even when raw sequence lengths, flanks, submission identifiers or repositories differ. Final region normalization and grouping belong to P04.
- **Proposal pending Zeynep and Duhan's approval.** Screen the collection using *Lentinula edodes* in place of *Amanita caesarea*, aiming for 15 independent usable records per species and 90 in total if the evidence supports it. This retains six species and 3/3 academic category balance. The shiitake records have stronger specimen evidence than the limited *A. caesarea* pool. The substitution sacrifices the same-genus *Amanita* comparison. *O. olearius* coverage and SH conflicts and the small number of observed *A. phalloides* ITS groups could constrain the target. The existing catalog remains provisional until the two students decide. [P02-R report](species_research.md#p02-r--species-selection-refinement-11-december-2026)

## P02-R2 proposals pending team approval, 12 December 2026

- **Dataset.** Recommend Option C with *Amanita muscaria* in place of *Omphalotus olearius* in the P02-R proposal. The new 78-record audit informs a conditional 15-per-species planning target and a preferred 20–30 independent usable sequences where grouping allows. Resolve narrow fly-agaric assignments and *A. phalloides* sequence diversity first. The prior evidence remains in the tables and the provisional catalog awaits both students' approval. [Species recommendation](species_research.md) · [Options](../results/tables/species_selection_options.csv)
- **Classification benchmark.** Keep the team's Python/NumPy Needleman–Wunsch and Smith–Waterman implementations. Add an adapter to the official `blastn` and `makeblastdb` executables in P14 and reuse the shared P13 evaluation. All three receive the same validation and test inputs and the same reference library. Freeze method-specific ranking and thresholds before test. Record identity, coverage, predictions, accuracy, precision, recall, Macro F1, confusion matrices and runtimes. A separate P14 remote NCBI BLAST comparison uses an external database and records its date, database and possible record overlap. [Original BLAST paper](https://pubmed.ncbi.nlm.nih.gov/2231712/) · [BLAST+ manual](https://www.ncbi.nlm.nih.gov/books/NBK279690/)
- **MSA and tree.** Zeynep extends P10 with a MAFFT adapter, conserved and variable column summaries, and a documented p-distance matrix computed over comparable A/C/G/T sites. Biopython builds the Neighbor Joining tree from those distances. The tree describes relationships inferred from ITS. MAFFT supplies a reference alignment, and the classification comparison remains NW, SW and local BLAST+. [MAFFT](https://mafft.ddbj.nig.ac.jp/alignment/software/) · [Bio.Phylo](https://biopython.org/docs/latest/Tutorial/chapter_phylo.html)
- **Windows feasibility.** NCBI publishes a Windows x64 BLAST+ installer and MAFFT publishes a Windows x64 archive with a command-line batch launcher. Both are external executables and are documented separately from Python dependencies. Later integration should capture tool versions, verify launchers and paths with spaces, and use small FASTA checks. This round verified the documentation and distribution listings. Runtime checks belong to P10, P14 and P16. [NCBI BLAST+ downloads](https://ftp.ncbi.nlm.nih.gov/blast/executables/LATEST/) · [MAFFT Windows guide](https://mafft.ddbj.nig.ac.jp/alignment/software/windows_without_cygwin.html)

## P03 · Species approval and pilot verification, 12 December 2026

- **Approved scope.** Zeynep and Duhan approved Option C. The single catalog for both collection modes lists *A. bisporus*, *P. ostreatus*, *L. edodes*, *A. xanthodermus*, *A. phalloides* and *A. muscaria*. The earlier alternatives and exact pilot selection remain in the research tables and collection plan. The planning targets are 15, 20 and 30 independent usable sequences per species. This approval covers the species scope. [Approved catalog](../data/species.csv)
- **Pilot.** Verified all 36 live GenBank files and their manifest rows, including 23 likely-complete accessions without manual-review flags. Offline replay reused all 36. [Collection results](data_collection.md)

## P03 · Expanded collection audit, 12 December 2026

- **Recovery and closure.** The initial expanded run produced 289 verified files. Live recovery added all eight rate-limited records and three replacements for TLS project masters. All 300 final files, 50 per species, match the final selection and manifest. The *L. edodes* write error left a stale summary row. It was reconciled against the local archive and the cause of the access denial remains unconfirmed. [Original failure record](../data/raw/ncbi/initial_expanded_failures.csv)
- **P04 handoff.** Begin QC with the verified archive. Review narrow *A. muscaria* assignments, the repeated *A. phalloides* ITS group, and the *A. xanthodermus* SH discrepancies before assessing split feasibility or independent sample targets. [Species audit](data_collection.md)

## P04 · Quality control and feasibility, 12 December 2026

- **Boundaries and alphabet.** Require reliable, continuous ITS1–5.8S–ITS2 and a supported strand. Use individually annotated components, supported rRNA flank edges or a unique exact match to an annotated ITS span. Accept A/C/G/T in the extracted interval. Existing records support no universal length cutoff for the six taxa. [Methods and evidence](data_preprocessing.md)
- **Taxonomy and grouping.** Preserve the submitted labels, hold the two *A. xanthodermus* UNITE conflicts and review *A. muscaria* per voucher. OR058506.1 has positive published taxonomic evidence and unresolved interval boundaries. Connect exact ITS, accession versions and specimen relationships transitively. [Taxonomy review](../results/tables/taxonomy_review.csv) · [Duplicate groups](../results/tables/duplicate_groups.csv)
- **Finalization deferred.** The 300 records yielded 24 bounded extracts, 19 accepted, 171 rejected and 110 on review. The accepted records represent one *A. phalloides* group. The 15-per-species minimum and approved species list remain in force. The seed-42 split implementation is available after the team verifies feasibility. The shared alignment and downstream methodology are preserved. [P04 feasibility](data_preprocessing.md#feasibility-and-p04-continuation)

## P04-R · Profile extraction and recovery, 12 December 2026

- **ITSx and source evidence.** ITSx 1.1.3 ran on all 300 frozen GenBank accessions. Import requires adjacent, raw-verified component positions and FASTAs. Documented LSU overhangs and boundary disagreements are tracked separately. External QC-only references and connected archive records are held out of the analysis pool. [Run evidence](../results/itsx/README.md) · [QC reference panel](../data/its_qc_references.csv)
- **Recovery decision pending.** Revised QC yields 92 intervals, 46 accepted accessions and 30 independent groups. Preserve the approved full marker and six species. Recommend small, targeted supplementary collection once the team reviews the per-species deficits. Evaluate a separate ITS2 benchmark only as a team-approved alternative. Final splits remain blocked. [Before and after](../results/tables/its_extraction_comparison.csv) · [Recovery options](data_preprocessing.md#dataset-recovery-options)

## P04-R2 · Marker feasibility and targeted recovery, 12 December 2026

- **Review and specimen provenance.** WDG4 gains a published specimen link and one full-ITS analysis group. All 20 full-ITS boundary disagreements remain held. The shorter marker preserves taxonomic holds and uses its own QC reference overlap hashes. [Accession decisions](../results/tables/p04r2_review_decisions.csv)
- **Keep full ITS for recovery.** Full ITS has 31 groups and ITS2 has 27. ITS2 recovers 36 records partial for the full marker, but reference overlap removes the only eligible *A. muscaria* group. Neither marker reaches ten groups per class. The six approved species and 15-group target remain in effect. [Marker comparison](../results/tables/marker_feasibility_comparison.csv)
- **Bounded supplement and approval.** The collector is ready for a targeted first batch of 20 per deficient species in a separate archive. The attempted command stopped before querying NCBI because the contact email was unavailable. Publication awaits team approval of the marker, scope, size and evaluation. [Recovery summary](../results/tables/dataset_recovery_summary.csv)

## P04-R3 · Offline dataset recovery and evaluation feasibility, 12 December 2026

- **Implemented preprocessing changes (offline audit on the frozen 300-record archive).**
  - **Specimen vs. haplotype grouping.** Separate verified biological specimen groups (`specimen_group`), haplotype groups (`haplotype_group`), and legacy P04-R2 transitive leakage groups (`leakage_group`) are computed in `src/data/preprocessing.py`. Repeat records from one biological specimen collapse to a single specimen unit (e.g., *L. edodes* `MP15` 4 records → 1 specimen), verified independent specimens sharing an identical ITS barcode are retained separately while sharing one `haplotype_group`, records lacking corroborated specimen provenance stay `uncertain` on review, and cross-species conflicts remain held. Additional mappings live in `results/tables/p04r3_specimen_haplotype_map.csv` without modifying the shared `metadata.csv` schema.
  - **Boundary standardization.** `src/data/itsx.py` records validated SSU/LSU flanking spans from the saved ITSx 1.1.3 run, and `reconcile_boundary_decision()` selects validated ITSx coordinates only when both calls share strand, ITSx covers a complete contiguous ITS1–5.8S–ITS2 interval inside the GenBank span, and the difference is a local flanking rRNA junction shift (≤10 bp and <50% of the validated flank). All 20 P04-R2 disagreements (19 *A. phalloides* 2 bp LSU shifts + `OM859367.1` 4 bp LSU shift) standardized cleanly, recovering 18 accepted *A. phalloides* records while holding `PX306931.1` (uncertain specimen) and `OM859367.1` (*A. karstomyces* taxonomy hold). Preserved `alternative_its_hashes` keep annotation-only `KT003193.1` (594 bp) linked with the 19 standardized 592 bp records in one biological haplotype.
  - **Role-aware external QC-reference checks.** `hold_qc_reference_overlaps()` distinguishes `qc_only`, `archive_provenance`, `parameter_tuning`, `identification_library`, and `evaluation_query` roles. Same-specimen aliases (matching accession stem, `original_accession`, or normalized voucher) and `parameter_tuning` overlaps trigger review holds. Barcode-only matches to `qc_only` controls record `qc_only_barcode_match` provenance without auto-excluding independent specimens. In full ITS, all 9 *A. xanthodermus* records matching Spanish voucher `KM657923.1` remain held solely because of the preserved *A. xanthodermus* / *A. karstomyces* UNITE SH conflict. In ITS2, `OR058506.1` (*A. muscaria*) was recovered (0 → 1 accepted).
- **Measured results (full ITS, 300 raw records; P04-R2 baseline archived in `results/tables/p04r2_baseline/`).** Complete intervals increased 92 → 112, accepted records 47 → 65, and verified independent specimens reached **62** across **31** unique accepted haplotypes: *A. bisporus* 12 (6 haplotypes), *P. ostreatus* 14 (10), *A. phalloides* 24 (4), *L. edodes* 7 (6), *A. xanthodermus* 4 (4), *A. muscaria* 1 (1). Five of six species support both LOSO (61/62 specimens: 39 known-barcode, 22 unseen-barcode) and LOHO (61/62 specimens). *A. muscaria* (1 specimen, 49 taxonomy holds) cannot support either LOSO or LOHO. All 300 raw GenBank SHA-256 checksums are unchanged and 50 offline pytest tests pass. [P04-R3 comparison](../results/tables/p04r3_comparison.csv) · [Boundary ledger](../results/tables/p04r3_boundary_decisions.csv) · [Candidate evaluation folds](../results/tables/p04r3_evaluation_folds.csv)
- **Proposals awaiting joint approval (Zeynep and Duhan) — updated in P04-R4.** See the P04-R4 decision record below for the jointly approved methodology items and the remaining P04-FINAL gates. [Preprocessing report](data_preprocessing.md#p04-r3--specimen-and-haplotype-recovery-and-losoloho-feasibility)

## P04-R4 · Joint approval of evaluation methodology and *Chlorophyllum molybdites* replacement, 12 December 2026

- **Jointly approved decisions (Zeynep and Duhan).**
  1. Retain full ITS1–5.8S–ITS2 as the primary DNA barcode.
  2. Replace the 15-haplotype-group minimum with a planning target of **8–12 verified independent biological specimens per species** (preserving additional valid specimens and reporting class sizes with macro metrics).
  3. Retain verified independent specimens that share an identical ITS barcode while collapsing repeat accessions of the same specimen.
  4. Adopt **LOSO** as the primary evaluation and **LOHO** as the secondary evaluation where feasible, using `p04r3_evaluation_folds*.csv` alongside the existing fixed FASTA/metadata contract.
  5. Replace *Amanita muscaria* with ***Chlorophyllum molybdites*** as the third poisonous species, **subject to actual biological feasibility verification (≥8 verified full-ITS specimens)** after live GenBank retrieval and ITSx/P04-R3 QC.
- **Publication-first candidate preparation and historical archive preservation.**
  - Compiled [p04r4_chlorophyllum_candidates.csv](../data/p04r4_chlorophyllum_candidates.csv) with **22 peer-reviewed GenBank ITS accession stems** across five continents (Ge et al. 2018 `PMC5904524`, Sysouphanthong/Rizal `MFLU`, Dutta et al. `CUH`, Maubet et al. `FACEN`, `MEL`, `TENN`, Johnson & Vilgalys / Vellinga `U85303`) plus the **9 Thailand vouchers** from Parnmen et al. (2025, `PMC11905836`: `D21`, `SWU-C01`, `D328`, `D357`, `D392`, `D407`, `D449`, `SWU-C02`, `SWU-C03`) recorded as `voucher_query` leads (no invented accession numbers).
  - Updated `src/data/supplementary_collection.py` to resolve curated publication accessions first, `src/data/preprocessing.py` and `src/data/dataset_split.py` to preserve all 300 original P03 GenBank files (including all 50 *A. muscaria* records) while marking retired species `benchmark_scope = historical_inactive` outside active LOSO/LOHO pools, and `scripts/prepare_data.py` with a guarded `--finalize-replacement` check that blocks editing `data/species.csv` until *C. molybdites* achieves ≥8 verified full-ITS specimens.
- **Current status (updated after 20-record live audit, 12 December 2026).** Fixed `UnboundLocalError` on `marker` in `scripts/prepare_data.py` with a CLI regression test. Zeynep downloaded 20 *C. molybdites* records (0 failures) and ran ITSx 1.1.3 on the 320-record combined archive (`.venv/p04r4-itsx`, 317 fungal ITS detections, 0 chimeras). Offline QC verified that **20/20** downloaded phylogenetic paper records are genuinely **partial ITS** (10 Ge et al. missing LSU & ~10 bp 3' ITS2; 5 Thailand/India/Australia missing SSU & 5' ITS1; 5 Paraguay/India missing both flanks), yielding **0 complete full-ITS intervals and 0 verified specimens**. `--finalize-replacement` correctly blocked updating `data/species.csv`. Because **65/65 (100%)** of accepted full-ITS records in the 300-record archive declare SSU/18S + LSU/28S + `"complete sequence"` in their GenBank title, `data/p04r2_collection_queries.csv` and `src/data/supplementary_collection.py` now require `COMPLETE_FLANK_CLAUSE` for full-ITS selection.

## P04-FINAL · Five-species scope revision and dataset finalization (12 December 2026)

- **30-record *Chlorophyllum molybdites* outcome and five-species scope decision.** Expanding the supplementary *C. molybdites* batch to all 30 candidates (0 download failures, 0 SHA-256 mismatches) and running ITSx 1.1.3 across all 330 archived records yielded only **1** complete verified specimen (`PZ466444.1`, 667 bp, 1 haplotype; 20 partial ITS rejections, 9 unresolved boundaries), making *C. molybdites* infeasible for both LOSO and LOHO. Rather than starting another open-ended species collection cycle before the December 25 deadline, the team approved finalizing a scientifically defensible **five-species active catalog** (`data/species.csv`): three edible (*Agaricus bisporus*, *Pleurotus ostreatus*, *Lentinula edodes*) and two poisonous (*Agaricus xanthodermus*, *Amanita phalloides*). Both *Amanita muscaria* (50 historical P03 files) and *Chlorophyllum molybdites* (30 supplementary files) remain preserved unchanged on disk as `benchmark_scope = historical_inactive` and are excluded from the published active FASTA, metadata, and evaluation folds. The 3+2 category imbalance is documented explicitly as a study-scope limitation; the project remains an academic species identification study (not a toxicity classifier or consumption-safety tool) and uses macro-averaged metrics alongside per-species counts.
- **Voucher-backed taxonomy hold resolutions.** Added an explicit `resolved_sh_conflict` curation state in `src/data/preprocessing.py` and `data/its_taxonomy_evidence.csv` so reviewed UNITE Species Hypothesis discrepancies can be resolved only with peer-reviewed voucher/sequence evidence while preserving the original UNITE SH and taxon label in `results/tables/taxonomy_review.csv` (unreviewed `"supported"` entries still cannot override a conflicting SH):
  - *Lentinula edodes*: resolved `MH856832.1` (`CBS:226.51`, 0/667 bp diffs vs. `PP923909.1`) and `MH859349.1` (`CBS:454.69 / IFO 8340`, 1/667 bp diff vs. `PV501006.1`, distinct haplotype); both are published Westerdijk CBS cultures (Vu et al. 2019) whose coarse `Agaricomycetes` SH is not a species contradiction (**7 → 9 verified specimens**, **6 → 7 unique haplotypes**).
  - *Agaricus xanthodermus*: resolved `PP998784.1` (`HAY-F-007314`, California) and its 7 verified independent voucher peers (`PZ179932.1`, `PZ179936.1`, `PZ239150.1`–`PZ239153.1`, `PZ454499.1`), all matching published Spanish *A. xanthodermus* voucher `LAPAG387` (`KM657923.1`, Bashir et al. 2021) at **0/651 bp (100.00%)** and differing from *A. karstomyces* holotype `ZRL2011048` (`KM657899.1`) at **8/651 bp (98.77%)** (**4 → 12 verified specimens**, **4 → 5 unique haplotypes**). Unresolved holds `OM859367.1` (`taxonomy_hold`, 5 diffs from `LAPAG387` and 12 from `ZRL2011048`) and `OR676996.1` (`specimen_provenance_unresolved`) remain excluded.
- **Final dataset publication and evaluation contract.** Removed the obsolete 15-haplotype static-split blocker for the approved revised methodology and published the deterministic five-species benchmark via `python -m scripts.prepare_data --publish-final` using the archived 330-record ITSx outputs (`results/itsx/p04r4.*`): **71 verified independent biological specimens** (from 74 accepted active records) and **32 unique full-ITS haplotypes**, with every active species meeting or exceeding the 8–12 practical target and supporting both **LOSO (71/71 eligible: 48 known-barcode, 23 unseen-barcode)** and **LOHO (71/71 eligible)**. Published `data/processed/reference.fasta`, `data/processed/metadata.csv` (exact shared 11-column schema, `region="ITS_full"`, `split="reference"`), `data/processed/loso_folds.csv`, `data/processed/loho_folds.csv`, `data/processed/qc_log.csv`, summary tables, and figures. Static `validation.fasta` and `test.fasta` files are intentionally not created so downstream benchmarks never confuse a static 60/20/20 split with LOSO/LOHO. All 59 pytest tests pass, all 330 raw GenBank SHA-256 checksums match, and consecutive `--publish-final` runs reproduce identical SHA-256 hashes. [Final preprocessing report](data_preprocessing.md#p04-final--five-species-dataset-finalization-and-evaluation-contract) · [Species research](species_research.md#p04-final--five-species-scope-closure-12-december-2026)

## P05 · Task ownership swap and shared FASTA/reference loader (12 December 2026)

- **Approved task ownership swap:** **P05 (FASTA Reader)** moved from Duhan to Zeynep, and **P12 (Evaluation Metrics)** moved from Zeynep to Duhan. All other responsibilities (P06/P07/P08/P11/P13 Duhan; P09/P10 Zeynep; P14 shared as defined in `PROJECT_PLAN.md`) remain unchanged.
- **Reusable FASTA reader and reference loader (`src/data/fasta_reader.py`):** Preserved the exact shared `read_fasta(path: Path) -> dict[str, str]` contract using Biopython (`Bio.SeqIO.parse`) with strict uppercase `A/C/G/T` validation, deterministic file ordering, and explicit errors for missing/empty files, malformed headers/records, duplicate IDs, and invalid characters (never silently stripping bases). Separated user-query parsing (`parse_fasta_text`, `read_query_fasta`, `normalize_dna_sequence`) from finalized reference loading (`load_reference_metadata`, `load_reference_records`). `load_reference_records()` reads `data/processed/reference.fasta`, `data/processed/metadata.csv`, and `data/species.csv` dynamically (no hardcoded species or counts), checks 1-to-1 ID correspondence, lengths, active species/categories, `region="ITS_full"`, and `split="reference"`, preserves independent specimens sharing identical haplotypes, and returns shared `ReferenceRecord` objects (`src/models.py`).
- **Verification:** Added 17 synthetic + finalized-dataset integration tests in `tests/test_fasta_reader.py`; full suite passes (**76 passed in 0.88s**), loading all 71 finalized `ReferenceRecord` objects (5 species, 35 edible / 36 poisonous, 587–672 bp) with zero modifications to `data/processed/`. Real integration of Zeynep's next task (**P09**) continues to depend on Duhan's **P06 (NW)** and **P08 (scoring & Biopython validation)**.

## P06–P08, P11–P14 (local) · Alignment, identification and benchmark (15 December 2026)

Implemented on the local `duhan` branch. **Every point marked "Proposal" needs a joint decision.** Usage, results and limitations are in the [integration guide](integration_guide.md).

- **Alignment (P06–P08).** NW and SW fill the score matrix row by row with NumPy and use a linear gap penalty. Tied tracebacks prefer diagonal, then up, then left, so repeated runs give the same alignment. Biopython `PairwiseAligner` checks the scores independently: 561 pairs for each algorithm, 1,122 comparisons, no difference ([table](../results/tables/alignment_validation.csv)).
- **Identification (P11).** Each species is represented by its best reference. The order of the decision rules is: no hit or too little identity or coverage → `unknown`; lead over the second species too small → `ambiguous`; otherwise `identified`.
- **Threshold selection (P13).** Every fold selects its thresholds from its own references only. Round 1 leaves out the haplotype of a reference, and round 2 leaves out its whole species, where the right answer is no name. The fold's query is never used. All full-length folds selected identity 95, coverage 0 and margin 0.
- **Main results and sensitivity analysis.** Main results use all 71 records. A second set leaves out `QB044644.1`. The record stays in the dataset ([data quality notes](data_quality_notes.md)).
- **Proposal: thresholds for the application.** Identity 95, coverage 80, margin 1 for full ITS queries. `config.py` is unchanged and still contains `None`. Coverage and margin are precautions and were not selected by the benchmark.
- **Proposal: BLAST decision rule.** Plan Section 7, item 2, filters hits by identity and coverage first and then takes the best HSP. The implementation ranks species by the bit score of their best HSP first and checks the thresholds on the winner, as NW and SW do. Filtering first could hide a better-scoring species and report the next one with confidence. The BLAST margin is the bit-score lead in percent, so it is not on the same scale as the NW/SW margin.
- **Proposal: outdated plan text.** Section 4 (folder tree) and Section 7, item 2, of `PROJECT_PLAN.md` still mention `validation.fasta`, `test.fasta` and a grouped reference/validation/test split. P04-FINAL replaced these with LOSO/LOHO, and the benchmark follows P04-FINAL. The old text was not edited.
- **Remote BLAST.** `experiments/blast_comparison.py` was not created. It is reserved for Zeynep's separate remote comparison (P14).
- **Use of AI tools.** Claude Code planned and wrote the code, tests, experiments and documents of this entry under Duhan's direction. Codex wrote independent NW/SW tests from the specification and reviewed the benchmark for data leakage. Google Antigravity (AGY) reviewed the BLAST adapter, the metrics and identification code, and the scientific claims. Codex and AGY worked on copies outside the repository. Both team members still need to review and understand this work before submission.

## P09 — Global ITS comparison (19 December 2026)

- P09 uses the integrated NW implementation and shared scoring. Each unordered specimen pair
  uses the smaller sequence ID as the query to make tied tracebacks reproducible. The
  global-alignment dissimilarity is `1 - identity_pct / 100`. P10 uses a separate MSA p-distance.
- The main analysis retains all 71 specimens. The 70-specimen sensitivity analysis isolates
  the effect of QB044644.1 and removes the observed overlap in identity ranges. Its taxonomic
  status, the application thresholds, and the BLAST ranking/filtering order remain open
  for joint review. [P09 results](genetic_similarity.md)

## P10 — ITS phylogeny (19 December 2026)

- MAFFT `--auto` independently aligned the full and sensitivity libraries with L-INS-i.
  MSA p-distance uses only paired A/C/G/T sites and reports the comparable-position
  counts. Biopython builds unrooted NJ trees and preserves negative branch lengths.
- The main tree retains all 71 specimens. QB044644.1 sits outside the other
  *P. ostreatus* tips. The sensitivity tree retains the 70 other specimens after
  realignment. The 33 strings in 32 assigned groups are explained by the 592/594 bp
  boundary alternatives in `hap_80baf9c48aae`. Dataset and fold assignments are unchanged.
- QB044644.1 taxonomy and final inclusion, identification thresholds, BLAST
  ranking/filtering, local BLAST+ availability, remaining P14 work, and shared
  P15–P18 work remain open. [P10 method and results](phylogenetic_analysis.md)

## P14-FINAL — Approved dataset and application policy (19 December 2026)

- Both students approved excluding QB044644.1 from the active published library while
  retaining its raw file, submitted label and historical evidence. Its taxonomy is unresolved.
  Publication now produces 70 specimens and preserves boundary-equivalent haplotypes.
- The provisional full-ITS application defaults are 95% identity, 80% coverage and a
  method-specific margin of 1. BLAST remains rank-first. Signed NJ branch lengths are preserved.
  The nested and fixed-policy benchmark tracks are separate.
- Local BLAST+ 2.17.0+ and the six-query external NCBI check were verified. The remote
  results are accession/provenance evidence separate from local performance.
  [Finalization report](final_dataset_and_blast_validation.md)

## P15 — Streamlit interface (20 December 2026)

- One local Streamlit app presents DNA Identification, Genetic Analysis and Algorithm
  Comparison. It reads the active library and existing scientific results.
- The partial NW audit verified expected global alignment behavior. The application
  keeps the approved defaults and explains the gap-inclusive denominator. Demo
  queries default to source specimen exclusion. [NW verification](nw_partial_query_verification.md)

## P16 — Release integration (20 December 2026)

- Pin the eight direct Python dependencies to the versions verified in an isolated
  Windows x64 Python 3.12.10 installation. Keep BLAST+ 2.17.0+ and MAFFT 7.526 as
  separate tools. Duhan's verification of this release on his computer remains pending.
- The technical audit passed using the active files and both benchmark tracks. The
  95% identity, 80% query coverage and margin 1 settings remain provisional for full
  ITS, with BLAST ranking first. A separate NW partial-query policy remains under team
  discussion. [P16 verification report](integration_and_final_testing.md)

## Evaluation v2 (21 December 2026)

- No new alignment method or model. NW, SW, BLAST+, their scoring and the reference
  library are unchanged.
- The decision policy was recalibrated with a 5% false-acceptance target and frozen
  before a one-time independent test. The target was **not** met on that test; the
  thresholds were not changed afterwards. [Protocol](evaluation_v2.md) ·
  [Results](report_changes.md)
