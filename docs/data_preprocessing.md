# P04 through P04-FINAL · ITS preprocessing and final dataset publication

**Active P14-FINAL revision.** `scripts.prepare_data --publish-final` applies the accession-version QC ledger after extraction and haplotype grouping. It publishes 70 references, 32 literal strings, 31 haplotype groups and 70 eligible folds in each scheme. QB044644.1 stays in the raw archive and in the QC log as rejected. The original 71-specimen publication evidence is archived. [Finalization report](final_dataset_and_blast_validation.md)

## P04-FINAL · Five-species dataset finalization and evaluation contract

**Status (12 December 2026): P04 COMPLETE.** All **330** archived GenBank files (300 frozen P03 records + 30 supplementary *Chlorophyllum molybdites* records; 0 SHA-256 mismatches) were audited offline using the archived 330-record ITSx 1.1.3 evidence (`results/itsx/p04r4.*`, 327 fungal ITS detections, 0 chimeras).

### 1. Five-species active scope and inactive archive preservation

- **Why both *Amanita muscaria* and *Chlorophyllum molybdites* are excluded from active benchmark scope:**
  - *Amanita muscaria* (50 historical P03 files) yielded only **1** verified narrow-lineage specimen (`OR058506.1`, voucher `BJTC L491`) and 49 taxonomy holds, making both LOSO and LOHO infeasible (`0/1`).
  - *Chlorophyllum molybdites* (30 supplementary P04-R4 files, 0 download failures) yielded only **1** verified complete full-ITS specimen (`PZ466444.1`, 667 bp, 1 haplotype; 20 partial ITS rejections, 9 unresolved boundaries), also infeasible for LOSO and LOHO (`0/1`).
- **Active five-species catalog (`data/species.csv`):** three edible (*Agaricus bisporus*, *Pleurotus ostreatus*, *Lentinula edodes*) and two poisonous (*Agaricus xanthodermus*, *Amanita phalloides*), totaling **250** raw records in active scope.
- **Preservation:** All 80 raw GenBank files for *A. muscaria* (50) and *C. molybdites* (30) remain completely unmodified on disk, verified in `qc_log.csv` as `benchmark_scope = historical_inactive`, and strictly excluded from `reference.fasta`, `metadata.csv`, `loso_folds.csv`, and `loho_folds.csv`.
- **Study-scope limitation:** The 3+2 edible/poisonous category ratio and unequal per-species specimen counts (9 to 24) are explicitly documented; downstream evaluation uses macro-averaged metrics alongside per-species reporting, and the project remains an academic species-identification tool rather than a toxicity predictor or edibility guide.

### 2. Final voucher-backed taxonomy resolutions

`src/data/preprocessing.py` introduces an explicit `resolved_sh_conflict` curation decision in [its_taxonomy_evidence.csv](../data/its_taxonomy_evidence.csv). Unlike generic `"supported"` entries (which still cannot override a discordant UNITE SH), `"resolved_sh_conflict"` resolves reviewed SH discrepancies only with peer-reviewed voucher and sequence evidence while preserving the original UNITE SH ID and label in [taxonomy_review.csv](../results/tables/taxonomy_review.csv):

- ***Lentinula edodes* (`7 → 9` verified specimens, `6 → 7` haplotypes):** Accepted `MH856832.1` (`CBS:226.51`, 667 bp, 0/667 bp diffs vs. accepted `PP923909.1`) and `MH859349.1` (`CBS:454.69 / IFO 8340`, 667 bp, 1/667 bp diff vs. `PV501006.1`, distinct haplotype `hap_b1cbe29f732f`). Both are published Westerdijk CBS fungal barcode cultures (Vu et al., 2019, [PMID 29955203](https://pubmed.ncbi.nlm.nih.gov/29955203/)) whose coarse `Agaricomycetes` UNITE SH (`SH1178588.10FU`) reflects class-level clustering rather than a species contradiction.
- ***Agaricus xanthodermus* (`4 → 12` verified specimens, `4 → 5` haplotypes):** Resolved `PP998784.1` (`HAY-F-007314`, California, UNITE `SH1082540.10FU` labeled *A. karstomyces*) and its 7 verified independent voucher peers (`PZ179932.1`, `PZ179936.1`, `PZ239150.1`–`PZ239153.1`, `PZ454499.1`), all sharing haplotype `hap_b86f773e4665`. Direct comparison against `.venv/p04r-itsx/qc-references.gb` confirmed all 8 match published Spanish *A. xanthodermus* voucher `LAPAG387` (`KM657923.1`, Bashir et al., 2021, [Scientific Reports](https://www.nature.com/articles/s41598-021-92261-5)) at **0/651 bp (100.00%)** and differ from *A. karstomyces* holotype `ZRL2011048` (`KM657899.1`) at **8/651 bp (98.77%)**. `KM657923.1` is a `qc_only` reference (`qc_only_barcode_match` warning retained).
- **Retained unresolved holds:** `OM859367.1` (*A. xanthodermus*, `DBG:F-022575`, 5 diffs from `LAPAG387` and 12 from `ZRL2011048`) stays `decision = hold` (`taxonomy_hold`); `OR676996.1` (voucher `"61"`, Direct Submission) stays `specimen_provenance_unresolved`.

### 3. Final five-species benchmark counts ([p04_final_dataset_summary.csv](../results/tables/p04_final_dataset_summary.csv))

| Species | Category | Raw | Complete full ITS | Accepted records | Verified specimens | Unique haplotypes | Uncertain (clean ITS) | Remaining taxonomy holds | LOSO eligible (known / unseen) | LOHO eligible | ITS length (bp) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| *Agaricus bisporus* | edible | 50 | 16 | 12 | **12** | **6** | 1 | 0 | 12 (9 / 3) | 12 | 649–672 |
| *Pleurotus ostreatus* | edible | 50 | 19 | 14 | **14** | **10** | 0 | 0 | 14 (6 / 8) | 14 | 587–634 |
| *Lentinula edodes* | edible | 50 | 25 | 12 | **9** | **7** | 9 | 0 | 9 (3 / 6) | 9 | 667–668 |
| *Agaricus xanthodermus* | poisonous | 50 | 14 | 12 | **12** | **5** | 1 | 1 | 12 (8 / 4) | 12 | 651–651 |
| *Amanita phalloides* | poisonous | 50 | 26 | 24 | **24** | **4** | 1 | 0 | 24 (22 / 2) | 24 | 592–604 |
| **Active total (5 species)** | **3 edible / 2 poisonous** | **250** | **100** | **74** | **71** | **32** | **12** | **1** | **71 (48 / 23)** | **71** | **587–672** |

*Every active species meets or exceeds the practical 8–12 verified specimen planning target and supports both LOSO (71/71 = 100%) and LOHO (71/71 = 100%). The difference between 74 accepted records and 71 verified specimens is strictly the 4 repeat accessions of L. edodes isolate MP15 (`PX626617.1`–`PX626620.1`), which collapse to 1 canonical specimen.*

### 4. Published final files, evaluation contract, and Duhan integration

| File | Purpose |
| --- | --- |
| [data/processed/reference.fasta](../data/processed/reference.fasta) | Fixed 71-sequence full-ITS reference library (`>sequence_id`, clean uppercase A/C/G/T, one canonical representative per verified active specimen) for Streamlit app, P09 similarity/distance matrices, and P10 phylogeny |
| [data/processed/metadata.csv](../data/processed/metadata.csv) | Exact 11-column shared metadata schema (`sequence_id,accession,source,species,category,length_bp,voucher_id,region,source_url,retrieved_at,split`) matching `reference.fasta` 1-to-1 (`region="ITS_full"`, `split="reference"`) |
| [data/processed/loso_folds.csv](../data/processed/loso_folds.csv) | 71 deterministic Leave-One-Specimen-Out (primary) folds; excludes the query specimen group while allowing independent specimens sharing a barcode (`known_barcode` vs. `unseen_barcode` tagged) |
| [data/processed/loho_folds.csv](../data/processed/loho_folds.csv) | 71 deterministic Leave-One-Haplotype-Out (secondary) folds; excludes the query specimen group plus every reference sharing its haplotype or boundary-standardized equivalent |
| [data/processed/qc_log.csv](../data/processed/qc_log.csv) | Full 330-record offline QC audit log (`active` vs. `historical_inactive` tagged) |
| [results/tables/p04_final_dataset_summary.csv](../results/tables/p04_final_dataset_summary.csv) | Final per-species specimen, haplotype, LOSO/LOHO, and ITS length summary |
| [results/tables/p04_final_specimen_haplotype_map.csv](../results/tables/p04_final_specimen_haplotype_map.csv) | Complete 330-record specimen–haplotype mapping table |
| [results/itsx/p04r4.*](../results/itsx/README.md) | Archived 330-record ITSx 1.1.3 outputs (with SHA-256 checksums) for offline reproduction without a local ITSx install |
| [results/figures/p04_final_dataset_composition.png](../results/figures/p04_final_dataset_composition.png) | Final five-species verified specimen (LOSO known vs. unseen) and haplotype diversity figure |

- **No static `validation.fasta` / `test.fasta`:** Deliberately omitted so downstream benchmarks do not conflate a static 60/20/20 split with LOSO/LOHO.
- **Duhan's integration contract (P05, P11, P13, P14):**
  1. Load `data/processed/reference.fasta` and `data/processed/metadata.csv` into `ReferenceRecord` objects using the existing shared model (`src/models.py`).
  2. For application lookup and P09/P10 analyses, use the fixed 71-record reference library.
  3. For P13 identification benchmarks (NW, SW with `+2/-1/-2`, and local BLAST+ across full and partial queries), iterate through `loso_folds.csv` (primary) and `loho_folds.csv` (secondary) and filter the reference library dynamically to each fold's pipe-delimited `reference_sequence_ids`. Never evaluate a query against the unfiltered `reference.fasta`, and keep parameter/threshold selection strictly independent of held-out evaluation queries.

### 5. Exact offline reproduction command

From the repository root in PowerShell (zero network access or local ITSx required):

```powershell
.\.venv\Scripts\python.exe -m scripts.prepare_data --publish-final
.\.venv\Scripts\python.exe -m pytest -q
```

## P04-R4 · *Chlorophyllum molybdites* replacement audit (historical record)

Following joint team approval (Zeynep and Duhan) of the P04-R3 methodology and conditional replacement of *Amanita muscaria* with *Chlorophyllum molybdites*:

- **Historical archive preservation:** `read_archive()` in [preprocessing.py](../src/data/preprocessing.py) continues verifying all **300** original P03 GenBank files (including all 50 *A. muscaria* records) and their SHA-256 checksums even after `data/species.csv` updates the active catalog. Retired historical records are never deleted or relabeled; they remain in `qc_log.csv` tagged `benchmark_scope = historical_inactive` and are excluded from active `specimen_units()`, `analysis_units()`, and LOSO/LOHO folds.
- **30-record *C. molybdites* audit outcome (12 December 2026):** After fixing the `marker` `UnboundLocalError` in `scripts/prepare_data.py` and expanding `data/raw/supplementary/` from 20 to **30** candidates (0 download failures, 0 SHA-256 mismatches) with `COMPLETE_FLANK_CLAUSE`, ITSx 1.1.3 (`results/itsx/p04r4.*`) confirmed **20** partial ITS rejections, **9** unresolved-boundary review holds, and only **1** verified complete specimen (`PZ466444.1`, 667 bp, 1 haplotype). `--finalize-replacement` properly refused to update `data/species.csv`, leading directly to the P04-FINAL five-species scope closure above.

## P04-R3 · Specimen and haplotype recovery and LOSO/LOHO feasibility

P04-R3 re-audited the **frozen 300-record GenBank archive** offline using the saved **ITSx 1.1.3 / HMMER 3.3.2** outputs (`results/itsx/p04r.*`), with zero new downloads and all 300 SHA-256 checksums unchanged. Historical baselines remain preserved under [P04](../results/tables/p04_baseline/), [P04-R](../results/tables/p04r_baseline/), and [P04-R2](../results/tables/p04r2_baseline/).

For the primary **full ITS1–5.8S–ITS2** marker, complete extracted intervals increased from **92 → 112**, accepted records from **47 → 65**, and verified independent biological specimens reached **62** across **31** unique accepted haplotypes (while the legacy P04-R2 haplotype-merged count remains **31** for direct comparison).

| Species | Full ITS intervals (R2 → R3) | Accepted records (R2 → R3) | Legacy R2 groups | Verified specimens (R3) | Unique accepted haplotypes | Uncertain specimens (clean ITS) | Boundary recovered (ext / acc) | QC-overlap reclassified / acc | Taxonomy holds (total / full ITS) | LOSO eligible (known / unseen) | LOHO eligible | Shortfall to 8 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| *Agaricus bisporus* | 16 → 16 | 12 → 12 | 6 | **12** | 6 | 1 | 0 / 0 | 0 / 0 | 0 / 0 | 12 (9 / 3) | 12 | 0 |
| *Pleurotus ostreatus* | 19 → 19 | 14 → 14 | 10 | **14** | 10 | 0 | 0 / 0 | 0 / 0 | 0 / 0 | 14 (6 / 8) | 14 | 0 |
| *Amanita phalloides* | 7 → 26 | 6 → 24 | 4 | **24** | 4 | 1 | 19 / 18 | 0 / 0 | 0 / 0 | 24 (22 / 2) | 24 | 0 |
| *Lentinula edodes* | 25 → 25 | 10 → 10 | 6 | **7** | 6 | 9 | 0 / 0 | 0 / 0 | 2 / 2 | 7 (2 / 5) | 7 | 1 |
| *Agaricus xanthodermus* | 13 → 14 | 4 → 4 | 4 | **4** | 4 | 1 | 1 / 0 | 9 / 0 | 10 / 10 | 4 (0 / 4) | 4 | 4 |
| *Amanita muscaria* | 12 → 12 | 1 → 1 | 1 | **1** | 1 | 2 | 0 / 0 | 0 / 0 | 49 / 11 | 0 (infeasible) | 0 (infeasible) | 7 |
| **Total** | **92 → 112** | **47 → 65** | **31** | **62** | **31** | **14** | **20 / 18** | **9 / 0** | **61 / 23** | **61 / 62 (5/6)** | **61 / 62 (5/6)** | **12** |

### Implemented P04-R3 methodology changes

1. **Separate specimen and haplotype grouping.** `src/data/preprocessing.py` now assigns biological specimen groups (`specimen_group`), haplotype identifiers (`haplotype_group`, prefixed `hap_`), and legacy transitive leakage groups (`leakage_group`) separately.
   - Repeated accessions from the same biological specimen collapse to one specimen unit (e.g., *L. edodes* isolate `MP15`, `PX626617.1`–`PX626620.1`, counts as **1** verified specimen, reducing 65 accepted records to 62 verified specimens).
   - Independently collected, verified specimens sharing an identical ITS barcode remain separate biological specimens while receiving the same `haplotype_group` (e.g., 19 globally distributed *A. phalloides* vouchers/observations sharing the dominant barcode, consistent with documented low ITS diversity in *A. phalloides*).
   - Records lacking corroborated specimen provenance remain flagged `specimen_independence = "uncertain"` (14 clean full-ITS records across the archive) and are never treated as verified independent specimens.
   - Identical sequences or shared specimen keys with conflicting species labels trigger `conflicting_labels_in_haplotype_group` / `conflicting_labels_in_specimen_group` review holds (0 observed in the current archive).
   - Full mappings are stored in the supporting table [p04r3_specimen_haplotype_map.csv](../results/tables/p04r3_specimen_haplotype_map.csv) so the shared `metadata.csv` contract remains untouched pending team approval.

2. **Scientifically supported ITS boundary standardization.** Rather than applying a numerical tolerance, `is_supported_flank_variation()` standardizes a GenBank–ITSx endpoint difference to validated ITSx component coordinates (Bengtsson-Palme et al., 2013) **only** when: (a) both calls are on the same strand, (b) ITSx validated adjacent SSU, ITS1, 5.8S, ITS2, and LSU calls matching raw bases, (c) the GenBank span covers the full ITSx ITS1–5.8S–ITS2 interval without missing marker bases, and (d) any GenBank overhang lies strictly within the validated flanking rRNA region with conserved flank sequence still remaining beyond the GenBank endpoint (local junction convention shift ≤10 bp and <50% of the validated flank).
   - All **20** P04-R2 boundary disagreements satisfied these criteria ([p04r3_boundary_decisions.csv](../results/tables/p04r3_boundary_decisions.csv)): **19** *A. phalloides* records whose inherited `KT003193.1` anchor extended 2 bp (`AC`) into the 36–60 bp ITSx-validated 3' LSU flank (`ACTTGACCTCAA`), and **1** *A. xanthodermus* record (`OM859367.1`) whose annotation extended 4 bp (`GCTT`) into the 44 bp ITSx-validated 3' LSU flank (`GCTTGACCTCAA`).
   - **18** *A. phalloides* records moved to `accepted`. `PX306931.1` remained `review` (`specimen_provenance_unresolved`) and `OM859367.1` remained `review` (`taxonomy_hold`).
   - Original GenBank annotations and alternative hashes are preserved so annotation-only `KT003193.1` (594 bp, where ITSx lacked SSU flank) stays linked to the 19 standardized 592 bp records in one biological haplotype (`hap_80baf9c48aae`), preventing artificial haplotype inflation and LOHO leakage.

3. **Role-aware external QC-reference policy.** `hold_qc_reference_overlaps()` distinguishes `qc_only`, `archive_provenance`, `parameter_tuning`, `identification_library`, and `evaluation_query` roles.
   - Same-specimen aliases (matching accession stem, `original_accession` stem, or normalized institutional voucher across a verified specimen group) trigger `external_qc_same_specimen_overlap` (`review`).
   - `parameter_tuning` overlaps trigger `parameter_tuning_reference_overlap` (`review`) across the linked leakage group so tuning references cannot contaminate evaluation.
   - Barcode-only matches to a `qc_only` verification reference from a different specimen record `qc_only_barcode_match` as provenance/warning metadata rather than auto-excluding the specimen.
   - In full ITS, all 9 *A. xanthodermus* records matching Spanish voucher `KM657923.1` (`LAPAG387`, `qc_only`) had their QC-overlap hold reclassified to `qc_only_barcode_match`, **but 0 were immediately accepted** because the *A. xanthodermus* / *A. karstomyces* UNITE SH hold (`PP998784.1` and 8 exact-sequence matches) is strictly preserved. In ITS2, removing the `qc_only` barcode auto-hold recovered `OR058506.1` (*A. muscaria*, 0 → 1 accepted).

4. **Taxonomy preservation and bottlenecks.** All six approved species and narrow *A. muscaria* taxonomy (Geml et al., 2006) are preserved unchanged:
   - *A. muscaria* has **1** accepted specimen (`OR058506.1`) and **49** taxonomy holds (11 with extracted full ITS), leaving a shortfall of **7** specimens to reach 8. Targeted voucher-backed supplementary collection is required unless the team revises scope.
   - *A. xanthodermus* has **4** accepted specimens (shortfall **4** to reach 8), with **8** additional verified specimens (`PP998784.1`, `PZ179932.1`, `PZ179936.1`, `PZ239150.1`–`PZ239153.1`, `PZ454499.1`) blocked solely by the preserved *A. karstomyces* UNITE SH hold on haplotype `b86f773e` (which matches Spanish *A. xanthodermus* voucher `LAPAG387` at 0 mismatches vs. 8 mismatches to *A. karstomyces* type `ZRL2011048`).
   - *L. edodes* has **7** accepted verified specimens (shortfall **1** to reach 8), with **2** published Westerdijk CBS cultures (`MH856832.1`, `MH859349.1`) held solely for a coarse class-level UNITE SH (`Agaricomycetes`) and **9** clean full-ITS records held for unresolved specimen provenance.

### Proposed LOSO/LOHO evaluation design and FASTA compatibility (pending joint approval)

`src/data/dataset_split.py` generates deterministic candidate evaluation assignments in [p04r3_evaluation_folds.csv](../results/tables/p04r3_evaluation_folds.csv) (124 rows: 62 LOSO + 62 LOHO) without modifying the shared FASTA/metadata schemas or lifting the `--split` publication gate:

- **Primary scenario — Leave-One-Specimen-Out (LOSO):** For each verified specimen, removes all records belonging to that specimen from the reference library, requires at least one remaining same-species reference, and tags each query as `known_barcode` or `unseen_barcode`. Evaluates independent specimen identification (39 known-barcode, 22 unseen-barcode across the 5 feasible species).
- **Secondary scenario — Leave-One-Haplotype-Out (LOHO):** Removes all references sharing the query's haplotype (including boundary-standardized equivalents and multi-haplotype specimen copies) plus the query specimen, requiring at least one remaining same-species reference. Evaluates unseen-variant generalization separately from LOSO and marks unsupported species (`A. muscaria`) `eligible = false` rather than fabricating folds.
- **Compatibility with existing FASTA/metadata contracts:** Once the team approves the final specimen pool, the application and P09/P10 phylogenetic analyses can use a fixed full-pool `reference.fasta` + `metadata.csv` (matching Section 3.1), while P13 benchmarks (NW, SW, and local BLAST+ on identical full and partial queries with preserved `+2/-1/-2` NW/SW defaults and query-independent thresholds) filter that same `metadata.csv` / FASTA dynamically using the approved fold manifest (`p04r3_evaluation_folds.csv`). A static 60/20/20 split is not equivalent to LOSO or LOHO and remains separate.

### Scientific references verified in P04-R3

- Schoch et al. (2012), *Nuclear ribosomal internal transcribed spacer (ITS) region as a universal DNA barcode marker for Fungi*. PNAS 109(16), 6241–6246. https://doi.org/10.1073/pnas.1117018109
- Bengtsson-Palme et al. (2013), *Improved software detection and extraction of ITS1 and ITS2 from ribosomal ITS sequences of fungi and other eukaryotes for analysis of environmental sequencing data*. Methods in Ecology and Evolution 4(10), 914–919. https://doi.org/10.1111/2041-210X.12073
- Geml et al. (2006), *Beringian origins and cryptic speciation events in the fly agaric (Amanita muscaria)*. Molecular Ecology 15(1), 225–239. https://doi.org/10.1111/j.1365-294X.2005.02799.x
- Badotti et al. (2017), *Effectiveness of ITS and sub-regions as DNA barcode markers for the identification of Basidiomycota (Fungi)*. BMC Microbiology 17, 42. https://doi.org/10.1186/s12866-017-0958-x

## P04-R2 · Review recovery and marker comparison

The **frozen 300-record archive** now yields **47 accepted full-ITS records in 31 independent groups**. ITS2 yields **86 accepted records in 27 independent groups**. ITS2 recovered 36 accepted records from accessions marked partial for full ITS, but several barcodes and QC-reference matches coalesced when only ITS2 was used. No alternative marker or smaller benchmark was approved.

| Species | Full ITS intervals / accepted / groups | ITS2 intervals / accepted / groups | Groups needed for 15, full / ITS2 |
| --- | ---: | ---: | ---: |
| *Agaricus bisporus* | 16 / 12 / 6 | 38 / 32 / 5 | 9 / 10 |
| *Pleurotus ostreatus* | 19 / 14 / 10 | 24 / 19 / 4 | 5 / 11 |
| *Lentinula edodes* | 25 / 10 / 6 | 39 / 21 / 10 | 9 / 5 |
| *Agaricus xanthodermus* | 13 / 4 / 4 | 42 / 3 / 3 | 11 / 12 |
| *Amanita phalloides* | 7 / 6 / 4 | 14 / 11 / 5 | 11 / 10 |
| *Amanita muscaria* | 12 / 1 / 1 | 16 / 0 / 0 | 14 / 15 |
| **Total** | **92 / 47 / 31** | **173 / 86 / 27** | **59 / 63** |

Full ITS had 186 rejections and 67 review holds. Of 45 distinct accepted-or-held normalized full ITS sequences, 32 were represented among accepted records, which had 44 potentially distinct specimen groups. ITS2 had 94 rejections and 120 review holds. It had 47 distinct normalized sequences across all clean bounded intervals and 28 among accepted records, which had 83 potentially distinct specimen groups. Both marker audits retained 53 accession-level taxonomic holds. The ITS2 external-reference ledger linked 46 records to QC-only controls, compared with nine for full ITS. No exact cross-species marker conflicts were observed. The transitive grouping and cross-species quarantine still apply. The detailed [marker comparison](../results/tables/marker_feasibility_comparison.csv) and [group shortfalls](../results/tables/dataset_recovery_summary.csv) use one representative per leakage group.

### Review pool and endpoint decisions

All 68 P04-R review records have separate [review decisions](../results/tables/p04r2_review_decisions.csv) for full ITS and ITS2. The original audit is preserved under [P04-R baseline](../results/tables/p04r_baseline/).

- **One documented specimen recovered.** The original South African study links MH458939.1 to specimen WDG4. Its previously validated full ITS interval now passes specimen QC. It also passes ITS2 QC. Both audits use a shared harvest key for WDG4 and WDG1 if the latter enters a later supplement. The paper establishes specimen identity and collection context. It does not establish different genets from the same harvest. Generic or unresolved provisional labels remain on review. [Original specimen study](https://www.scielo.org.za/scielo.php?pid=S0038-23612019000100014&script=sci_arttext)
- **All 20 full-ITS endpoint disagreements remain held.** The 19 *A. phalloides* calls use the same ITS1 start but profile and inherited KT003193.1 LSU boundaries differ by two bases. The independent JX998031.1 voucher has consecutive GenBank features, a different local junction pattern, and no complete profile call. It cannot adjudicate the shared barcode's two alternatives. The four-base difference for OM859367.1 also remains held with its UNITE conflict. P04-R2 keeps the competing coordinates and both sequence hashes for grouping. In ITS2, the inherited full-ITS LSU evidence is checked against the chosen ITS2 end, so switching markers cannot automatically release the same disagreement. [KT003193.1](https://www.ncbi.nlm.nih.gov/nuccore/KT003193.1) · [Independent death-cap voucher](https://www.ncbi.nlm.nih.gov/nuccore/JX998031.1)
- **Taxonomy stays marker-independent.** *A. muscaria* OR058506.1 is still eligible for full ITS. Its shorter ITS2 equals the authenticated QC-only voucher MH508439.1, so it is excluded from the ITS2 feasibility pool along with its connected group. *A. xanthodermus* PP998784.1 and OM859367.1 keep their source names and review findings. New database titles, countries, and counts do not resolve a narrow lineage. [Amanita voucher study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10539691/) · [ITS2 QC controls](../data/its2_qc_references.csv)

### Marker implementation and recovery strategy

The shared importer uses the saved **ITSx 1.1.3 / HMMER 3.3.2** run. Complete ITS2 requires a reported ITS2 FASTA, adjacent positioned 5.8S and LSU profile calls, and matching 5.8S and ITS2 FASTA bases on one unambiguous raw strand. Exact stand-alone GenBank ITS2 annotation can also support the interval. A partial ITS1 or full cassette makes no automatic decision about ITS2. Explicit ITS2 partial evidence takes precedence. The same base-quality rules, voucher requirements, source label checks and group algorithm then apply to the selected marker. The short marker is hashed independently, including reverse-complement normalization, and cannot be mixed with full ITS in the split implementation. We retained the 119 reported ITS1 results as a comparison of availability, without a third pipeline. [ITSx official documentation](https://microbiology.se/software/itsx/) · [Fungal ITS barcoding](https://pmc.ncbi.nlm.nih.gov/articles/PMC3341068/)

| Strategy | Current six-species capacity | Decision and effort |
| --- | --- | --- |
| A · Full ITS | 31 groups total, one per species balanced (6 total before partitioning) | Preferred recovery path. All six classes retain at least one group, and the shared biological and alignment scope is preserved. Screen one bounded, targeted batch with priority on authenticated *A. muscaria*, novel *A. phalloides* groups and vetted *A. xanthodermus*. |
| B · ITS2 | 27 groups total, zero per species balanced | More accepted accessions but fewer independent groups overall. ITS2 helps *L. edodes* and *A. phalloides* here, but loses the only benchmark-eligible *A. muscaria* group to overlap and collapses several other barcodes. Badotti et al. report genus-dependent barcode performance and lower differentiation for ITS2 in *Amanita* under their analysis. Keep ITS2 as a separate feasibility result, with no test-performance tuning. |
| C · Ten-group exploratory scope | Neither marker has ten groups per species. Full ITS reaches ten for only *P. ostreatus*, and ITS2 for only *L. edodes*. | At ten groups, the current split provides 6 reference, 2 validation and 2 test groups per species. One error changes a species' test recall by 50 percentage points. Group-aware inner folds could help validation only after holding out independent final test groups. One group in a class cannot support that design. |

The approved 90-group target is short by 59 groups with full ITS and 63 with ITS2. The 120 and 180 stretch targets remain out of reach. Keep the six species, full marker and current split as the recommendation. If the first targeted batch yields few qualified groups, bring a reduced scope to team review early enough to protect the 25 December deadline. Removing *A. muscaria* alone would still leave the weakest full-ITS class at four groups. There is no archive-only reduced design with ten groups for both academic categories. The previously investigated *A. pantherina* is a possible replacement to screen only after team approval, with regional-lineage and independent-group evidence still required. [Badotti et al. on ITS subregions](https://doi.org/10.1186/s12866-017-0958-x) · [Previously screened reserve species](species_research.md)

### Bounded supplementary run

The live command reached the credential check and stopped because `NCBI_EMAIL` was unavailable. **Zero supplementary records were downloaded.** The saved [query definitions](../data/p04r2_collection_queries.csv) prioritize published studies, voucher or culture leads, and different geographic pools. They combine exact NCBI species matching with a marker-specific title screen. RefSeq Targeted Loci and UNITE are used to check taxonomy and aliases against original GenBank deposits. RefSeq copies are excluded from the fetch batch. The collector excludes original accession stems, known aliases, QC controls, previously saved selections and project masters before fetching. It interleaves study and diversity search results and caps the first batch at 20 per species. All outputs are archived separately under `data/raw/supplementary/`. Source labels and collection location are leads for vetting, not guarantees of distinct sequences or narrow lineages. [NCBI Fungal ITS RefSeq](https://www.ncbi.nlm.nih.gov/refseq/targetedloci/ITS_process/) · [Targeted Loci BioProject](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA177353) · [UNITE](https://unite.ut.ee/)

```powershell
.\.venv\Scripts\python.exe -m scripts.prepare_data --compare-markers
$env:NCBI_EMAIL = Read-Host 'NCBI contact email'
.\.venv\Scripts\python.exe -m scripts.prepare_data --supplement --marker full --max-per-species 20
```

The collector automatically resumes saved selections. Add `--species "Amanita muscaria"` to run only the highest-priority class. Review new accepted groups after that first batch. Expand toward 50 only for a species with demonstrated yield, and stop once a species reaches the target or qualifies too few new groups to justify expansion. Before any supplementary record enters QC, export the combined archive using `--export-itsx .venv/itsx-combined.fasta --include-supplement`, run ITSx with the same setup below, and import using `--compare-markers --include-supplement --itsx-prefix .venv/itsx-combined`. Review voucher and narrow-lineage evidence per accession. The split command remains a feasibility check until the team approves the marker, scope, and evaluation design.

## P04-R results

P04-R audited the same 300 GenBank accessions and ran official ITSx 1.1.3 profile extraction on all of them. The revised audit has **92 selected complete intervals, 46 accepted records and 30 independent analysis groups**. It rejected 186 records and held 68 for review. The six-species balanced benchmark is still blocked. The [method comparison](../results/tables/its_extraction_comparison.csv) reports species-level results and the [P04 baseline CSVs](../results/tables/p04_baseline/) preserve the original audit before ITSx.

| Species | Full intervals, P04 → P04-R | Accepted, P04 → P04-R | Rejected / review, P04 → P04-R | Distinct bounded ITS, P04 → P04-R | Independent units, P04 → P04-R |
| --- | ---: | ---: | ---: | ---: | ---: |
| *Agaricus bisporus* | 0 → 16 | 0 → 12 | 31 / 19 → 34 / 4 | 0 → 7 | 0 → 6 |
| *Pleurotus ostreatus* | 0 → 19 | 0 → 14 | 29 / 21 → 34 / 2 | 0 → 10 | 0 → 10 |
| *Lentinula edodes* | 0 → 25 | 0 → 10 | 22 / 28 → 26 / 14 | 0 → 10 | 0 → 6 |
| *Agaricus xanthodermus* | 1 → 13 | 0 → 4 | 33 / 17 → 33 / 13 | 1 → 5 | 0 → 4 |
| *Amanita phalloides* | 20 → 7 | 19 → 5 | 20 / 11 → 21 / 24 | 1 → 4 | 1 → 3 |
| *Amanita muscaria* | 3 → 12 | 0 → 1 | 36 / 14 → 38 / 11 | 2 → 9 | 0 → 1 |
| **Total** | **24 → 92** | **19 → 46** | **171 / 110 → 186 / 68** | **4 → 45** | **1 → 30** |

Specimen links across raw records stay at 236 potential groups. Accepted records now represent 43 specimen groups and 31 distinct ITS sequences within species. Transitive specimen and exact-marker links reduce these to 30 analysis groups in total. There are 22 repeated full raw sequence groups, 12 repeated selected ITS groups and one repeated specimen group. The [QC log](../data/processed/qc_log.csv), [taxonomy report](../results/tables/taxonomy_review.csv), and [duplicate report](../results/tables/duplicate_groups.csv) show the accession-level decisions.

### Why P04 recovered so few intervals

All 92 P03 likely-complete accessions missed by P04 have a combined GenBank feature that includes SSU and LSU flanks and lacks individually supported ITS boundaries. The count by species is 17 *A. bisporus*, 19 *P. ostreatus*, 27 *L. edodes*, 14 *A. xanthodermus*, seven *A. phalloides* and eight *A. muscaria*. No archived ITS features were annotated on the reverse strand. Six representative records illustrate why using the aggregate feature or entire record as a full-ITS slice would include unwanted flanks.

| Species | Representative accession | Raw aggregate feature | Outcome in P04-R |
| --- | --- | --- | --- |
| *A. bisporus* | MH856148.1 | `<1..>755`, SSU through LSU | Profile recovered the ITS interval |
| *P. ostreatus* | MH395968.1 | `<1..>705`, SSU through LSU | Profile recovered the ITS interval |
| *L. edodes* | MH856831.1 | `<1..>756`, SSU through LSU | Profile recovered the ITS interval |
| *A. xanthodermus* | OR676996.1 | `<1..>747`, SSU through LSU | Profile recovered the interval and QC-reference overlap is held |
| *A. phalloides* | MH458939.1 | `<1..>806`, SSU through LSU | Profile recovered the ITS interval |
| *A. muscaria* | OR058506.1 | `<1..>685`, SSU through LSU | Profile recovered the ITS interval; published voucher supports the label |

Revised GenBank parsing recognizes additional spacer spellings and a single exact, explicitly complete ITS cassette feature with no named flanks. It yielded the same 24 archive calls. ITSx detected fungal ITS evidence in 297 records and returned 108 complete calls validated against raw sequence and component positions. It resolved **87 of the 92** formerly unbounded likely-complete records. The other five remain without a complete call, which distinguishes unresolved boundary evidence from confirmed partial sequence. The caller also recovered P03-uncertain *A. muscaria* LC912536.1, which remains on review. All 171 explicitly partial records stayed excluded.

P04-R selected 88 ITSx-only intervals and four annotation-only intervals. Both methods supplied a full interval for 20 records, but their LSU boundaries differ by two bases for 19 *A. phalloides* records and four for OM859367.1. The offsets change the exact ITS hashes on which leakage checks depend. Those calls remain under review, with both coordinates and the alternative hashes retained for grouping. Of 19 prior acceptances, KT003193.1 stayed accepted and 18 moved to boundary review. Forty-five formerly held records passed QC and 15 newly resolved records failed the unchanged zero-ambiguity rule. P04-R uses existing taxonomic, specimen and sequence quality checks after extraction.

### ITSx workflow and reproducibility

ITSx is a Perl program for Unix-like systems with HMMER 3 and supplied profile databases. It takes nucleotide FASTA, supports fungal profiles (`-t F`), searches both orientations with `--complement T`, and emits a position table and FASTAs for full or individual regions. The full output requires supported SSU, ITS1, 5.8S, ITS2 and LSU ordering under the chosen conservative profile settings. Partial-region presence in a position row or a spacer FASTA alone does not establish full ITS. The importer requires one exact mapping of the three adjacent components and the required inward SSU/LSU edges, and checks the FASTAs against the raw accession. The ITSx 1.1.3 full FASTA included the first LSU base in all 108 full calls. The importer verifies that base separately and uses the three components' coordinate span. Other inconsistencies and ambiguity about strand remain review items. [ITSx release and manual](https://microbiology.se/software/itsx/) · [Bengtsson-Palme et al.](https://doi.org/10.1111/2041-210X.12073)

The verified Windows run used Git for Windows Bash and Perl with a workspace-local Cygwin HMMER 3.3.2 `hmmsearch`. The published Windows bundle provides only `hmmsearch`. The disposable copy of ITSx changed the `which hmmscan` and `which hmmpress` preflight probes to `which hmmsearch`, the executable used by the default search path. It ran with the packaged F profile and without the optional profile-index reset. The HMM searches, model thresholds and result parsing were unchanged. The [run evidence](../results/itsx/README.md) records hashes and command details. No Ubuntu distro or Docker setup was needed for the verified run. WSL with Ubuntu and the full HMMER package is the recommended route for generating a fresh run with the unmodified upstream script. [Windows HMMER bundle provenance](https://raven-docs.readthedocs.io/en/latest/installation/updating-binaries.html) · [Microsoft WSL setup](https://learn.microsoft.com/en-us/windows/wsl/install)

To use the checked-in evidence and reproduce the QC tables on Windows:

```powershell
.\.venv\Scripts\python.exe -m scripts.prepare_data --preprocess
.\.venv\Scripts\python.exe -m pytest -q
```

To generate a fresh profile run, export a new input path from the repository root. If needed, install Ubuntu with `wsl --install -d Ubuntu` from administrator PowerShell, complete first-time setup, and open Ubuntu at the repository root with `wsl -d Ubuntu`.

```powershell
.\.venv\Scripts\python.exe -m scripts.prepare_data --export-itsx .venv/itsx-input.fasta
```

```bash
sudo apt update
sudo apt install -y perl hmmer curl
mkdir -p "$HOME/itsx-tools"
curl --fail --location https://microbiology.se/sw/ITSx_1.1.3.tar.gz -o "$HOME/itsx-tools/ITSx_1.1.3.tar.gz"
tar -xzf "$HOME/itsx-tools/ITSx_1.1.3.tar.gz" -C "$HOME/itsx-tools"
perl "$HOME/itsx-tools/ITSx_1.1.3/ITSx" -p "$HOME/itsx-tools/ITSx_1.1.3/ITSx_db/HMMs" \
  -i .venv/itsx-input.fasta -o .venv/itsx-new -t F --complement T --save_regions ITS1,5.8S,ITS2 \
  --only_full T --preserve T --positions T --cpu 2
```

```powershell
.\.venv\Scripts\python.exe -m scripts.prepare_data --preprocess --itsx-prefix .venv/itsx-new
```

These WSL instructions are the supported setup route. The actual verified execution in this task used the Windows setup described above. The importer reconciles profile coordinates and accession IDs with the verified GenBank archive, then applies the same biological and grouping rules used by the annotation path.

### Taxonomy controls and overlap

NCBI PRJNA177353 links fungal ITS RefSeq records to type or independently verified material and underlying INSDC submissions. The bounded exact-name searches for the approved species and *A. karstomyces* yielded no suitable RefSeq record under the queried filters. Published, accession-specific vouchers and one curated near-neighbor supplied a small QC panel. The [panel](../data/its_qc_references.csv) records all six accessions, specimen names, source IDs and sequence hashes. *Amanita persicina* RefSeq NR_154668.1 is based on EU071892 and is a paratype of the historical *A. muscaria* variety name. The source and RefSeq are one underlying specimen. No external panel member enters the benchmark. Exact normalized or raw matches and linked leakage groups receive a hold. Nine *A. xanthodermus* archive records overlap KM657923.1 and remain held. OR058506.1 was already in the 300-record archive. Its publication and voucher support taxonomic assessment of that record, with no additional sample counted. [NCBI Fungal ITS RefSeq](https://www.ncbi.nlm.nih.gov/refseq/targetedloci/ITS_process/) · [Targeted Loci BioProject](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA177353) · [NR_154668.1](https://www.ncbi.nlm.nih.gov/nuccore/NR_154668.1)

- *A. xanthodermus.* PP998784.1 exactly matches the 651 bp profile-defined interval of published *A. xanthodermus* voucher LAPAG387 (KM657923.1) and differs at eight same-position bases from *A. karstomyces* type ZRL2011048 (KM657899.1). OM859367.1 differs from those controls at five and twelve bases, respectively. This comparison supports the submitted name for PP998784.1 and leaves the UNITE conflict and QC overlap visible. OM859367.1 also has a separate endpoint disagreement. No names were reassigned. [Published sectional comparison](https://www.nature.com/articles/s41598-021-92261-5) · [*A. karstomyces* type record](https://www.ncbi.nlm.nih.gov/nuccore/KM657899.1) · [*A. xanthodermus* control](https://www.ncbi.nlm.nih.gov/nuccore/KM657923.1)
- *A. muscaria.* OR058506.1 is the only eligible group, supported by voucher BJTC L491 and morphology plus a published multilocus comparison. Other entries retain narrow-lineage holds. RefSeq NR_154668.1 is a useful conflicting-name control, with an incomplete ITS1 boundary. The recent *A. muscaria* typification also cautions that the lectotype alone cannot fix a phylogenetic entity within the complex. SH membership remains corroborative. [Voucher study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10539691/) · [Typification study](https://doi.org/10.1002/tax.70062)
- *A. phalloides.* Five accepted records now represent three independent groups instead of one. The 19 two-base disagreements on the former shared group stay on review. The specimen-verified JX998031.1 control has precise GenBank boundaries but lacks a complete ITSx call. This illustrates why an independent annotation can carry evidence when a profile lacks one flank. [Voucher record](https://www.ncbi.nlm.nih.gov/nuccore/JX998031.1)

### Dataset recovery options

The shortfalls for the 15-per-species gate are **9** *A. bisporus*, **5** *P. ostreatus*, **9** *L. edodes*, **11** *A. xanthodermus*, **12** *A. phalloides* and **14** *A. muscaria* groups. The 90, 120 and 180 targets are currently short by 60, 90 and 150 groups, respectively. All six classes are still below 15 groups. The [project plan](../PROJECT_PLAN.md) sets 23 December for internal completion and 25 December for submission.

| Option | Evidence and implications | Effort and schedule |
| --- | --- | --- |
| **A. Targeted full-ITS collection** | Keeps the approved six taxa and comparable global-alignment input. Prioritize published narrow-lineage *A. muscaria*, different *A. phalloides* profiles, and sectional vouchers for *A. xanthodermus*. Require unambiguous full ITS, traceable specimen and duplicate screening before counting new groups. | Reuse the P03 collector with small, reviewed searches. Check the limiting taxa early to protect the schedule. |
| **B. Smaller dataset and revised evaluation** | With one *A. muscaria* group, a smaller six-class three-way split still cannot represent that class in every partition. A simpler exploratory evaluation would require a different scope, and estimates would remain fragile. | Low collection effort if scope changes, but approval, methods rewrite and clearer limitations are needed. |
| **C. Replace a limiting species** | P02-R2 investigated reserves including *A. pantherina* and *Galerina marginata*. Their own taxonomic holds and independent-group counts would need to be checked. Replacing one taxon does not fill the gaps in the other five. | Highest scope-change cost. Consider only after comparing verified reserve groups and obtaining approval. |
| **D. A separate ITS1-only or ITS2-only dataset** | ITSx reported 119 ITS1 and 204 ITS2 component FASTA entries. Species-level counts are in the comparison CSV. These are region detections, not independent, taxonomically cleared benchmark units. ITS2 offers more archive coverage, while discriminatory performance can differ by taxon and reference set. A shorter marker is a new experiment and needs its own QC, groups and validation. | Faster to screen than new collection, but redesign and approval are needed. Keep marker intervals consistent across the primary global-alignment benchmark. [Blaalid et al.](https://doi.org/10.1111/1755-0998.12065) · [Yang et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6201957/) |

**Recommendation.** Start with option A after team review and set an early decision point against the current schedule. If voucher-backed recovery remains short, evaluate ITS2 as a separate, group-audited proposal before changing the primary benchmark. The approved species, complete-ITS marker definition, minimum counts and 60/20/20 plan remain in effect. The split command stops before publication with the current archive.

## Original P04 baseline

The sections below record the annotation-only baseline. The preceding P04-R results supersede its feasibility figures.

### Outcome

The offline audit verified 300 selected GenBank records, 50 per approved species. All records matched the saved P03 selection, manifest accession and version, original length, SHA-256 checksums, and submitted organism. It reproduced the P03 counts of 116 likely complete, 171 partial, 13 uncertain and 76 manually flagged records. The 15 UNITE cross-references supplied taxonomic context. All sequences audited here came from GenBank.

P04 found 24 defensibly bounded extracts. Nineteen passed all primary QC checks, representing one independent analysis group. The other accessions yielded 171 hard exclusions for explicit partial ITS and 110 review holds. No real benchmark partitions were produced. The software and QC evidence are ready for team review, and P04 finalization awaits adequate independent groups.

| Species | Raw | Extracted | Accepted | Rejected | Review | Unique extracted ITS | Potential specimen groups¹ | Independent units |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| *Agaricus bisporus* | 50 | 0 | 0 | 31 | 19 | 0 | 46 | 0 |
| *Pleurotus ostreatus* | 50 | 0 | 0 | 29 | 21 | 0 | 37 | 0 |
| *Lentinula edodes* | 50 | 0 | 0 | 22 | 28 | 0 | 23 | 0 |
| *Agaricus xanthodermus* | 50 | 1 | 0 | 33 | 17 | 1 | 43 | 0 |
| *Amanita phalloides* | 50 | 20 | 19 | 20 | 11 | 1 | 45 | 1 |
| *Amanita muscaria* | 50 | 3 | 0 | 36 | 14 | 2 | 42 | 0 |
| **Total** | **300** | **24** | **19** | **171** | **110** | **4** | **236** | **1** |

¹ Groups with interpretable specimen identifiers across the whole 50-record set. This includes partial and held records. Identifiers provide provisional specimen evidence. ITS identity can still reduce several distinct voucher-backed accessions to one analysis unit.

### Extraction, normalization and QC

1. **Read and verify.** P04 reuses P03's GenBank parser, manifest reader, species catalog loader and sequence hashing. A missing or unexpected file, version mismatch, checksum difference, or unexpected catalog label stops processing before report publication. The source paths, accession versions and checksums remain available for offline verification.
2. **Find a contiguous nuclear ITS1–5.8S–ITS2 interval.** Biopython supplies feature and location objects. The project code recognizes common ITS names in feature qualifiers and checks three individually bounded, adjacent features in biological order with one explicit strand. Exact inward SSU and LSU boundaries can also frame the interval if a complete aggregate feature and an internal 5.8S feature support it. Fuzzy outside edges on those flanks are compatible with exact inward edges. Overlaps, gaps, incompatible strands, duplicate coordinates for a marker, or inconsistent component features trigger review. Explicit partial ITS triggers exclusion. Comparable ITS limits let both alignment methods compare the same homologous marker rather than measuring variable amounts of flanking rDNA. [Schoch et al. on fungal ITS barcoding](https://pmc.ncbi.nlm.nih.gov/articles/PMC3341068/) · [Bengtsson-Palme et al. on identifying ITS boundaries](https://doi.org/10.1111/2041-210X.12073)
3. **Transfer exact boundaries conservatively.** In a P03 likely-complete aggregate record, a unique, exact full match to an already bounded sequence from the same submitted species supports the same endpoints. The aggregate feature must cover the match on the matching strand. This procedure finds exact duplicates with different flanks. It cannot assign the ends of divergent barcodes or independently validate labels, so aggregate-only records without a qualifying match stay under review. Four extracts used individual annotation and 20 used exact anchors. The flank-edge rule is covered by synthetic tests and was unused in this archive.
4. **Normalize and measure.** The QC log records zero-based inclusive starts and exclusive ends on the original stored sequence, its strand, the extraction method and the evidence. Biopython reverse-complements the slice on strand −1. Case and formatting whitespace are normalized. The project code distinguishes ambiguous IUPAC DNA symbols from invalid characters, measures ambiguity over the full extracted length, and rejects either invalid characters or any ambiguity in the primary interval under the project's A/C/G/T FASTA contract. It preserves ambiguous bases in the original data. A non-ACGT symbol outside the extracted interval produces a warning. Raw lengths spanned 237–1,857 bp and 26 files contained IUPAC ambiguity. The 24 extracts spanned 582–655 bp and all were A/C/G/T. Boundaries and provenance drive acceptance. The archive has too few independently bounded lineages to fit or justify a global length cutoff.
5. **Flag provenance separately.** Missing usable specimen information, unresolved orientation or interval limits, conflicting study labels and unresolved taxonomy remain review items. Primary results count each accession once. The reason column lists all applicable reasons, including taxonomy holds on technical exclusions. The main reasons were 171 explicit partials, 105 unresolved boundaries, 61 unconfirmed specimen identifiers, and 53 taxonomy holds. A clean ITS sequence cannot by itself rule out contamination or identify a mislabelled specimen. Exact interspecies sequence conflicts would be quarantined. None were observed among the bounded extracts or exact full raw sequence groups.

### Taxonomy decisions

Curated exceptional decisions live in [the input evidence table](../data/its_taxonomy_evidence.csv). The generated [review report](../results/tables/taxonomy_review.csv) combines them with submitted voucher, isolate, locality and publication details, linked UNITE SH evidence, and the separate QC disposition.

- **A. muscaria.** Of 50 original label holds, 49 remain taxonomic holds. *OR058506.1* has stronger evidence than its submission alone. Zhou et al. pair accession OR058506 with voucher BJTC L491 in their sequence table and distinguish the specimen from *A. persicina* in their morphology and multilocus analysis. P04 marks the submitted label supported and retains the independent boundary hold. DQ658859.1 is linked to Swedish isolate UP500, and MW589123.1 to French voucher ACNV19H. Both are useful leads. UP500's physiology paper supplies no narrow clade placement. ACNV19H shares a 583 bp interval with Canadian voucher MF908458.1 and a matching SH. That evidence does not resolve the Canadian lineage or replace a voucher-linked clade analysis. The broader literature documents regional lineages and introduced European populations, so geography is supporting context. The three bounded extracts remain held, with two distinct ITS sequences. [Zhou et al. voucher study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10539691/) · [UP500 study](https://doi.org/10.1111/j.1469-8137.2008.02618.x) · [French voucher study](https://academic.oup.com/mmy/article/59/9/890/6248078) · [Geml et al. phylogeography](https://pubmed.ncbi.nlm.nih.gov/18547823/) · [Introduced European clade study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13062730/)
- **A. xanthodermus.** PP998784.1 and OM859367.1 have California survey voucher HAY-F-007314 and voucher DBG:F-022575, respectively. Both submissions keep their *A. xanthodermus* label while the UNITE SH is named *A. karstomyces*. OM859367.1 has a 655 bp bounded interval. PP998784.1 retains a boundary hold. Both retain the taxonomy hold pending a comparison with authenticated vouchers of both species. Sectional phylogeny supports treating *A. karstomyces* as a distinct taxon, while the SH cluster alone cannot settle either voucher. [Sectional phylogeny](https://www.nature.com/articles/s41598-021-92261-5) · [UNITE record for PP998784](https://unite.ut.ee/bl_forw.php?id=17619465)
- **L. edodes.** MH856832.1 and MH859349.1 list CBS 226.51 and CBS 454.69. Their SH is labelled only Agaricomycetes, so it offers no species-level corroboration and does not name a competing species. Both retain holds for identity confirmation and precise boundaries. Four other accessions, PX626617.1 through PX626620.1, share the MP15 isolate within one study. [CBS barcode study](https://pubmed.ncbi.nlm.nih.gov/29955203/)

### Duplicate and specimen grouping

Exact accession versions must be unique in the manifest. The duplicate table reports full raw sequence repeats, normalized ITS repeats, specimen connections, and connected leakage groups separately. Hashing the lexicographically smaller of the sequence and its reverse complement catches opposite-orientation copies. Twenty-two repeated full raw sequence groups and two repeated ITS groups were found. Only the bounded ITS hash represents the homologous marker. No accession stems were repeated in the current archive.

Specimen links use institutional identifiers, iNaturalist observation identifiers, and accession metadata corroborated within a study. Short voucher codes require collection date and place in addition to a named study. Missing identifiers, labels such as `isolate 1`, and an institution code alone do not create a specimen link. Cross-field aliases such as a CBS culture accession also listed under strain map to the same key. The confirmed repeated primary specimen group is the four MP15 isolates. Further aliases may remain undocumented. For *A. phalloides*, the three P03 `AD` records carry different `tle` identifiers and dates under the same study, so `AD` alone was treated as an institution-level label. They stay together for evaluation via the exact ITS match.

In *A. phalloides*, 50 accessions include 45 potential specimen groups over the raw set. Twenty extract to the same 594 bp KT003193.1 interval. Nineteen accepted records have 19 distinct specimen groups and contribute **one** independent analysis unit. Its 20th bounded record, PX306931.1, remains on provenance review. Samples collected separately can genuinely share an ITS barcode. Allowing that barcode to occur across training roles would still give the identification benchmark the answer sequence in advance.

Leakage grouping connects specimen identifiers, versions of an accession stem and exact normalized ITS. Links are transitive, so a record sharing a specimen with a second record joins any sequence match made by the second record. All records contribute linkage evidence. Quarantined records stay out of the accepted pool. The benchmark uses one representative per accepted group, preferring direct boundary evidence, then a voucher and stable accession order.

### Feasibility and P04 continuation

The independent counts are **0, 0, 0, 0, 1, 0** in catalog order. To reach the 15/20/30 targets, the five species with zero groups each need 15/20/30 verified groups. *A. phalloides* needs 14/19/29 additional groups. The six-species balanced benchmark currently has zero complete sets. No actual reference, validation, or test counts or real cross-split leakage metrics exist. Synthetic tests verify deterministic allocation, species representation, metadata/FASTA consistency and rejection of cross-partition accession, exact ITS and specimen leaks.

Keep the six approved species and the 15-per-species minimum for review. First seek independently supported ITS endpoints for the aggregate-only records already present. A separately reviewed marker caller or the source study's boundary annotations can provide evidence for another audit. The current P04 code uses local annotations and exact transfer. It adds no external boundary-calling dependency.

For any team-approved targeted supplementation, use the P03 exact-species search and its both-spacer title query. Require nonpartial ITS1, 5.8S and ITS2 with reproducible endpoints or a documented validated extraction, plus voucher or culture identifiers and study links. For *A. muscaria*, require a voucher tied to a published narrow-lineage assignment against close relatives such as *A. persicina* and *A. regalis*. For *A. phalloides*, prioritize published vouchers yielding a bounded ITS sequence different from the KT003193.1 group. For *A. xanthodermus*, prioritize vouchers with explicit sectional comparisons that resolve the *A. karstomyces* question. For the three edible species, prioritize multiple distinct voucher or culture series, with cultivar and repeated isolate aliases checked. The available archive cannot show that 15 different death-cap barcodes can be obtained. Reassess that question with the team before changing the target or scope.

### Running and explaining the pipeline

From the repository root in PowerShell:

```powershell
.\.venv\Scripts\python.exe -m scripts.prepare_data --preprocess
.\.venv\Scripts\python.exe -m pytest -q
```

For a team-reviewed, biologically feasible archive, `.\.venv\Scripts\python.exe -m scripts.prepare_data --split` reruns the audit and checks the same group minimum before writing final files. It currently exits with status 2 and lists each species shortfall. If raw records are missing on Duhan's checkout, restore the shared Git revision first. For an NCBI recovery, verify the exact saved expanded selection and pilot summaries are present, then run `.\.venv\Scripts\python.exe -m scripts.prepare_data --approved --max-per-species 50 --resume` in a shell with `NCBI_EMAIL`. A fixed accession version preserves sequence identity, while flat-file annotations can be revised independently. P03 reports a checksum difference so it can be compared against the shared original file.

The project code in [preprocessing.py](../src/data/preprocessing.py) decides which features support a contiguous interval, checks QC policy and records one row per original accession. Biopython handles format parsing, location types and reverse complementation. [dataset_split.py](../src/data/dataset_split.py) orders the independent representatives, shuffles each class with seed 42, and uses the weakest class's available count capped at 30. It allocates whole groups with 3:1:1 weights and largest-remainder rounding. The reference library holds the barcodes Duhan's identification modules compare against. Validation selects alignment and rejection parameters. Test records stay reserved for the final evaluation. FASTA headers contain only sequence IDs, and the shared metadata schema supplies species and category for `ReferenceRecord`. No changes to Duhan's FASTA reader or identification interfaces are needed.

The [QC log](../data/processed/qc_log.csv), [species summary](../results/tables/preprocessing_summary.csv), [taxonomy report](../results/tables/taxonomy_review.csv) and [duplicate report](../results/tables/duplicate_groups.csv) are reproducible audit outputs. The figures show [raw versus accepted records](../results/figures/p04_raw_vs_accepted.png), [bounded ITS lengths](../results/figures/p04_extracted_its_lengths.png), and [QC reasons](../results/figures/p04_qc_reasons.png). Any future processed FASTA and metadata should retain accession and source attribution. NCBI imposes no GenBank redistribution restrictions of its own, while original submitter rights can apply. [NCBI GenBank data policy](https://www.ncbi.nlm.nih.gov/genbank/about/)
