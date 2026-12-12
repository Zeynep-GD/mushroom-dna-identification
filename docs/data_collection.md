# P03 · Automated ITS candidate collection

P04-R2 adds a bounded, separately archived supplementary mode to this collector, and **P04-R4** extends it with publication-first curated accession resolution for the replacement candidate ***Chlorophyllum molybdites*** (`data/p04r4_chlorophyllum_candidates.csv`). The P03 manifest, saved selection and 300 GenBank files (including all 50 *Amanita muscaria* records) remain the frozen historical baseline. See [P04-R4 collection](#p04-r4--publication-first-chlorophyllum-molybdites-collection) below and the [preprocessing guide](data_preprocessing.md#p04-r4--chlorophyllum-molybdites-replacement-workflow) for exact local PowerShell commands.

## P04-R4 · Publication-first *Chlorophyllum molybdites* collection

To avoid broad search attrition, `src/data/supplementary_collection.py` now checks [p04r4_chlorophyllum_candidates.csv](../data/p04r4_chlorophyllum_candidates.csv) before falling back to title/voucher ESearch queries in [p04r2_collection_queries.csv](../data/p04r2_collection_queries.csv):

1. Resolves curated peer-reviewed accession stems (`MG741985`, `MG741987`, `MG741988`, `MG741992`, `MG741993`, `MG741990`, `MG741991`, `MG741994`, `MG741986`, `MG741984`, `KJ524557`–`KJ524559`, `MT181061`, `KM190077`, `OQ060564`–`OQ060567`, `KP012712`, `MF773607`, `U85303`) to their exact live NCBI `accession.version` via `search_accessions()`.
2. Queries NCBI for the nine Thailand vouchers from Parnmen et al. (2025, `PMC11905836`: `D21`, `SWU-C01`, `D328`, `D357`, `D392`, `D407`, `D449`, `SWU-C02`, `SWU-C03`) if slots remain.
3. Falls back to the voucher/author ESearch query only if fewer than `--max-per-species` candidates (recommended initial batch: **20**, expandable to **30** only if needed) are found.
4. Stores all downloaded GenBank flat files, `selection.csv`, and `manifest.csv` separately under `data/raw/supplementary/`, leaving the 300 historical P03 files untouched.

**Local execution status (12 December 2026):**
- Batch 1 (`--max-per-species 20`) downloaded **20 / 20** curated *C. molybdites* records into `data/raw/supplementary/` with **0 failures** (all 20 SHA-256 checksums verified). However, ITSx 1.1.3 and P04-R3 QC confirmed **20 / 20** were trimmed/partial ITS deposits lacking SSU and/or LSU flanking anchors (**0 complete full-ITS intervals**).
- Because **65 / 65 (100%)** of accepted full-ITS records in the 300-record archive carry `(small subunit OR 18S) AND (large subunit OR 28S) AND "complete sequence"` in their GenBank title, `src/data/supplementary_collection.py` (`COMPLETE_FLANK_CLAUSE`) and `data/p04r2_collection_queries.csv` were updated to enforce that complete-flank filter for full-ITS selection.
- Expand locally up to the agreed **30-candidate** cap (reusing the 20 cached files and adding 10 new complete-flank, voucher-backed candidates) in PowerShell with a real `NCBI_EMAIL`:

```powershell
$env:NCBI_EMAIL = Read-Host 'NCBI contact email'
# Optional: $env:NCBI_API_KEY = Read-Host 'NCBI API key' -MaskInput
.\.venv\Scripts\python.exe -m scripts.prepare_data --supplement --marker full --species "Chlorophyllum molybdites" --max-per-species 30
```

## Scope and current results

Zeynep and Duhan approved *Agaricus bisporus*, *Pleurotus ostreatus*, *Lentinula edodes*, *Agaricus xanthodermus*, *Amanita phalloides* and *Amanita muscaria*. Both collection modes use the [approved species catalog](../data/species.csv). The temporary pilot catalog was retired after verifying that its names and categories match the approved selection. The pilot query and accession snapshot and all prior research evidence were retained. The academic labels describe named taxa for this project. Never use the project to decide whether a mushroom is safe to eat.

P03 is complete. Zeynep's 12 December 2026 expanded run produced 289 valid GenBank files, including 253 new downloads and all 36 pilot files. The recovery added 11 more, for **300 records, 50 per approved species**. Every file was parsed and checked against its saved selection and manifest for accession version, reported organism, sequence length, flat-file SHA-256 and orientation-independent raw-sequence hash. The 36-record pilot had no failures, with 33 likely-complete, three partial and 23 likely-complete without manual-review flags. The archive has 15 documented UNITE cross-references and zero additional UNITE sequences.

| Species | Valid | Added in recovery | Likely complete | Partial | Uncertain region | Manual review | Complete without flags | UNITE SH label discrepancies | Repeated primary specimen groups | Identical raw sequence groups | Provisional ITS groups (records assigned) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| *A. bisporus* | 50 | 1 | 17 | 31 | 2 | 4 | 14 | 0 | 0 | 3 | 0 (0) |
| *P. ostreatus* | 50 | 0 | 19 | 29 | 2 | 6 | 14 | 0 | 0 | 5 | 0 (0) |
| *L. edodes* | 50 | 0 | 27 | 22 | 1 | 7 | 21 | 2 | 1 | 3 | 0 (0) |
| *A. xanthodermus* | 50 | 0 | 15 | 33 | 2 | 2 | 13 | 2 | 0 | 5 | 1 (1) |
| *A. phalloides* | 50 | 1 | 27 | 20 | 3 | 7 | 22 | 0 | 1 | 6 | 1 (20) |
| *A. muscaria* | 50 | 9 | 11 | 36 | 3 | 50 | 0 | 0 | 0 | 0 | 2 (3) |
| **Total** | **300** | **11** | **116** | **171** | **13** | **76** | **84** | **4** | **2** | **22** | **4 (24)** |

Manual review overlaps the region counts. All 300 submitted organism labels match their requested species. The four SH discrepancies are two conflicting species labels for *A. xanthodermus* and two coarse class labels for *L. edodes*. No exact full raw sequence occurred under more than one requested species. A zero in the provisional ITS column means the available annotations and exact anchors supplied no assignment. The 84 candidates are preliminary records. The 90, 120 and 180 targets refer to independent usable sequences after QC and remain unverified.

### Original failures and recovery

`KJME00000000.1`, `KIEV00000000.1` and `KIXY00000000.1` match the published GenBank TLS project-master format, which uses a four-letter prefix beginning with K and an all-zero suffix. The paper for the KIEV project also identifies it as a TLS deposit. These project entries point to sets of records and are unsuitable as individual ITS sequences. The remaining eight missing accessions form one contiguous *A. muscaria* fetch batch in the saved selection, consistent with the reported HTTP 429. The individual missing versions and the basis for each disposition are in the [original failure record](../data/raw/ncbi/initial_expanded_failures.csv). [NCBI TLS accession format](https://www.ncbi.nlm.nih.gov/genbank/tls/) · [GenBank accession conventions](https://pmc.ncbi.nlm.nih.gov/articles/PMC5210553/) · [KIEV study](https://onlinelibrary.wiley.com/doi/10.1111/geb.13837)

The recovery retrieved all eight rate-limited *A. muscaria* accessions and three replacements: PV109338.1 for *A. bisporus*, OQ653430.1 for *A. phalloides*, and PP796248.1 for *A. muscaria*. The collector excludes project masters before EFetch and records the reason in the selection plan. The original selection, replacement accessions and search details are preserved.

During recovery, Windows denied the atomic replacement of `manifest.csv` at the *L. edodes* checkpoint (`WinError 5`). The locking process or reason could not be determined afterward. The final manifest already contained all 50 *L. edodes* rows, each matching its raw file and independently recomputed metadata. The closure audit rebuilt the stale summary row offline and found no leftover collector temporary file. Atomic writes now make two short retries for Windows access or sharing errors before reporting a persistent failure.

## Reproduce the collection

Use the PowerShell commands in the [README](../README.md#p03-candidate-collection). Set `NCBI_EMAIL` to a real contact address and provide `NCBI_API_KEY` only if available. Keep both values in your shell environment. The collector spaces serial requests by at least half a second and uses up to four attempts for HTTP 408, HTTP 429, server errors and transport failures. It waits 2, 4 and 8 seconds between attempts, or longer when `Retry-After` requests it, and preserves cooldown between requests after a batch exhausts its attempts. Other client errors end the request on the first attempt. Terminal errors omit request URLs and credentials. [NCBI usage guidance](https://www.ncbi.nlm.nih.gov/books/NBK25497/) · [Biopython Entrez](https://biopython.org/docs/latest/Tutorial/chapter_entrez.html)

From the repository root in the configured PowerShell session, run `.\.venv\Scripts\python.exe -m scripts.prepare_data --approved --max-per-species 50 --resume`. Fifty is the per-species candidate cap, including reused files. Keep the same options to resume the saved expanded selection.

For each selected binomial the collector runs the primary and both-spacer title queries. Add `--extended` to include the ribosomal-title search and mixed-region candidates that require more screen time. For a particular species, replace `NAME` in the exact templates below. Query counts overlap and should be read separately.

```text
Primary
"NAME"[Organism:noexp] AND ("internal transcribed spacer"[Title] OR ITS1[Title] OR ITS2[Title])

Both spacers
<Primary> AND ((ITS1[Title] AND ITS2[Title]) OR ("internal transcribed spacer 1"[Title] AND "internal transcribed spacer 2"[Title]))

Expanded
"NAME"[Organism:noexp] AND ("internal transcribed spacer"[Title] OR ITS[Title] OR ITS1[Title] OR ITS2[Title] OR "ribosomal RNA"[Title] OR "ribosomal DNA"[Title] OR rDNA[Title])
```

ESearch returns accession versions in NCBI order and uses pages of at most 25. The collector starts with the prior passes in [the accession evidence](../results/tables/inspected_accessions.csv) and includes historical audit leads for the two *Amanita* species. It fills the remaining selection from the title queries, merging repeated accession versions. `data/raw/ncbi/collection_plan.json` records the queries, counts, date and exact ordered selection before downloads begin. Repeat the same scope, species, limit and search options with `--resume` to replay the saved selection. Use a new limit or the expanded search to consider a wider set. [NCBI Nucleotide](https://www.ncbi.nlm.nih.gov/nuccore/) · [E-utilities parameters](https://www.ncbi.nlm.nih.gov/books/NBK25499/)

EFetch returns GenBank text in batches of at most eight. The collector splits the response at the GenBank record terminators, validates each accession version with `SeqIO`, and writes the original entry to `data/raw/ncbi/<accession.version>.gb`. It checkpoints the manifest and recovers complete local records if interrupted before a checkpoint. Run only one collector against this workspace at a time. If an expected file is missing, a replay requests its exact version again. A corrupt or altered local file is reported and preserved. Keep a copy outside the active collection path and review the mismatch before retrying. A redownload whose text differs from a previously recorded checksum is flagged even if the accession version is unchanged, since source annotation can change independently of sequence version.

## Manifest and counting

[The raw manifest](../data/raw/manifest.csv) uses UTF-8 and project-relative paths. Its core columns are `sequence_id,accession,source,requested_species,reported_species,category,length_bp,voucher_id,isolate_id,strain_id,region,source_url,retrieved_at,raw_file,preliminary_status,notes`. Additional fields preserve record descriptions, available ITS feature locations, culture and collection information, the first citation, accession aliases, and checksums. The archive date comes from the successful download or, when recovering an untracked local file, its local modification date. Missing source qualifiers remain empty. Feature locations retain Biopython's displayed coordinates, using zero-based bounds with an exclusive end. `its_interval` explicitly uses 1-based inclusive coordinates on the submitted record. A full-region claim requires supporting features. An explicit partial annotation overrides a full-region inference.

`file_sha256` checks preserved text. `raw_sequence_sha256` groups identical submitted bases in either orientation. `its_sha256` groups an exact, unambiguous, contiguous annotated interval or a unique exact match to such an interval in another likely complete record of the same requested species. Its basis is explicitly recorded. Records missing these prerequisites remain unassigned for the ITS comparison. Specimen labels are normalized conservatively using the first available voucher, culture, strain or isolate. This flags repeated labels within the same field, with cross-field aliases and duplicate specimen visits still requiring review. Accession stems shared across multiple versions are counted separately.

The [summary](../results/tables/data_collection_summary.csv) records results by species and scope. The approved rows account for 11 live recovery downloads and 289 reused or offline-verified files, with zero unresolved download failures. The original failure record and pilot counts preserve the earlier runs. Surviving records fall into `likely_complete`, `partial` and `uncertain` regions. `manual_review` can overlap any region category. Repeated accession, specimen-label and sequence groups overlap as well.

## Priority audits and UNITE

- **Amanita muscaria.** The collector flags all records for narrow-species review. In the historical P02-R2 research sample, the 583-bp annotated interval of Canadian voucher MF908458.1 occurs exactly inside OQ200154.1. I reconfirmed this against the archived research sequences. UNITE links both MF908458 and the French candidate MW589123 to SH1336993.10FU at 1.0%, along with DQ658859. That shared SH is evidence of a cluster assignment. It does not establish the lineage of each voucher or independence. Prioritize published narrow-sense vouchers and retain unresolved regional names for review. [Fly-agaric phylogeography](https://pubmed.ncbi.nlm.nih.gov/16367842/) · [UNITE SH](https://unite.ut.ee/bl_forw_sh.php?sh_name=SH1336993.10FU)
- **Amanita phalloides.** Reanalysis of the 22 historical P02/P02-R accessions found 22 primary submitted specimen labels and 21 distinct full raw strings in either orientation. By comparing actual bases, the 594-bp interval annotated in KT003193.1 was present exactly in **15 of those 22 records**, including the anchor. These figures describe archived research evidence and leave the final number of independent biological specimens unresolved. A grouping based on raw sequence lengths would miss the shared ITS interval. P03 prioritizes the anchor and earlier sample records in the pilot. [KT003193.1 GenBank record](https://www.ncbi.nlm.nih.gov/nuccore/KT003193.1) · [UNITE cross-reference](https://unite.ut.ee/bl_forw.php?id=564377)
- **Agaricus xanthodermus and shiitake.** The reviewed *A. xanthodermus* sequences have the expected sequence label but occur under the *A. karstomyces* SH label at 1.0%. Both reviewed *L. edodes* records are in an SH labeled only Agaricomycetes at this gap. P03 marks the affected accessions for review if collected, retaining the submitted species. [Yellow-stainer cross-reference](https://unite.ut.ee/bl_forw.php?id=13101362) · [Shiitake cross-reference](https://unite.ut.ee/bl_forw.php?id=2571763)

In the final archive, 20 *A. phalloides* accessions share the KT003193.1 interval. OQ200159.1, OQ200156.1 and OQ200155.1 also repeat the submitted primary voucher label `AD`. Four *L. edodes* accessions PX626617.1 through PX626620.1 repeat isolate `MP15`. Both sets are flagged in the manifest notes as potential specimen duplicates. *A. muscaria* has two provisionally bounded ITS groups across three records, including the MF908458.1 and MW589123.1 pair. All 50 records require narrow-lineage review. *A. xanthodermus* PP998784.1 and OM859367.1 retain their submitted names and are flagged for the conflicting *A. karstomyces* SH label. [KT003193.1](https://www.ncbi.nlm.nih.gov/nuccore/KT003193.1) · [MF908458.1](https://www.ncbi.nlm.nih.gov/nuccore/MF908458.1) · [PP998784.1 UNITE record](https://unite.ut.ee/bl_forw.php?id=17619465)

The [UNITE verification table](../data/raw/unite/verification.csv) stores the UNITE public record ID from the sequence URL, linked INSD accession stem, sequence and SH labels, v10.2, the 1.0% gap and the retrieval date. A matching accession stem supports a link without attesting an exact accession version. To extend verification, open the public UNITE **Sequences** tab, choose **INSD sequences**, search the accession stem and inspect the individual record's SH table. Add one row per record and record the current version and gap. For supplementary UNITE-origin leads, search **UNITE sequences** with the exact taxon, retain the UDB record ID, source voucher and any INSD link, and review the sequence page or targeted export. Keep an original export locally and flag duplicates before assigning any future `unite_` sequence ID. This implementation attaches verification rows by accession stem and collects sequence records from NCBI. It draws no additional sequences from UNITE. [UNITE search](https://unite.ut.ee/search.php) · [UNITE repository](https://unite.ut.ee/repository.php)

## Provenance and P04

Track the 300 original GenBank files together with the manifest, saved accession selection, and collection evidence. The [README](../README.md#shared-dataset-and-duhans-setup) gives the offline checkout check. Cite NCBI accessions and the source studies. For any future UNITE export, record its exact DOI/version and record-specific terms. The v10.2 General FASTA metadata declares CC BY 4.0, which requires attribution and identification of modifications when sharing a subset. [NCBI data usage policies](https://www.ncbi.nlm.nih.gov/home/about/policies/) · [UNITE release metadata and license](https://api.plutof.ut.ee/v1/public/dois/?identifier=10.15156%2FBIO%2F3671841)

P04 can use the verified archive for QC. Resolve *A. muscaria* narrow-sense assignments and *A. xanthodermus* SH discrepancies using vouchers and study evidence. Establish homologous ITS boundaries, orient records, and review ambiguity and completeness. Group repeated specimens and identical normalized ITS across sources, including the 20-record *A. phalloides* group, before assessing independent counts and split feasibility. Seek targeted supplementary records if those checks confirm gaps, especially voucher-backed *A. muscaria* and distinct *A. phalloides* ITS groups. *A. bisporus*, *P. ostreatus*, and *A. xanthodermus* each have fewer than 15 unflagged likely-complete records at handoff. [Schoch et al. on fungal ITS barcoding](https://doi.org/10.1073/pnas.1117018109)

## P04-R4 / P04-FINAL · Supplementary *Chlorophyllum molybdites* collection and 330-record archive

During P04-R4, the targeted supplementary collector (`src/data/supplementary_collection.py`) downloaded **30** *Chlorophyllum molybdites* GenBank records into `data/raw/supplementary/` with **0** failed downloads and **0** SHA-256 mismatches (`data/raw/supplementary/manifest.csv`, `selection.csv`, and `full_collection.csv`). The original **300** P03 GenBank files in `data/raw/ncbi/` and `data/raw/manifest.csv` remained completely untouched (0 SHA-256 mismatches).

- **Total archived GenBank files:** **330** (300 historical P03 + 30 supplementary *C. molybdites*).
- **Active five-species candidate pool:** **250** records (50 each for *Agaricus bisporus*, *Pleurotus ostreatus*, *Lentinula edodes*, *Agaricus xanthodermus*, and *Amanita phalloides*).
- **Archived inactive species (preserved for provenance and offline audit):** **50** *Amanita muscaria* records (P03) and **30** *Chlorophyllum molybdites* records (P04-R4). Both remain untouched on disk and are excluded from the published final dataset (`data/processed/reference.fasta`, `metadata.csv`, `loso_folds.csv`, `loho_folds.csv`). See [P04-FINAL preprocessing](data_preprocessing.md#p04-final--five-species-dataset-finalization-and-evaluation-contract) for final QC yields and offline reproduction commands.
