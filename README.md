# Mushroom DNA Identification

**Comparative DNA Sequence Analysis and Molecular Identification of Edible and Poisonous Mushrooms** is a CENG461 Bioinformatics term project by Zeynep Gerçekdoğan and Duhan Demir.

The project will use the fungal internal transcribed spacer (ITS) region to study genetic similarity and identify mushroom species against a reference collection. The academic application must never be used to decide whether a mushroom is safe to eat.

## Project objectives

- Build a documented ITS reference collection and separate validation and test sets.
- Implement Needleman–Wunsch and Smith–Waterman, then check alignment scores against Biopython.
- Evaluate reference-based identification and visualize genetic similarity, distances, a tree, and classification results.

The project uses Python 3.12, Biopython for bioinformatics utilities, NumPy for alignment matrices, Pandas for tables, Matplotlib and Seaborn for plots, scikit-learn for metrics, Streamlit for the UI, and pytest for tests.

## Repository layout

| Path | Purpose |
| --- | --- |
| `app.py`, `config.py` | Streamlit entry point and shared settings |
| `src/` | Shared models and packages for data, alignment, identification, analysis, evaluation, and UI |
| `data/` | Raw records, processed splits, and demo samples |
| `scripts/`, `experiments/` | Future data and analysis commands and experimental workflows |
| `tests/`, `results/` | Tests and future tables, figures, and trees |
| `docs/` | Decision log and future report and presentation |

## Windows setup

Install [Python 3.12](https://docs.python.org/3.12/using/windows.html) and run these commands from the repository root in PowerShell.

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe --version
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -m pip check
.\.venv\Scripts\python.exe -m streamlit run app.py --server.address 127.0.0.1
```

The direct dependency pins were verified on Windows x64 with Python 3.12.10. In VS Code,
use **Python: Select Interpreter** and choose `.venv\Scripts\python.exe`. Use Ctrl+C to
stop Streamlit. For the full suite, configure BLAST+ 2.17.0+ and MAFFT 7.526 first.
[Tool setup and full test command](docs/integration_and_final_testing.md#duhans-verification-checklist)

## Status and next stages

P14-FINAL publishes **70 specimens across five species**, with 34 edible and 36 poisonous
catalog labels, 32 literal strings, 31 assigned haplotype groups, and 70 eligible folds in
each evaluation scheme. QB044644.1 is excluded from the active reference set and preserved
in the original archive. The approved provisional full-ITS policy is 95% identity, 80% query
coverage, and a method-specific margin of 1. P16 verified a clean Windows installation,
offline reproduction, and all three Streamlit views. Duhan's check on his own Windows
machine and the discussion of a separate policy for partial NW queries are pending.
[Finalization and reproduction](docs/final_dataset_and_blast_validation.md) · [P16 verification](docs/integration_and_final_testing.md)

## Run the Streamlit demo

From the repository root in PowerShell, set `BLAST_BIN` if you already installed BLAST+ in the
project environment. The folder must contain `blastn`, `makeblastdb`, and `blastdbcmd`.
Leave it unset if these tools are on PATH or if you only need NW and SW.
[Workspace-local BLAST+ installation](docs/pre_integration_review.md#windows-blast-verification-commands)

```powershell
# Optional BLAST+ setup for this terminal
$env:BLAST_BIN = (Resolve-Path '.venv/blast-tool/ncbi-blast-2.17.0+/bin').Path

.\.venv\Scripts\python.exe -m streamlit run app.py --server.address 127.0.0.1
```

- **DNA Identification** opens first. Choose **Demo example** with source exclusion enabled,
  select **Compare All**, and run the full-length example. Repeat with the partial example
  to see how global identity can fall below 95% while query coverage remains 100%.
  You can also paste DNA or upload a FASTA and select one record.
- **Genetic Analysis** groups the active dataset, saved P09 similarity and distance, and
  saved P10 tree in three tabs. The Newick, aligned FASTA, tree SVG, reference FASTA and
  metadata are available as downloads.
- **Algorithm Comparison** shows the saved LOSO/LOHO results by policy and query length,
  including runtime, abstentions and the selected method's confusion counts.

The interface runs offline and renders saved P09, P10 and benchmark results. MAFFT is
only needed to regenerate the alignment or run its executable smoke test. Interactive
threshold edits apply to the session. Benchmarks are internal, and the catalogue labels
are for research use. [NW partial-query audit](docs/nw_partial_query_verification.md)

## Shared dataset and Duhan’s setup

The shared archive contains **330 unmodified GenBank files**: 300 original P03 files in `data/raw/ncbi/` (`data/raw/manifest.csv`) plus 30 supplementary P04-R4 files in `data/raw/supplementary/` (`data/raw/supplementary/manifest.csv`), together with the archived 330-record ITSx 1.1.3 evidence in `results/itsx/p04r4.*` and the published five-species benchmark in `data/processed/` (`reference.fasta`, `metadata.csv`, `loso_folds.csv`, `loho_folds.csv`, `qc_log.csv`). Git preserves the GenBank bytes for the manifest SHA-256 checks so Duhan can reproduce the entire dataset offline without NCBI credentials or a local ITSx installation.

NCBI places no restrictions of its own on GenBank redistribution and says it declines submissions that request reuse restrictions. Submitters may still hold intellectual property rights. Keep the accession versions and original source citations with the archive. [GenBank data usage](https://www.ncbi.nlm.nih.gov/genbank/about/) · [NCBI data policies](https://www.ncbi.nlm.nih.gov/home/about/policies/)

After team review, Duhan can use **Fetch origin** and **Pull origin** in GitHub Desktop
on the agreed branch and follow the [P16 setup checklist](docs/integration_and_final_testing.md#duhans-verification-checklist).
Run offline publication in a disposable copy when verifying byte-for-byte reproduction.

```powershell
.\.venv\Scripts\python.exe -m scripts.prepare_data --publish-final
```

**Downstream integration contract for Duhan (P06–P08, P11–P14):**
- **Fixed application / analysis library (`src/data/fasta_reader.py`):** Call `load_reference_records()` to read `data/processed/reference.fasta` and `data/processed/metadata.csv` (validated against `data/species.csv`) directly into shared `ReferenceRecord` objects (70 verified specimens across 5 active species), or `read_fasta(path)` for a strict uppercase `A/C/G/T` `{sequence_id: sequence}` mapping.
- **Dynamic evaluation (LOSO primary, LOHO secondary):** Never evaluate a query against the unfiltered `reference.fasta`. For each fold row in `data/processed/loso_folds.csv` (70 folds) or `data/processed/loho_folds.csv` (70 folds), filter the loaded `ReferenceRecord` list to `reference_sequence_ids` (pipe-delimited `|`) and run `query_sequence_id` strictly against that fold's reference subset, using identical query/reference subsets across NW, SW (`+2/-1/-2`), and local BLAST+. Static `validation.fasta` and `test.fasta` files are intentionally omitted so a static 60/20/20 split is never confused with LOSO/LOHO.

## P03 candidate collection and recovery

From the repository root in an activated PowerShell environment, provide a real NCBI contact address when prompted. Enter an API key only if you already have one.

```powershell
$env:NCBI_EMAIL = Read-Host 'NCBI contact email'
# Optional API key for this PowerShell session
# $env:NCBI_API_KEY = Read-Host 'NCBI API key' -MaskInput
python -m scripts.prepare_data --pilot
python -m scripts.prepare_data --pilot --resume
python -m scripts.prepare_data --species "Amanita phalloides" --max-per-species 8 --extended
```

Use the same options with `--resume` to replay that accession selection. A new limit or `--extended` creates a separate selection. Raw GenBank files are written to `data/raw/ncbi/`, the accession manifest to `data/raw/manifest.csv`, and the run summary to `results/tables/data_collection_summary.csv`. P03 leaves final ITS trimming, QC and splitting to P04.

If the archive needs to be restored, resume the saved expanded selection from the repository root in the PowerShell session that has `NCBI_EMAIL` set.

```powershell
.\.venv\Scripts\python.exe -m scripts.prepare_data --approved --max-per-species 50 --resume
```

The collector validates and reuses archived records, including the saved replacements. If Windows repeatedly denies a manifest replacement, close programs viewing the manifest before resuming. [Collection protocol](docs/data_collection.md)

## P04 offline ITS quality control and final dataset reproduction

Run the final offline publication pipeline from the repository root in PowerShell. It verifies all 300 original P03 + 30 supplementary GenBank files and their SHA-256 checksums, imports the archived 330-record ITSx 1.1.3 evidence (`results/itsx/p04r4.*`), applies the verified taxonomy resolutions and P04-R3 specimen/haplotype QC rules, and deterministically regenerates `data/processed/reference.fasta`, `metadata.csv`, `loso_folds.csv`, `loho_folds.csv`, `qc_log.csv`, summary tables, and figures without requiring NCBI credentials or a local ITSx installation.

```powershell
.\.venv\Scripts\python.exe -m scripts.prepare_data --publish-final
.\.venv\Scripts\python.exe -m pytest -q
```

Historical P04 / P04-R / P04-R2 audit modes (`--preprocess`, `--compare-markers`, `--marker its2`) and baselines (`results/tables/p04_baseline/`, `p04r_baseline/`, `p04r2_baseline/`) remain preserved for full reproducibility. See the [P04-FINAL preprocessing report](docs/data_preprocessing.md#p04-final--five-species-dataset-finalization-and-evaluation-contract) for per-species counts, taxonomy decisions, and evaluation contracts.

## Offline P09/P10 analyses

Install the official Windows MAFFT package and set `MAFFT_EXE` to its `mafft.bat`,
or pass the launcher with `--mafft`. From the repository root run:

```powershell
.\.venv\Scripts\python.exe -m scripts.run_analysis --reuse-historical
.\.venv\Scripts\python.exe -m scripts.run_phylogeny --reuse-historical
```

The commands regenerate the active matrices and tree figures from verified archived evidence.
Omit `--reuse-historical` to calculate the pair scores and alignment from the active FASTA. [MAFFT setup, figures and findings](docs/phylogenetic_analysis.md)

See the [project plan](PROJECT_PLAN.md) for the shared contracts and task assignments and the [decision log](docs/decisions.md) for the rationale behind the foundation.
