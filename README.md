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
.\.venv\Scripts\Activate.ps1
python --version
python -m pip install -r requirements.txt
python -m pip check
python -m pytest -q
python -m streamlit run app.py
```

In VS Code, use **Python: Select Interpreter** and choose `.venv\Scripts\python.exe`. If PowerShell blocks activation, invoke the interpreter directly by replacing `python` in the commands above with `.\.venv\Scripts\python.exe`. Use Ctrl+C in the terminal to stop Streamlit.

## Status and next stages

The P01 foundation includes the shared configuration and models, import and layout smoke tests, and a Streamlit welcome page that runs without data. P01 awaits both students’ setup confirmation. Each student should run the commands above and record the resolved versions with `python -m pip list`. Confirm the versions together before pinning them, and review and integrate P01 into `main` before starting independent development on `zeynep` and `duhan`.

The [P02 species feasibility report](docs/species_research.md) records the species evidence and alternatives. P03 collected 300 verified GenBank records (50 per original species), and P04-R4 added 30 supplementary *Chlorophyllum molybdites* records (**330 total archived GenBank files**, 0 SHA-256 mismatches). After live QC confirmed only 1 verified specimen each for *Amanita muscaria* and *Chlorophyllum molybdites*, the team finalized a **five-species active catalog** (`data/species.csv`: 3 edible — *Agaricus bisporus*, *Pleurotus ostreatus*, *Lentinula edodes*; 2 poisonous — *Agaricus xanthodermus*, *Amanita phalloides*) while preserving all 330 raw records on disk. **P04 (P04-FINAL) and P05 (FASTA Reader & Reference Loading, transferred to Zeynep while P12 transferred to Duhan) are complete:** `src/data/fasta_reader.py` loads all **71 verified independent biological specimens** (`35` edible / `36` poisonous, **32 unique full-ITS haplotypes**, 587–672 bp, **71/71 LOSO** and **71/71 LOHO** eligible) into shared `ReferenceRecord` objects (**76 passing pytest tests**). Duhan's P06-P08, P11-P13 and local BLAST+ implementation are integrated. P09 is tested on the shared library and awaits team review. Run `python -m scripts.run_analysis` from the repository root to regenerate the offline tables and figures. [P09 method and results](docs/genetic_similarity.md)

## Shared dataset and Duhan’s setup

The shared archive contains **330 unmodified GenBank files**: 300 original P03 files in `data/raw/ncbi/` (`data/raw/manifest.csv`) plus 30 supplementary P04-R4 files in `data/raw/supplementary/` (`data/raw/supplementary/manifest.csv`), together with the archived 330-record ITSx 1.1.3 evidence in `results/itsx/p04r4.*` and the published five-species benchmark in `data/processed/` (`reference.fasta`, `metadata.csv`, `loso_folds.csv`, `loho_folds.csv`, `qc_log.csv`). Git preserves the GenBank bytes for the manifest SHA-256 checks so Duhan can reproduce the entire dataset offline without NCBI credentials or a local ITSx installation.

NCBI places no restrictions of its own on GenBank redistribution and says it declines submissions that request reuse restrictions. Submitters may still hold intellectual property rights. Keep the accession versions and original source citations with the archive. [GenBank data usage](https://www.ncbi.nlm.nih.gov/genbank/about/) · [NCBI data policies](https://www.ncbi.nlm.nih.gov/home/about/policies/)

Once the data revision is shared, Duhan can use **Fetch origin** and **Pull origin** in GitHub Desktop on the agreed branch, follow the Windows setup above, and verify both raw integrity and offline dataset reproduction:

```powershell
.\.venv\Scripts\python.exe -m scripts.prepare_data --publish-final
.\.venv\Scripts\python.exe -m pytest -q
```

**Downstream integration contract for Duhan (P06–P08, P11–P14):**
- **Fixed application / analysis library (`src/data/fasta_reader.py`):** Call `load_reference_records()` to read `data/processed/reference.fasta` and `data/processed/metadata.csv` (validated against `data/species.csv`) directly into shared `ReferenceRecord` objects (71 verified specimens across 5 active species), or `read_fasta(path)` for a strict uppercase `A/C/G/T` `{sequence_id: sequence}` mapping.
- **Dynamic evaluation (LOSO primary, LOHO secondary):** Never evaluate a query against the unfiltered `reference.fasta`. For each fold row in `data/processed/loso_folds.csv` (71 folds) or `data/processed/loho_folds.csv` (71 folds), filter the loaded `ReferenceRecord` list to `reference_sequence_ids` (pipe-delimited `|`) and run `query_sequence_id` strictly against that fold's reference subset, using identical query/reference subsets across NW, SW (`+2/-1/-2`), and local BLAST+. Static `validation.fasta` and `test.fasta` files are intentionally omitted so a static 60/20/20 split is never confused with LOSO/LOHO.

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

## P10 offline ITS phylogeny

Install the official Windows MAFFT package and set `MAFFT_EXE` to its `mafft.bat`,
or pass the launcher with `--mafft`. From the repository root run:

```powershell
.\.venv\Scripts\python.exe -m scripts.run_phylogeny
```

The command independently aligns the full and sensitivity libraries and exports
the aligned FASTAs, MSA p-distance matrices and unrooted NJ trees. The main
analysis retains QB044644.1. [MAFFT setup, figures and findings](docs/phylogenetic_analysis.md)

See the [project plan](PROJECT_PLAN.md) for the shared contracts and task assignments and the [decision log](docs/decisions.md) for the rationale behind the foundation.
