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

The [P02 species feasibility report](docs/species_research.md) records the species evidence and alternatives. P03 is complete with 300 verified GenBank records, 50 per species. P04-R3 re-audited the frozen archive offline with separate biological specimen and haplotype tracking, validated ITSx flank standardization, and role-aware QC-reference handling: full ITS yields **112 complete intervals, 65 accepted records, 62 verified independent specimens, and 31 unique accepted haplotypes** (preserving the 31 legacy P04-R2 groups). Both students jointly approved full ITS, the 8–12 verified specimen target, LOSO (primary) + LOHO (secondary) evaluation, and replacing *Amanita muscaria* with ***Chlorophyllum molybdites*** subject to live QC verification. P04-R4 prepared the curated publication-first *C. molybdites* candidate ledger (`data/p04r4_chlorophyllum_candidates.csv`), active-species filtering, and guarded catalog finalization (54 passing tests); live NCBI retrieval awaits a local PowerShell session with `NCBI_EMAIL`. No final benchmark FASTAs have been published yet.

## Shared dataset and Duhan’s setup

The shared P03 dataset is the 300 original GenBank files in `data/raw/ncbi/` (881,623 bytes, about 861 KiB). Include the raw files, manifest, saved accession selections, and collection evidence in the same reviewed data revision. Track the team's approved processed datasets and split metadata under `data/processed/` when P04 produces them. Git preserves the GenBank bytes for the manifest SHA-256 checks.

NCBI places no restrictions of its own on GenBank redistribution and says it declines submissions that request reuse restrictions. Submitters may still hold intellectual property rights. Keep the accession versions and original source citations with the archive. [GenBank data usage](https://www.ncbi.nlm.nih.gov/genbank/about/) · [NCBI data policies](https://www.ncbi.nlm.nih.gov/home/about/policies/)

Once the data revision is shared, Duhan can use **Fetch origin** and **Pull origin** in GitHub Desktop on the agreed branch. Follow the Windows setup above and run this check from the repository root. A matching checkout is ready for offline use without NCBI credentials.

```powershell
$records = Import-Csv data/raw/manifest.csv
if ($records.Count -ne 300 -or (Get-ChildItem data/raw/ncbi -File -Filter '*.gb').Count -ne 300) {
    throw 'Expected 300 manifest entries and 300 GenBank files.'
}
foreach ($record in $records) {
    if (!(Test-Path -LiteralPath $record.raw_file -PathType Leaf) -or
        (Get-FileHash -LiteralPath $record.raw_file -Algorithm SHA256).Hash -ne $record.file_sha256) {
        throw "Missing or changed file: $($record.raw_file)"
    }
}
```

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

## P04 offline ITS quality control

Run the audit from the repository root in PowerShell. It verifies the saved archive, imports the saved ITSx evidence, and writes the QC log, taxonomy and duplicate evidence, method comparison, P04-R3 specimen/haplotype mappings, boundary decisions, before-and-after comparison, candidate LOSO/LOHO evaluation folds, and figures. The saved evidence keeps this audit offline and requires no ITSx installation on a second computer.

```powershell
.\.venv\Scripts\python.exe -m scripts.prepare_data --compare-markers
.\.venv\Scripts\python.exe -m pytest -q
```

`--preprocess --marker its2` runs only the ITS2 audit. `--split` still enforces the existing 15-group gate while dataset publication awaits joint approval of the P04-R3 target, taxonomy holds, and LOSO/LOHO evaluation contract. For a fresh profile run, use `--export-itsx` to write an input FASTA and `--itsx-prefix` to import completed output. [P04-R3 audit and evaluation feasibility](docs/data_preprocessing.md#p04-r3--specimen-and-haplotype-recovery-and-losoloho-feasibility)

For the P04-R4 publication-first *Chlorophyllum molybdites* replacement batch, run this from a PowerShell session with `NCBI_EMAIL` set:

```powershell
$env:NCBI_EMAIL = Read-Host 'NCBI contact email'
.\.venv\Scripts\python.exe -m scripts.prepare_data --supplement --marker full --species "Chlorophyllum molybdites" --max-per-species 20
```

The batch prioritizes curated peer-reviewed accessions in `data/p04r4_chlorophyllum_candidates.csv`, saves records in `data/raw/supplementary/`, and leaves all 300 historical GenBank files untouched. See the [P04-R4 replacement workflow](docs/data_preprocessing.md#p04-r4--chlorophyllum-molybdites-replacement-workflow-and-historical-archive-preservation) for the follow-up ITSx and guarded `--finalize-replacement` commands.

See the [project plan](PROJECT_PLAN.md) for the shared contracts and task assignments and the [decision log](docs/decisions.md) for the rationale behind the foundation.
