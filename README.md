# Mushroom DNA Identification

**Comparative DNA Sequence Analysis and Molecular Identification of Edible and Poisonous Mushrooms** is a CENG461 Bioinformatics term project at Gazi University by Zeynep Gerçekdoğan and Duhan Demir.

The application compares a fungal full ITS sequence or fragment with a five-species reference library. It uses student implementations of Needleman–Wunsch and Smith–Waterman and integrates local BLAST+. It also displays genetic similarity, a Neighbor-Joining tree, and internal identification benchmarks. A reported species carries its catalogue category. The application cannot detect toxins or establish that an individual mushroom is safe to eat.

[Technical report (PDF)](docs/report/CENG461_Term_Project_Report.pdf) · [Editable report (Word)](docs/report/CENG461_Term_Project_Report.docx) · [Integration and reproduction checks](docs/integration_and_final_testing.md)

## Reference library

| Species | Catalogue category | Independent specimens |
| --- | --- | ---: |
| *Agaricus bisporus* | Edible | 12 |
| *Pleurotus ostreatus* | Edible | 13 |
| *Lentinula edodes* | Edible | 9 |
| *Agaricus xanthodermus* | Poisonous | 12 |
| *Amanita phalloides* | Poisonous | 24 |

The active release has **70 specimens, 32 literal sequences, and 31 assigned haplotypes**. The 330 retained GenBank files comprise 300 original and 30 supplementary records, including species outside the active library. The active FASTA and metadata are under `data/processed/`. LOSO excludes the query specimen, and LOHO also excludes its haplotype. Both have 70 eligible queries. The application uses a calibrated decision policy per method (identity / query coverage / margin / minimum length): NW 95 / 80 / 1 / 50 bp, SW 96.5 / 80 / 1.5 / 50 bp and BLAST+ 96.5 / 80 / 7.5 / 50 bp; the earlier 95 / 80 / 1 baseline can still be selected. **An identification is only the closest match among five species.** In an independent test, species outside the library were still given a library name in about 20% of SW and BLAST+ queries, mostly close relatives such as *Pleurotus eryngii*. [Evaluation v2](docs/evaluation_v2.md) · [Results and report notes (Turkish)](docs/report_changes.md) [Dataset provenance and finalization](docs/final_dataset_and_blast_validation.md) · [NW fragment audit](docs/nw_partial_query_verification.md)

## Windows setup

After obtaining the team-approved revision, install Windows x64 Python 3.12 and run these commands in PowerShell from the repository root. The pinned packages were verified on Python 3.12.10. [Python for Windows](https://docs.python.org/3.12/using/windows.html)

```powershell
py -3.12 --version
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -m pip check
```

BLAST+ 2.17.0+ enables live BLAST identification and the benchmark runners. MAFFT 7.526 enables phylogeny regeneration. Both are needed for a full test run with zero executable-dependent skips. The following variables use the project-local installation paths from the tool guides. `BLAST_BIN` points to the directory with `blastn.exe`, `makeblastdb.exe`, and `blastdbcmd.exe`. `MAFFT_EXE` points to the `mafft.bat` launcher. [BLAST+ archive and checksum commands](docs/pre_integration_review.md#windows-blast-verification-commands) · [MAFFT archive and extraction commands](docs/phylogenetic_analysis.md#historical-p10-setup-and-reproduction)

```powershell
$env:BLAST_BIN = (Resolve-Path '.venv/blast-tool/ncbi-blast-2.17.0+/bin').Path
$env:MAFFT_EXE = (Resolve-Path '.venv/mafft-tool/mafft-win/mafft.bat').Path
```

## Run the application

```powershell
.\.venv\Scripts\python.exe -m streamlit run app.py --server.address 127.0.0.1 --browser.gatherUsageStats false
```

Open the local URL printed by Streamlit. Stop it with Ctrl+C.

1. In **DNA Identification**, choose **Demo example**, keep source-specimen exclusion on, select **Compare All**, and run full-length ITS. All three methods should identify *A. bisporus* when BLAST+ is configured. At 50%, NW should return `UNKNOWN` and the two local methods should identify *A. bisporus*. You can also paste DNA or upload FASTA and choose a record.
2. In **Genetic Analysis**, inspect the reference metadata, saved similarity and distance heatmaps, and the saved 70-tip tree. The FASTA, metadata, aligned FASTA, Newick, and tree SVG can be downloaded.
3. In **Algorithm Comparison**, switch LOSO/LOHO, decision policy, and query length to inspect accuracy, macro F1, runtime and confusion counts. The saved full-length runs gave 70/70 correct for each method in both schemes and both tracks on this library.

The application uses local inputs and saved figures. NW, SW and the saved analysis pages work without BLAST+, and viewing the saved tree requires no MAFFT installation. See the report for verified application screenshots.

## Run the tests

Configure both executable paths above in the same terminal. The verified release baseline is **168 passed, zero failures, zero skips**.

```powershell
.\.venv\Scripts\python.exe -m pytest -q -rs -p no:cacheprovider --basetemp=".venv/pytest-local-$([guid]::NewGuid())"
```

## Reproduce the published dataset and results

Use a disposable copy of the repository with its own configured environment because these commands write output files. Offline publication verifies the GenBank manifests and uses the tracked ITSx evidence. Routine setup requires neither an NCBI account nor a local ITSx installation.

```powershell
# Verify the raw archive and publish the reference and fold files
.\.venv\Scripts\python.exe -m scripts.prepare_data --publish-final

# Recompute global similarity and the MAFFT/NJ analysis
.\.venv\Scripts\python.exe -m scripts.run_analysis
.\.venv\Scripts\python.exe -m scripts.run_phylogeny

# Recompute the nested and fixed-policy benchmarks, then render their figures
.\.venv\Scripts\python.exe -m experiments.identification_benchmark
.\.venv\Scripts\python.exe -m experiments.partial_sequence_test
.\.venv\Scripts\python.exe -m experiments.benchmark_figures

# Evaluation v2: calibration, robustness runs and figures. The independent test
# (experiments.final_evaluation) is run once and refuses to overwrite its results.
.\.venv\Scripts\python.exe -m experiments.calibration
.\.venv\Scripts\python.exe -m experiments.robustness
.\.venv\Scripts\python.exe -m experiments.policy_figures
```

The benchmark runners require BLAST+ and take several minutes. Use `--reuse-historical` on the P09/P10 runners to reuse their verified historical inputs. The original downloader is documented separately. For reproduction, retain accession versions and source citations. GenBank provided the sequences and UNITE supported taxonomy review. [Collection and recovery](docs/data_collection.md) · [GenBank data usage](https://www.ncbi.nlm.nih.gov/genbank/about/) · [UNITE](https://unite.ut.ee/)

## Repository layout and contributors

| Path | Contents |
| --- | --- |
| `app.py`, `config.py`, `src/` | Entry point, shared settings, and scientific and interface modules |
| `data/` | Raw archives, manifests, active reference library and fold definitions |
| `scripts/`, `experiments/`, `tests/` | Reproduction commands, benchmark runners and automated checks |
| `results/` | QC, matrices, figures, trees, benchmark and external evidence, historical snapshots |
| `docs/` | Report, integration instructions, decision log and methods |

Zeynep led collection, QC, reference publication, FASTA handling (P05), genetic analysis and the interface. Duhan implemented both aligners, species ranking, evaluation metrics (P12), benchmarks and the local BLAST adapter. Both contributed to shared decisions and integration. [Project plan](PROJECT_PLAN.md) · [Decision log](docs/decisions.md)

## Troubleshooting

- If PowerShell blocks activation, use the exact `.venv\Scripts\python.exe` commands above. Verify `py -3.12 --version` before creating the environment.
- If BLAST is unavailable, check all three executables in `BLAST_BIN` and restart Streamlit from the configured terminal. If phylogeny regeneration fails, verify `& $env:MAFFT_EXE --version`.
- If references or saved figures are missing, restore the tracked files from the agreed revision. Duhan’s independent release check can follow the documented GitHub Desktop and PowerShell steps. [Windows setup checklist](docs/integration_and_final_testing.md#duhans-verification-checklist)
