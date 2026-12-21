# Mushroom DNA Identification

**Comparative DNA Sequence Analysis and Molecular Identification of Edible and Poisonous Mushrooms** is a CENG461 Bioinformatics term project at Gazi University by Zeynep Gerçekdoğan and Duhan Demir.

The application compares a fungal full ITS sequence or fragment with a five-species reference library. It uses student implementations of Needleman–Wunsch and Smith–Waterman and integrates local BLAST+. It also displays genetic similarity, a Neighbor-Joining tree, and internal identification benchmarks. A reported species carries its catalogue category. The application cannot detect toxins or establish that an individual mushroom is safe to eat.

[Technical report (PDF)](docs/report/CENG461_Term_Project_Report.pdf) · [Editable report (Word)](docs/report/CENG461_Term_Project_Report.docx) · [Presentation](docs/presentation/) · [AI usage disclosure](AI_USAGE.md)

## Reference library

| Species | Catalogue category | Independent specimens |
| --- | --- | ---: |
| *Agaricus bisporus* | Edible | 12 |
| *Pleurotus ostreatus* | Edible | 13 |
| *Lentinula edodes* | Edible | 9 |
| *Agaricus xanthodermus* | Poisonous | 12 |
| *Amanita phalloides* | Poisonous | 24 |

The active release has **70 specimens, 32 literal sequences, and 31 assigned haplotypes**. The 330 retained GenBank files comprise 300 original and 30 supplementary records, including species outside the active library. The active FASTA and metadata are under `data/processed/`. LOSO excludes the query specimen, and LOHO also excludes its haplotype. Both have 70 eligible queries.

## Decision policy and independent results

NW aligns both strings globally. SW selects a local alignment. Both use match +2, mismatch −1 and linear gap −2. BLAST+ searches the local reference subset and ranks species by bit score. The application ranks first and then evaluates the leading species.

| Policy | Identity ≥ | Query coverage ≥ | Margin strictly above | Minimum length |
| --- | ---: | ---: | --- | ---: |
| Calibrated NW | 95% | 80% | 1 rank-score point | 50 bp |
| Calibrated SW | 96.5% | 80% | 1.5 rank-score points | 50 bp |
| Calibrated BLAST+ | 96.5% | 80% | 7.5% relative bit-score lead | 50 bp |
| Baseline (all) | 95% | 80% | 1 point for NW/SW or 1% for BLAST+ | none |

**Calibrated** is the default. **Custom** uses the same numeric margin in method-specific units. NW/SW compare the two leading species by identity × query coverage / 100. BLAST+ uses 100 × (best − second) / best. A single species hit passes the margin gate. Missing hits or failed length, identity or coverage gates yield `UNKNOWN`. An insufficient lead yields `AMBIGUOUS`.

The frozen policy was tested once on **95 held-out GenBank records**. Each contributed full ITS and 12 fragments. The 1,235 queries are correlated. The table reports raw query counts.

| Method | Correct among 520 known queries, baseline → calibrated | False acceptances among 715 outside queries, baseline → calibrated |
| --- | --- | --- |
| NW | 39 → 39 | 11 → 11 |
| SW | 512 → 501 | 208 (29.1%) → 160 (22.4%) |
| BLAST+ | 513 → 499 | 229 (32.0%) → 140 (19.6%) |

All methods identified 39/40 known full ITS records. NW withheld all 480 known fragments and accepted 11/55 outside full ITS records. **The 5% false acceptance target was missed.** Close relatives such as *Pleurotus eryngii* often received a library name. A result indicates the closest accepted match within five species.

[Protocol and frozen settings (A2)](docs/evaluation_v2.md) · [Results](results/tables/evaluation_v2/) · [Figures](results/figures/evaluation_v2/) · [Dataset provenance](docs/final_dataset_and_blast_validation.md) · [NW fragment audit](docs/nw_partial_query_verification.md)

## Windows setup

Install Windows x64 Python 3.12 and run the commands below from the repository root in PowerShell. The pinned packages were verified on Python 3.12.10. [Python for Windows](https://docs.python.org/3.12/using/windows.html)

```powershell
py -3.12 --version
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -m pip check
```

[Install BLAST+ 2.17.0+ and MAFFT 7.526](docs/tool_setup.md). BLAST+ powers live searches and the benchmark runners. MAFFT regenerates the phylogeny. Both are required for all 181 tests. Substitute your installation paths if you already have the tools.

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
3. In **Algorithm Comparison**, open **Internal benchmark** and switch LOSO/LOHO, nested calibration or fixed baseline, and query length to inspect accuracy, macro F1, runtime and confusion counts. The saved full-length runs gave 70/70 correct for each method in both schemes and both tracks on this library. Open **Independent test** to compare baseline and calibrated policies on the held-out data.

The application uses local inputs and saved figures. NW, SW and the saved analysis pages work without BLAST+, and viewing the saved tree requires no MAFFT installation. The report preserves earlier screenshots and describes the current controls in Section 5.3.

## Run the tests

Configure both executable paths above in the same terminal. The verified release baseline is **181 passed, zero failures, zero skips**.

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

The grid output in `selected_policy.json` precedes amendment A2. The frozen application settings are in `config.py` and `independent_test_run.json`. Do not rerun the one-time independent test. The benchmark runners require BLAST+ and take several minutes. Use `--reuse-historical` on the P09/P10 runners to reuse their verified historical inputs. The original downloader is documented separately. For reproduction, retain accession versions and source citations. GenBank provided the sequences and UNITE supported taxonomy review. [Collection and recovery](docs/data_collection.md) · [GenBank data usage](https://www.ncbi.nlm.nih.gov/genbank/about/) · [UNITE](https://unite.ut.ee/)

## Repository layout and contributors

| Path | Contents |
| --- | --- |
| `app.py`, `config.py`, `src/` | Entry point, shared settings, and scientific and interface modules |
| `data/` | Raw archives, manifests, active reference library and fold definitions |
| `scripts/`, `experiments/`, `tests/` | Reproduction commands, benchmark runners and automated checks |
| `results/` | QC, matrices, figures, trees, benchmark and external evidence, historical snapshots |
| `docs/` | Report, presentation directory, tool setup and scientific methods |

Zeynep led collection, QC, reference publication, FASTA handling (P05), genetic analysis and the interface. Duhan implemented both aligners, species ranking, evaluation metrics (P12), benchmarks and the local BLAST adapter. Both contributed to shared decisions and integration.

## Troubleshooting

- If PowerShell blocks activation, use the exact `.venv\Scripts\python.exe` commands above. Verify `py -3.12 --version` before creating the environment.
- If BLAST is unavailable, check all three executables in `BLAST_BIN` and restart Streamlit from the configured terminal. If phylogeny regeneration fails, verify `& $env:MAFFT_EXE --version`.
- If references or saved figures are missing, restore the tracked files from the agreed revision.
