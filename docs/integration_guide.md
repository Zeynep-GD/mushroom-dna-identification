# Integration guide for the alignment, identification and benchmark modules

For Zeynep (P09, P10, remote BLAST, P15) and for the joint tasks. Written by Duhan, 15 December 2026.
Run everything from the repository root. The shared dataclasses and signatures of `PROJECT_PLAN.md`
Section 5 are unchanged.

## Active release after P14-FINAL

The active reference library has **70 specimens**. `load_reference_records()` uses the revised FASTA
and metadata. P15 should pass `config.MIN_IDENTITY_PCT`, `config.MIN_QUERY_COVERAGE_PCT` and
`config.MIN_MARGIN` to identification. The team approved 95/80/1 for the provisional full-ITS
application. BLAST still ranks first. On this Windows checkout all BLAST+ 2.17.0 executable
tests passed after setting `BLAST_BIN` to its ignored `.venv/blast-tool/.../bin` folder.

Run the P13 scripts for the two active tracks. The fold-calibrated outputs use
`results/tables/benchmark/`; the fixed app-policy outputs use its `application/` subdirectory.
Both use the 70 active LOSO/LOHO folds. P09 and P10 active outputs use the revised reference library.
The 71-specimen and 70 sensitivity comparisons below are historical.
[Release, commands and active results](final_dataset_and_blast_validation.md)

## P15 application

`app.py` routes three views under `src/ui/`. **DNA Identification** is the landing page
and runs the shared strict FASTA parser or DNA normalizer and the existing NW/SW or local
BLAST+ adapter. **Genetic Analysis** reads active metadata, saved P09 matrices and plots,
and P10 alignment and tree outputs. **Algorithm Comparison** reads the active nested and
fixed-policy benchmark tables, including confusion counts.

Run from the repository root. Configure `BLAST_BIN` if BLAST+ is installed locally.
Set `MAFFT_EXE` for the MAFFT integration test only.

```powershell
$env:BLAST_BIN = (Resolve-Path '.venv/blast-tool/ncbi-blast-2.17.0+/bin').Path
$env:MAFFT_EXE = (Resolve-Path '.venv/mafft-tool/mafft-win/mafft.bat').Path
.\.venv\Scripts\python.exe -m streamlit run app.py --server.address 127.0.0.1
.\.venv\Scripts\python.exe -m pytest -q -rs -p no:cacheprovider --basetemp=".venv/pytest-local-$([guid]::NewGuid())"
```

The application checks optional BLAST+ executables only when BLAST+ is requested. When
available, the adapter builds a temporary database from the selected references. Live
BLAST+ timing includes that setup. Saved benchmark BLAST+ timing lists database setup
separately. The comparisons use the published full-ITS settings by default. The interface
invalidates results when the input, selected method, reference list, or gates change.
Selecting a method to inspect within **Compare All** reuses the completed run.

The source-excluded demo removes one specimen. Other specimens may share its barcode,
so demo predictions are separate from generalization evidence. BLAST+ details display
HSP coordinates and metrics from the adapter. NW and SW also display aligned strings.
The historical library stays outside the normal interface. [NW verification](nw_partial_query_verification.md)

P16 verified the release in a fresh Windows x64 Python 3.12.10 environment. The full
suite ran with BLAST+ 2.17.0+ and MAFFT 7.526 configured in a checkout path containing spaces.
Dataset publication and the application use the local archive and saved evidence.
Duhan's machine check and the NW partial-query policy discussion are pending.
[P16 results and teammate checklist](integration_and_final_testing.md)

## 1. What is available

| Module | Use it for |
| --- | --- |
| `src/alignment/needleman_wunsch.py` | `needleman_wunsch(query, reference, scoring)`: global alignment (P06) |
| `src/alignment/smith_waterman.py` | `smith_waterman(query, reference, scoring)`: local alignment (P07) |
| `src/alignment/biopython_adapter.py` | `biopython_score(...)`: independent score for checks only (P08) |
| `src/identification/species_identifier.py` | `identify_species(...)`: ranking and unknown/ambiguous rules (P11) |
| `src/identification/blast_adapter.py` | local `makeblastdb` and `blastn` (P14, local part) |
| `src/evaluation/metrics.py` | `calculate_metrics(y_true, y_pred)` (P12) |
| `src/evaluation/visualization.py` | confusion matrices and accuracy curves (P12) |
| `src/evaluation/benchmark.py` | folds, fragments and threshold selection (P13) |

## 2. P09: similarity matrix

```python
import config
from src.alignment.needleman_wunsch import needleman_wunsch
from src.data.fasta_reader import load_reference_records

records = load_reference_records()
result = needleman_wunsch(records[0].sequence, records[1].sequence, config.DEFAULT_SCORING)
similarity = result.identity_pct          # 0..100
distance = 1 - result.identity_pct / 100  # Section 5 definition
```

- One alignment of two full ITS sequences takes about 10 ms, so the 2,485 different pairs of
  71 records take about 25 seconds.
- Compute each pair once and mirror it. Scores are symmetric. With tied optimal alignments, however,
  swapping the two sequences can select another path with a slightly different identity.
- Use **global** identity for P09. SW identity describes only the matching region.

## 3. P15: identification view

```python
from src.data.fasta_reader import load_reference_records, normalize_dna_sequence
from src.identification.species_identifier import identify_species

query = normalize_dna_sequence(user_text)
result = identify_species(
    query, load_reference_records(), "sw", config.DEFAULT_SCORING,
    min_identity_pct=95, min_query_coverage_pct=80, min_margin=1,
)
result.status             # "identified", "unknown" or "ambiguous"
result.predicted_species  # None unless the status is "identified"
for match in result.matches:  # best hit of every species, best first
    print(match.species, match.rank_score, match.alignment.aligned_query)
```

A search against all 71 references takes about 0.7 seconds.

**Historical proposal before P14-FINAL.** `config.py` still holds `None`. For full ITS queries I propose
identity 95, coverage 80 and margin 1. The benchmark selected only the identity value. It chose 0 for
coverage and margin because neither changed a full-length result: every correct answer had at least
99.6 % coverage and a margin above 6. The values 80 and 1 are a precaution against short local matches.
They were not selected or tested as a separate setting.

## 4. Local BLAST+

1. Download `ncbi-blast-2.17.0+-x64-win64.tar.gz` from the
   [official NCBI folder](https://ftp.ncbi.nlm.nih.gov/blast/executables/LATEST/), compare its MD5 value
   with the `.md5` file, and extract it outside the repository.
2. Point the project to its `bin` folder for the current PowerShell window:

   ```powershell
   $env:BLAST_BIN = "C:\path\to\ncbi-blast-2.17.0+\bin"
   ```

```python
import tempfile
from pathlib import Path
from src.identification.blast_adapter import build_database, identify_from_hits, search_database

with tempfile.TemporaryDirectory() as folder:
    database = build_database(load_reference_records(), Path(folder))
    hits = search_database({"query": query}, database)["query"]
result = identify_from_hits(hits, 95, 80, 1)
```

Without BLAST+ the three tests that need it are skipped and NW/SW work normally. The adapter turns off
the BLAST+ usage reports, so nothing is sent to NCBI. The remote NCBI comparison is a separate task.

## 5. Repeat the results

```powershell
python -m pytest -q
python -m experiments.alignment_comparison        # about 15 seconds
python -m experiments.identification_benchmark    # about 10 minutes, needs BLAST+
python -m experiments.partial_sequence_test       # about 25 minutes, needs BLAST+
python -m experiments.benchmark_figures
```

The tables are in `results/tables/benchmark/`:

| File | Content |
| --- | --- |
| `benchmark_metrics.csv`, `partial_metrics.csv` | agreed metric columns for every method and scenario |
| `benchmark_details.csv`, `partial_details.csv` | unknown, ambiguous and wrong counts, LOSO known/unseen barcodes |
| `predictions_<scenario>.csv` | agreed prediction columns, one file per scenario |
| `*_fold_evidence.csv` | thresholds, margin and score of every single decision |
| `*_fragments.csv`, `*_environment.json` | fragment positions, machine, versions and settings |

`loho_50pct` means LOHO folds with 50 % of each query. The ending `_without_QB044644.1` marks the
sensitivity analysis (see [data quality notes](data_quality_notes.md)).

## 6. Results

Historical accuracy with all 71 queries. Thresholds were selected separately in each fold.

| Query length | Folds | NW | SW | blastn |
| --- | --- | --- | --- | --- |
| 100 % | LOSO / LOHO | 0.986 / 0.986 | 0.986 / 0.986 | 0.986 / 0.986 |
| 75 % | LOSO / LOHO | 0.972 / 0.972 | 0.972 / 0.972 | 0.972 / 0.972 |
| 50 % | LOSO / LOHO | 0.690 / 0.704 | 0.972 / 0.972 | 0.958 / 0.958 |
| 25 % | LOSO / LOHO | 0.000 / 0.000 | 0.972 / 0.972 | 0.958 / 0.958 |

Sensitivity analysis, LOHO without `QB044644.1` (70 queries):

| Query length | NW | SW | blastn |
| --- | --- | --- | --- |
| 100 % | 1.000 | 1.000 | 1.000 |
| 75 % | 0.986 | 0.986 | 0.986 |
| 50 % | 0.714 | 0.986 | 0.971 |
| 25 % | 0.000 | 0.986 | 0.971 |

- **Full sequences.** `QB044644.1` is the only error of all three methods, and it is reported as unknown.
- **NW and fragments.** Global alignment must place the whole reference, so a 25 % fragment gets about
  26 % identity. The shortest references then rank first: NW put *P. ostreatus* on top for 69 of 71
  queries. No identity threshold separates right from wrong, so the selection withholds every name.
  Without thresholds, 0.225 of the best hits are correct.
- **Wrong names.** With the selected thresholds, the only wrong species name in each scheme is one NW
  answer at 50 %. All other errors are unknown or ambiguous.
- **Runtime.** Per full-length LOHO query: NW 608 ms, SW 636 ms, blastn 48 ms. The blastn time includes
  starting the program. Building a database took about 40 ms more. NW/SW are educational NumPy
  implementations, so this is not a general speed ranking of the algorithms.

## 7. Limitations to state in the report

- Equal full-length scores do not show that the methods are equivalent. The five species are far apart
  (highest identity between species: 92.7 %, the two *Agaricus*), so the task reaches its ceiling.
- Folds are not independent. There are 33 different sequences behind the 71 records, and the folds share
  most of their references. Do not present the 71 decisions as 71 independent trials.
- Any integer identity threshold from 93 to 96 gives the same validation result. The value 95 is the
  middle of that range and not a universal ITS limit.
- Thresholds are tuned with species removed from the library. This is an internal simulation with
  distant species. **There is no independent test of unknown species, so no success rate for detecting
  them may be claimed.**
- Partial queries use one random fragment per record and length, and thresholds were selected per
  length. A fragment made only of the conserved 5.8S region carries little species information.
- BLAST validation queries search the fold's database, and hits of excluded records are removed
  afterwards. Bit scores do not depend on database size. E-values do, which matters only for very weak hits
  near the cutoff of 10.
- All queries must have the same orientation as the references. Reverse complements are not searched.
- The result is not advice on whether a mushroom can be eaten.

## 8. Offline P10 phylogeny

Run `python -m scripts.run_phylogeny` after installing MAFFT and setting
`MAFFT_EXE` or passing `--mafft`. The active tree uses the revised 70 references.
The historical 70-tip sensitivity tree was built from an independent MAFFT alignment and supplies the verified active alignment.
The output p-distances use pairwise deletion of gaps and ambiguous bases.
P13 continues to use the published LOSO and LOHO manifests independently of
these trees. [Setup, output paths and results](phylogenetic_analysis.md)
