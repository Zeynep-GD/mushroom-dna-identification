# Shared technical decisions

## P01 foundation

- **Repository layout.** Import shared code through `src` and run commands from the repository root. Keep the initial Streamlit page in `app.py`, future view code in `src/ui`, and future algorithms in their own packages. Package initializers and `.gitkeep` files let both students start from the same layout after checkout.
- **Configuration.** Resolve paths from the location of `config.py` so moving a checkout requires no path edits. `DEFAULT_SCORING` uses the defaults declared in `ScoringConfig`. To try different scores, pass a new `ScoringConfig` to the algorithm. Quality limits are pending P04 and identification thresholds are pending P13. When P11 is implemented, its identification function will take explicit thresholds as specified in the plan.
- **Model and file contracts.** Standard-library dataclasses give both developers shared typed records. Alignment results use zero-based, half-open spans and percentage values from 0 to 100. The data formats remain as defined in Section 3, and Section 5 specifies how an unknown or ambiguous outcome is represented in a predictions CSV.
- **Dependencies and attribution.** Use a Python 3.12 virtual environment with the eight approved direct dependencies. Both students will confirm the resolved versions before pinning. Streamlit provides page rendering and pytest runs the smoke tests. The team owns the project code and will document its alignment implementations separately from future Biopython comparisons.

## Local P01 verification

On 10 December 2026, all eight direct dependencies installed and imported on Windows x64 using a Python 3.12.10 virtual environment. This is a record of one environment. The shared requirements remain unpinned until both students confirm their setups.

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
