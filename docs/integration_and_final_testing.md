# P16 integration and reproducibility verification

Technical verification passed on 20 December 2026. The work started from a clean
`zeynep` worktree at `904b148` (P15). A fresh virtual environment was created from
Python 3.12.10 x64 in an extracted Git snapshot under a Windows path with spaces.
The initial install used `requirements.txt` and temporary constraints for the
eight previously tested versions. The P16 direct pins match those versions.
The final requirements check and `pip check` passed in that environment. All eight
modules loaded from its own virtual environment. The installation did not use the
existing environment's packages. [Python 3.12 virtual environments](https://docs.python.org/3.12/library/venv.html)

| Direct dependency | Verified version |
| --- | --- |
| Biopython | 1.88 |
| NumPy | 2.5.5 |
| pandas | 3.1.2 |
| Matplotlib | 3.11.2 |
| seaborn | 0.13.2 |
| scikit-learn | 1.10.0 |
| Streamlit | 1.68.0 |
| pytest | 9.2.0 |

All three local BLAST+ executables were available at version 2.17.0+. The adapter
built, inspected and searched a temporary database in a path with spaces. MAFFT
7.526 ran from a path with spaces and aligned the canonical FASTA. The app starts
locally and reads the saved analyses. BLAST+ is needed for live BLAST searches
and its executable tests. MAFFT is needed for phylogeny regeneration and its
executable test. The controlled unavailable-tool checks passed.
[NCBI BLAST+ 2.17.0 distribution](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.17.0/) · [MAFFT Windows distribution](https://mafft.cbrc.jp/alignment/software/windows_without_cygwin.html)

## Dataset and scientific outputs

| Active ITS species | Specimens |
| --- | ---: |
| *Agaricus bisporus* | 12 |
| *Pleurotus ostreatus* | 13 |
| *Lentinula edodes* | 9 |
| *Agaricus xanthodermus* | 12 |
| *Amanita phalloides* | 24 |
| **Total** | **70** |

- The FASTA, metadata, map and QC records agree on the active specimens. Sequence
  IDs and verified specimen groups are unique. FASTA bases, lengths, species
  and catalogue categories validate. There are 34 edible-category specimens,
  36 poisonous-category specimens, 32 literal sequences and 31 assigned haplotypes.
  QB044644.1 remains outside the active library with its exclusion and source evidence preserved.
- Each of the 70 LOSO folds excludes the query specimen. Each of the 70 LOHO folds
  also excludes the assigned haplotype. Every reference set retains the true species.
  LOSO contains 48 known-barcode and 22 unseen-barcode queries. All LOHO queries are
  unseen at the assigned haplotype level.
- All 330 versioned GenBank records match their manifest file and sequence SHA-256
  values (300 original, 30 supplementary, 973,046 bytes total). Offline publication
  reproduced 11 canonical Git files byte for byte. These included the FASTA, metadata,
  both fold manifests, QC log, final summary and map, and four P04-R3 evidence CSVs.
- P09 regenerated both 70 × 70 matrices from 2,415 global alignments. The IDs, symmetry,
  numeric ranges, diagonals, and identity-to-distance conversion checked out. The five CSVs
  matched byte for byte and four heatmaps matched pixel for pixel. Within- and between-species
  means were 99.56% and 69.60%, respectively. [P09 methods](genetic_similarity.md)
- P10 independently regenerated the 70 × 802 alignment in 10.15 seconds of MAFFT time.
  Ungapped sequences match the active FASTA. The aligned FASTA, p-distance and comparable-site
  matrices, Newick and tree PNG matched byte for byte. The unrooted tree has 70 tips and
  24 signed negative branches, with a minimum of approximately −0.00026134.
  [P10 methods](phylogenetic_analysis.md)
- Both benchmark tracks contain 1,680 predictions across 24 method/scenario cells.
  Fold IDs, predictions, summaries, runtimes and confusion counts agreed. The nested
  validation query and hit sets stay within each outer fold's reference set. Fixed-policy
  evidence uses 95% identity, 80% query coverage and margin 1. All three methods were
  70/70 correct in each of the four full-length track/protocol combinations. The three
  saved benchmark figures were reproduced pixel for pixel from the saved tables. The separate
  external NCBI BLAST JSON passed its checksum. [P14 release evidence](final_dataset_and_blast_validation.md)

## Identification, interface and tests

The verified example was MH856148.1, using its 69-reference LOSO set. The full
and 50% demo used source exclusion in the app. The 75% and 25% fragments were
pasted using the same reference subset in a controlled Streamlit test. The UI
matched direct backend calls for all three methods, including each method's
individual full-length run and **Compare All**.

| Query | Needleman–Wunsch | Smith–Waterman | Local BLAST+ |
| --- | --- | --- | --- |
| Full (649 bp) | Identified | Identified | Identified |
| 75% (487 bp) | Unknown, 75.04% identity | Identified | Identified |
| 50% (324 bp) | Unknown, 49.92% identity | Identified | Identified |
| 25% (162 bp) | Unknown, 27.43% identity | Identified | Identified |

Every named result was *A. bisporus* with 100% identity and coverage. The NW
partial results also had 100% query coverage. In the 75% example, all 487 submitted
bases matched MH863182.1, with 162 gap columns in the 649-column global alignment.
All 420 saved fixed-policy partial NW results were unknown and fell below 95%
identity. Of those, 254 failed only identity and 166 also failed margin. The
separate partial NW policy remains under team discussion. [P15 verification](nw_partial_query_verification.md)

The browser smoke test covered the landing page, full and partial demos, result
invalidation, three Genetic Analysis tabs, active FASTA and Newick downloads
(both matched the files served), and the fixed-policy LOHO 25% benchmark view.
The tree-method card clipped its label at desktop width. It now displays “NJ,”
with the full name in the caption and help text. The existing UI test covers both.

Streamlit tests covered pasted DNA, single- and multi-record FASTA, invalid and
empty input, and an ambiguous fixture. Unknown and ambiguous outcomes withheld
the species and catalogue category. Temporary paths exercised missing reference
files, figures and benchmark tables. NW and SW still worked with BLAST+ absent,
and saved Genetic Analysis still rendered with MAFFT absent. The suite also
covered alignment edge cases and an actual BLAST+ subprocess failure.
Compare All also passed with non-loopback Python connections and DNS blocked.

| Complete pytest run with BLAST+ and MAFFT | Passed | Failed | Skipped | Time |
| --- | ---: | ---: | ---: | ---: |
| Clean snapshot baseline | 168 | 0 | 0 | 15.19 s |
| Clean environment with P16 changes | 168 | 0 | 0 | 13.53 s |
| Final working checkout | 168 | 0 | 0 | 14.25 s |

The baseline tracks 658 files occupying 16,637,171 bytes of content, with the
largest file under 729 kB. The audit found no tracked virtual environment, caches,
local executables, BLAST databases, credential files or hard-coded personal Windows
paths. Environment files and local scratch paths are ignored. Duplicate scientific
content occurs in historical snapshots, publication evidence, and the two benchmark
tracks. Those files document separate runs or publication states.
The tracked snapshot was sufficient to reproduce the release. The final P18 archive
and its content review remain part of P18.

## Duhan's verification checklist

1. After team review, use **Fetch origin** and **Pull origin** in GitHub Desktop for
   the team's agreed revision containing P16 and its P14/P15 inputs. Confirm the
   revision and a clean working copy with `git log -1 --oneline` and `git status --short`.
2. Install Windows x64 Python 3.12 and run the following from the repository root.

   ```powershell
   py -3.12 --version
   py -3.12 -m venv .venv
   .\.venv\Scripts\python.exe -m pip install -r requirements.txt
   .\.venv\Scripts\python.exe -m pip check
   ```

3. Extract BLAST+ and MAFFT into the ignored folders below. Use the documented
   installer commands for each archive. Set both variables in the PowerShell
   session used for the test run. [BLAST+ download and checksum commands](pre_integration_review.md#windows-blast-verification-commands) · [MAFFT download and extraction commands](phylogenetic_analysis.md#historical-p10-setup-and-reproduction)

   ```powershell
   $env:BLAST_BIN = (Resolve-Path '.venv/blast-tool/ncbi-blast-2.17.0+/bin').Path
   $env:MAFFT_EXE = (Resolve-Path '.venv/mafft-tool/mafft-win/mafft.bat').Path
   foreach ($name in 'blastn','makeblastdb','blastdbcmd') { & (Join-Path $env:BLAST_BIN "$name.exe") -version }
   & $env:MAFFT_EXE --version
   .\.venv\Scripts\python.exe -m pytest -q -rs -p no:cacheprovider --basetemp=".venv/pytest-local-$([guid]::NewGuid())"
   .\.venv\Scripts\python.exe -m streamlit run app.py --server.address 127.0.0.1 --browser.gatherUsageStats false
   ```

4. In DNA Identification, choose **Demo example** and **Compare All**. Keep source
   exclusion enabled. Full-length ITS should name *A. bisporus* with all three methods.
   The 50% demo should show NW as unknown and both local methods as identified. Open the
   saved heatmaps, 70-tip tree and benchmark comparison. Stop the server with Ctrl+C.
5. To verify regeneration, run these from an isolated copy with its own configured
   environment. Publication reads the tracked GenBank and ITSx archive.

   ```powershell
   .\.venv\Scripts\python.exe -m scripts.prepare_data --publish-final
   .\.venv\Scripts\python.exe -m scripts.run_analysis
   .\.venv\Scripts\python.exe -m scripts.run_phylogeny
   .\.venv\Scripts\python.exe -m experiments.benchmark_figures
   ```

P16's technical checks passed in the isolated Windows x64 environment. Duhan's verification
of this revision on his computer and the partial NW policy decision remain team items.
The team can use the verified release for P17 report and P18 demo preparation after review.
