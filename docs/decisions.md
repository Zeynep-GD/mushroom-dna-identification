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
