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

The [P02 species feasibility report](docs/species_research.md) records the candidate list, database searches, and decisions pending team review. Dataset collection and preparation, alignment and identification, analysis, evaluation, and the full dashboard are future stages. The planned `scripts.prepare_data`, `scripts.run_analysis`, and experiment commands become available in their assigned tasks.

See the [project plan](PROJECT_PLAN.md) for the shared contracts and task assignments and the [decision log](docs/decisions.md) for the rationale behind the foundation.
