"""Read the finalized local assets with cache invalidation on file changes."""

from pathlib import Path

import pandas as pd
import streamlit as st

import config
from src.data.fasta_reader import load_reference_metadata, load_reference_records
from src.models import ReferenceRecord

REFERENCE_FASTA = config.PROCESSED_DATA_DIR / "reference.fasta"
REFERENCE_METADATA = config.PROCESSED_DATA_DIR / "metadata.csv"
METHOD_LABELS = {"nw": "Needleman–Wunsch", "sw": "Smith–Waterman", "blastn": "BLAST+"}
METHOD_COLORS = ["#236345", "#608E76", "#A16A3C"]
NW_PARTIAL_NOTE = (
    "Needleman–Wunsch aligns both sequences end to end, so a partial query is penalised for every "
    "reference base it does not cover. Identity then stays near query length / reference length, "
    "which also favours short references: the leading species itself can be wrong. "
    "Use NW for full-length ITS."
)


def revision(path: Path) -> tuple[int, int]:
    stat = path.stat()
    return stat.st_mtime_ns, stat.st_size


@st.cache_data(show_spinner=False)
def _references(
    paths: tuple[Path, Path, Path], versions: tuple[tuple[int, int], ...]
) -> tuple[list[ReferenceRecord], pd.DataFrame]:
    fasta, metadata, catalog = paths
    return load_reference_records(fasta, metadata, catalog), pd.DataFrame(load_reference_metadata(metadata))


def reference_library() -> tuple[list[ReferenceRecord], pd.DataFrame]:
    paths = (REFERENCE_FASTA, REFERENCE_METADATA, config.DATA_DIR / "species.csv")
    return _references(paths, tuple(revision(path) for path in paths))


@st.cache_data(show_spinner=False)
def _csv(path: Path, version: tuple[int, int]) -> pd.DataFrame:
    return pd.read_csv(path)


def saved_table(path: Path) -> pd.DataFrame:
    return _csv(path, revision(path))
