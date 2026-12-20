"""Interactive identification using the existing NW, SW, and local BLAST APIs."""

from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

import pandas as pd
import streamlit as st

import config
from src.data.fasta_reader import normalize_dna_sequence, parse_fasta_text
from src.evaluation.benchmark import make_fragment
from src.identification.blast_adapter import (
    BlastError, BlastHit, BlastIdentification, bit_score_margin, build_database,
    find_program, identify_from_hits, search_database,
)
from src.identification.species_identifier import identify_species, species_margin
from src.models import AlignmentResult, IdentificationResult, ReferenceRecord, SpeciesMatch
from src.ui.common import METHOD_LABELS, NW_PARTIAL_NOTE, reference_library

INPUTS = ("Paste DNA", "Upload FASTA", "Demo example")
METHODS = (*METHOD_LABELS.values(), "Compare All")
DESCRIPTIONS = {
    "Needleman–Wunsch": "Global alignment for comparable full-length sequences.",
    "Smith–Waterman": "Local alignment of the highest-scoring shared region.",
    "BLAST+": "Local nucleotide search against the selected reference library.",
    "Compare All": "Run all three methods with the same query and references.",
}


@dataclass(frozen=True)
class Query:
    identifier: str
    sequence: str
    excluded_id: str | None = None


@dataclass
class MethodRun:
    method: str
    result: IdentificationResult | BlastIdentification | None
    milliseconds: float
    error: str | None = None


def parse_upload(content: bytes, filename: str) -> dict[str, str]:
    try:
        text = content.decode("utf-8-sig")
    except UnicodeError as error:
        raise ValueError("Upload a FASTA file encoded as UTF-8.") from error
    return parse_fasta_text(text, source_name=filename)


def _query(records: list[ReferenceRecord], accessions: dict[str, str], mode: str) -> Query | None:
    if mode == INPUTS[0]:
        text = st.text_area("DNA sequence", placeholder="Paste an A/C/G/T sequence", height=150)
        return Query("Pasted sequence", normalize_dna_sequence(text)) if text else None
    if mode == INPUTS[1]:
        upload = st.file_uploader("FASTA file", type=["fa", "fasta", "fna", "txt"])
        if upload is None:
            return None
        sequences = parse_upload(upload.getvalue(), upload.name)
        identifier = st.selectbox("Query record", list(sequences)) if len(sequences) > 1 else next(iter(sequences))
        return Query(identifier, sequences[identifier])

    source = next((ref for ref in records if accessions[ref.sequence_id] == "MH856148.1"), records[0])
    example = st.selectbox("Reference example", ["Full-length ITS", "Partial ITS (50%)"])
    partial = example.startswith("Partial")
    start, sequence = make_fragment(source, 50 if partial else 100)
    accession = accessions[source.sequence_id]
    st.caption(f"Reference-library specimen {accession} · {source.species}.")
    exclude = st.checkbox("Exclude source specimen from the reference set", value=True)
    st.caption(
        "Other specimens can share the same barcode. This demo is an internal comparison."
        if exclude else "The source specimen is included and can return a self-match."
    )
    identifier = f"{accession} · bases {start + 1}–{start + len(sequence)}" if partial else accession
    return Query(identifier, sequence, source.sequence_id if exclude else None)


def run_method(
    method: str, query: str, references: list[ReferenceRecord], thresholds: tuple[float, float, float]
) -> MethodRun:
    """Call the scientific backends and measure the work done on this run."""
    start = perf_counter()
    try:
        if method == "blastn":
            for program in ("blastn", "makeblastdb", "blastdbcmd"):
                find_program(program)
            with TemporaryDirectory(prefix="mushroom-blast-") as folder:
                database = build_database(references, Path(folder))
                hits = search_database({"query": query}, database)
                result = identify_from_hits(hits["query"], *thresholds)
        else:
            result = identify_species(query, references, method, config.DEFAULT_SCORING, *thresholds)
    except (BlastError, OSError) as error:
        return MethodRun(method, None, (perf_counter() - start) * 1000, str(error))
    return MethodRun(method, result, (perf_counter() - start) * 1000)


def _candidates(result: IdentificationResult | BlastIdentification) -> list[SpeciesMatch] | list[BlastHit]:
    return result.matches if isinstance(result, IdentificationResult) else result.hits


def _metrics(hit: SpeciesMatch | BlastHit) -> AlignmentResult | BlastHit:
    return hit.alignment if isinstance(hit, SpeciesMatch) else hit


def _comparison(runs: list[MethodRun]) -> None:
    rows = []
    for run in runs:
        result = run.result
        candidates = _candidates(result) if result else []
        top = _metrics(candidates[0]) if candidates else None
        rows.append({
            "Algorithm": METHOD_LABELS[run.method],
            "Status": result.status.upper() if result else "UNAVAILABLE",
            "Predicted species": result.predicted_species if result else None,
            "Identity (%)": round(top.identity_pct, 2) if top else None,
            "Query coverage (%)": round(top.query_coverage_pct, 2) if top else None,
            "Runtime (ms)": round(run.milliseconds, 1),
        })
        if run.error:
            st.warning(f"{METHOD_LABELS[run.method]} could not run. {run.error}")
    st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch")
    st.caption("Identity and coverage describe the leading hit. Live BLAST+ runtime includes database creation.")


def _alignment_text(alignment: AlignmentResult) -> str:
    rows = []
    for offset in range(0, len(alignment.aligned_query), 64):
        query = alignment.aligned_query[offset:offset + 64]
        reference = alignment.aligned_reference[offset:offset + 64]
        matches = "".join("|" if a == b else " " for a, b in zip(query, reference, strict=True))
        rows.append(f"Query      {query}\n           {matches}\nReference  {reference}")
    return "\n\n".join(rows)


def _details(run: MethodRun, accessions: dict[str, str], thresholds: tuple[float, float, float]) -> None:
    result = run.result
    if result is None:
        st.warning(f"{METHOD_LABELS[run.method]} could not run. {run.error}")
        return
    candidates = _candidates(result)
    if not candidates:
        st.info(f"UNKNOWN · No reference hit was returned. Runtime {run.milliseconds:.1f} ms.")
        return
    best = candidates[0]
    metrics = _metrics(best)
    score_label = "Rank score" if isinstance(best, SpeciesMatch) else "Bit score"
    identity, coverage, minimum_margin = thresholds
    if result.status == "identified":
        st.success(f"IDENTIFIED · {result.predicted_species}")
        st.write(f"Catalogue category **{best.category.capitalize()}** · Reference **{accessions[best.sequence_id]}**")
    elif result.status == "unknown":
        failed = []
        if metrics.identity_pct < identity:
            failed.append(f"identity {metrics.identity_pct:.2f}% < {identity:g}%")
        if metrics.query_coverage_pct < coverage:
            failed.append(f"query coverage {metrics.query_coverage_pct:.2f}% < {coverage:g}%")
        st.info(f"UNKNOWN · The leading hit failed the required threshold ({' and '.join(failed)}).")
    else:
        if isinstance(result, IdentificationResult):
            margin, unit = species_margin(result.matches), "rank-score points"
        else:
            margin, unit = bit_score_margin(result.hits), "% relative bit-score lead"
        st.warning(f"AMBIGUOUS · The species margin was {margin:.2f} {unit}. It must exceed {minimum_margin:g}.")

    values = st.columns(3)
    values[0].metric("Identity", f"{metrics.identity_pct:.2f}%")
    values[1].metric("Query coverage", f"{metrics.query_coverage_pct:.2f}%")
    values[2].metric("Reference coverage", f"{metrics.reference_coverage_pct:.2f}%")
    score = best.rank_score if isinstance(best, SpeciesMatch) else best.bit_score
    st.caption(f"{score_label} {score:.2f} · Runtime {run.milliseconds:.1f} ms")

    st.subheader("Top species candidates")
    rows = []
    for hit in candidates:
        detail = _metrics(hit)
        rows.append({
            "Species": hit.species,
            "Accession": accessions[hit.sequence_id],
            "Identity (%)": round(detail.identity_pct, 2),
            "Query coverage (%)": round(detail.query_coverage_pct, 2),
            score_label: round(hit.rank_score if isinstance(hit, SpeciesMatch) else hit.bit_score, 2),
        })
    st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch")
    with st.expander("Alignment details"):
        st.write(
            f"Query [{metrics.query_start}, {metrics.query_end}) · "
            f"Reference [{metrics.reference_start}, {metrics.reference_end})"
        )
        st.caption("Coordinates are zero-based, with exclusive ends.")
        if isinstance(metrics, AlignmentResult):
            st.write(
                f"{metrics.matches} matches · {metrics.mismatches} mismatches · "
                f"{metrics.gaps} gap columns · Alignment score {metrics.score}"
            )
            st.code(_alignment_text(metrics), language=None)
        else:
            st.write(f"E-value {metrics.evalue:g} · Bit score {metrics.bit_score:g}")
            st.caption("The local BLAST+ adapter returns best-HSP metrics and coordinates without aligned strings.")


def render() -> None:
    st.title("DNA Identification")
    st.write("Compare an ITS sequence with the active reference library.")
    st.caption("Research use only. Molecular identification and catalogue categories cannot establish whether a mushroom is safe to eat.")
    records, metadata = reference_library()
    accessions = dict(zip(metadata["sequence_id"], metadata["accession"], strict=True))

    input_area, method_area = st.columns([3, 2], gap="large")
    with input_area:
        mode = st.radio("Query source", INPUTS, horizontal=True, key="query_source")
        invalid = False
        try:
            query = _query(records, accessions, mode)
        except ValueError as error:
            st.error(str(error))
            query, invalid = None, True
        if query:
            st.caption(f"Selected query **{query.identifier}** · {len(query.sequence):,} bp")
    with method_area:
        algorithm = st.selectbox("Algorithm", METHODS, key="dna_algorithm")
        st.caption(DESCRIPTIONS[algorithm])
        st.caption(NW_PARTIAL_NOTE)
        defaults = (config.MIN_IDENTITY_PCT, config.MIN_QUERY_COVERAGE_PCT, config.MIN_MARGIN)
        st.caption(f"Full-ITS defaults · {defaults[0]:g}% identity · {defaults[1]:g}% coverage · margin {defaults[2]:g}")
        with st.expander("Advanced settings"):
            st.caption("Overrides are temporary. Margin uses NW/SW rank-score points or a relative BLAST+ bit-score lead (%).")
            thresholds = (
                st.number_input("Minimum identity (%)", 0.0, 100.0, defaults[0]),
                st.number_input("Minimum query coverage (%)", 0.0, 100.0, defaults[1]),
                st.number_input("Minimum margin", 0.0, 100.0, defaults[2]),
            )

    methods = [key for key, label in METHOD_LABELS.items() if algorithm in {label, "Compare All"}]
    key = (mode, query, algorithm, thresholds, records)
    saved = st.session_state.get("identification_run")
    if saved and saved[0] != key:
        st.session_state.pop("identification_run")
        saved = None
    if st.button("Run Identification", type="primary", key="run_identification"):
        if query:
            references = [record for record in records if record.sequence_id != query.excluded_id]
            with st.spinner("Comparing the query with reference sequences…"):
                runs = [run_method(method, query.sequence, references, thresholds) for method in methods]
            saved = (key, runs)
            st.session_state["identification_run"] = saved
        elif not invalid:
            st.error("Enter a DNA sequence, upload a FASTA file, or choose a demo example.")
    if saved:
        st.divider()
        st.header("Identification results")
        runs = saved[1]
        if len(runs) == 1:
            _details(runs[0], accessions, thresholds)
        else:
            _comparison(runs)
            available = {METHOD_LABELS[run.method]: run for run in runs if run.result is not None}
            if available:
                selected = st.selectbox("Inspect method", list(available))
                _details(available[selected], accessions, thresholds)
