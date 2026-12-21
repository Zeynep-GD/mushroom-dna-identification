"""Display the active reference set and saved P09/P10 results."""

from pathlib import Path

import streamlit as st

import config
from src.ui.common import REFERENCE_FASTA, REFERENCE_METADATA, reference_library, saved_table


def _asset(path: Path) -> bytes:
    try:
        return path.read_bytes()
    except OSError:
        st.warning(f"Saved asset unavailable · {path.name}. Restore it from the active release.")
        return b""


def _download(label: str, path: Path, mime: str = "text/plain") -> None:
    data = _asset(path)
    if data:
        st.download_button(label, data=data, file_name=path.name, mime=mime, on_click="ignore")


def _dataset() -> None:
    _, metadata = reference_library()
    mapping = saved_table(config.TABLES_DIR / "p04_final_specimen_haplotype_map.csv")
    # The QC map includes archive records. Match only IDs published in the active FASTA.
    groups = mapping.set_index("sequence_id").loc[metadata["sequence_id"], "haplotype_group"]
    counts = metadata["category"].value_counts()
    columns = st.columns(5)
    for column, (label, value) in zip(columns, (
        ("Specimens", len(metadata)),
        ("Species", metadata["species"].nunique()),
        ("Assigned haplotypes", groups.nunique()),
        ("Edible category", counts.get("edible", 0)),
        ("Poisonous category", counts.get("poisonous", 0)),
    ), strict=True):
        column.metric(label, value)
    st.subheader("Species composition")
    composition = metadata.groupby("species", as_index=False).size().rename(
        columns={"species": "Species", "size": "Specimens"}
    )
    composition["Species"] = composition["Species"].str.replace(r"^(\w)\w+ ", r"\1. ", regex=True)
    st.bar_chart(composition, x="Species", y="Specimens", horizontal=True,
                 color="#236345", height=235, width="stretch")

    st.subheader("Reference metadata")
    filters = st.columns([2, 1])
    species = filters[0].multiselect("Filter by species", sorted(metadata["species"].unique()))
    category = filters[1].selectbox("Catalogue category", ["All", *sorted(counts.index)])
    selected = metadata
    if species:
        selected = selected[selected["species"].isin(species)]
    if category != "All":
        selected = selected[selected["category"] == category]
    st.caption(f"{len(selected)} of {len(metadata)} specimens shown")
    st.dataframe(
        selected[["accession", "species", "category", "length_bp", "source_url"]],
        hide_index=True, width="stretch",
        column_config={"accession": "Accession", "species": "Species", "category": "Catalogue category",
                       "length_bp": "ITS length (bp)",
                       "source_url": st.column_config.LinkColumn("Source", display_text="GenBank")},
    )
    fasta, metadata = st.columns(2)
    with fasta:
        _download("Download active FASTA", REFERENCE_FASTA)
    with metadata:
        _download("Download active metadata CSV", REFERENCE_METADATA, "text/csv")


def _similarity() -> None:
    summary = saved_table(config.TABLES_DIR / "p09_active_overlap.csv").iloc[0]
    within, between = st.columns(2)
    within.metric("Mean within-species identity", f"{summary['within_mean']:.2f}%")
    between.metric("Mean between-species identity", f"{summary['between_mean']:.2f}%")
    st.caption("Distance = 1 − Identity / 100. P09 uses global pairwise alignment identity, including gap columns.")
    similarity, distance = st.columns(2)
    for column, title, metric in (
        (similarity, "Similarity", "similarity"), (distance, "Genetic distance", "distance")
    ):
        with column:
            st.subheader(title)
            data = _asset(config.FIGURES_DIR / f"p09_species_{metric}.png")
            if data:
                st.image(data, width="stretch")
    st.subheader("Species-level comparisons")
    comparisons = saved_table(config.TABLES_DIR / "p09_active_similarity_species_summary.csv")
    distances = saved_table(config.TABLES_DIR / "p09_active_distance_species_summary.csv")
    keys = ["comparison", "species_1", "species_2", "pair_count"]
    combined = comparisons[keys + ["mean"]].merge(
        distances[keys + ["mean"]], on=keys, validate="one_to_one", suffixes=("_identity", "_distance")
    ).rename(columns={
        "species_1": "Species A", "species_2": "Species B", "comparison": "Comparison",
        "pair_count": "Pairs", "mean_identity": "Mean identity (%)", "mean_distance": "Mean distance",
    })
    st.dataframe(combined.round({"Mean identity (%)": 2, "Mean distance": 4}),
                 hide_index=True, width="stretch")


def _phylogeny() -> None:
    quality = saved_table(config.TABLES_DIR / "p10_alignment_quality.csv").iloc[0]
    columns = st.columns(3)
    columns[0].metric("Aligned specimens", int(quality["output_count"]))
    columns[1].metric("Alignment columns", int(quality["alignment_length"]))
    columns[2].metric("Tree method", "NJ", help="Neighbor-Joining")
    st.caption(
        f"MAFFT {quality['mafft_version']} · {quality['mafft_strategy']}. "
        "This unrooted Neighbor-Joining tree shows single-marker relationships using multiple-alignment p-distance "
        "with pairwise deletion of gaps and other non-comparable bases."
    )
    st.caption(f"Signed lengths are preserved. Dashed red segments mark {int(quality['negative_branches'])} small negative estimates.")
    newick, alignment, vector = st.columns(3)
    with newick:
        _download("Download Newick", config.TREES_DIR / "p10_active_nj.nwk")
    with alignment:
        _download("Download aligned FASTA", config.TREES_DIR / "p10_active_aligned.fasta")
    with vector:
        _download("Download tree SVG", config.FIGURES_DIR / "p10_active_nj.svg", "image/svg+xml")
    figure = _asset(config.FIGURES_DIR / "p10_active_nj.png")
    if figure:
        st.image(figure, caption="Each tip shows the species and accession. Use the full-screen button "
                 "on the image, or download the SVG, to zoom in.", width="stretch")


def render() -> None:
    st.title("Genetic Analysis")
    st.write("Explore the active ITS references and their precomputed relationships.")
    for tab, view in zip(st.tabs(["Reference Dataset", "Similarity & Distance", "Phylogenetic Tree"]),
                         (_dataset, _similarity, _phylogeny), strict=True):
        with tab:
            try:
                view()
            except (OSError, ValueError, KeyError, IndexError) as error:
                st.error(f"Saved analysis unavailable. {error}")
