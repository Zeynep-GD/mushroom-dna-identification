"""Run P10 on the active ITS reference library."""

import argparse
import json
import re
from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd
from Bio import Phylo, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from config import FIGURES_DIR, PRE_P14_ARCHIVE, PROCESSED_DATA_DIR, TABLES_DIR, TREES_DIR
from src.analysis.mafft_adapter import (
    MAFFT_OPTIONS, mafft_version, resolve_mafft, run_mafft, validate_alignment,
)
from src.analysis.msa_distance import build_msa_distance_matrices
from src.analysis.phylogenetic_tree import build_nj_tree, unrooted_splits
from src.analysis.species_comparison import specimen_pairs, summarize_species_pairs
from src.data.fasta_reader import load_reference_records
from src.models import ReferenceRecord

def archived_alignment(version: str, expected: dict[str, str]) -> tuple[str, str, float, str]:
    """Reuse the independently realigned 70-specimen sensitivity experiment."""
    archive = PRE_P14_ARCHIVE / "results"
    quality = pd.read_csv(archive / "tables/p10_alignment_quality.csv").set_index("scenario")
    scenario = "B_without_QB044644_1"
    row = quality.loc[scenario]
    if (
        row["mafft_version"] != version or json.loads(row["mafft_arguments"])[:-1] != list(MAFFT_OPTIONS)
        or row["input_count"] != len(expected)
    ):
        raise ValueError("Historical MAFFT version, arguments or library size differ.")
    stem = f"p10_{scenario}"
    fasta = (archive / "trees" / f"{stem}_aligned.fasta").read_text(encoding="ascii")
    diagnostics = (archive / "trees" / f"{stem}_mafft_diagnostics.txt").read_text(encoding="utf-8")
    return fasta, diagnostics, float(row["mafft_seconds"]), str(row["mafft_strategy"])


def write_fasta(sequences: dict[str, str], path: Path) -> None:
    records = (SeqRecord(Seq(sequence), id=name, description="") for name, sequence in sequences.items())
    SeqIO.write(records, path, "fasta")


def alignment_statistics(aligned: dict[str, str], counts: pd.DataFrame) -> dict:
    """Describe gap content, site variation, and the least comparable pair."""
    length = len(next(iter(aligned.values())))
    gaps = np.array([sequence.count("-") for sequence in aligned.values()])
    columns = list(zip(*aligned.values()))
    variable = sum(len(set(column) & set("ACGT")) > 1 for column in columns)
    invariant_ungapped = sum(len(set(column)) == 1 and column[0] in "ACGT" for column in columns)
    rows, cols = np.triu_indices(len(aligned), k=1)
    compared = counts.to_numpy()[rows, cols]
    minimum = int(compared.argmin())
    return {
        "output_count": len(aligned), "alignment_length": length,
        "gap_count": int(gaps.sum()), "gap_proportion": float(gaps.mean() / length),
        "min_specimen_gap_proportion": float(gaps.min() / length),
        "max_specimen_gap_proportion": float(gaps.max() / length),
        "ungapped_invariant_columns": invariant_ungapped, "variable_nucleotide_columns": variable,
        "min_comparable_positions": int(compared.min()),
        "median_comparable_positions": float(np.median(compared)),
        "max_comparable_positions": int(compared.max()),
        "min_comparable_proportion_of_alignment": float(compared.min() / length),
        "min_comparable_pair_id_1": counts.index[rows[minimum]],
        "min_comparable_pair_id_2": counts.index[cols[minimum]],
    }


def analyze_library(
    records: list[ReferenceRecord], input_fasta: Path, executable: Path,
    version: str, reuse_historical: bool,
) -> dict:
    from src.analysis.phylogenetic_visualization import plot_nj_tree

    stem = "p10_active"
    expected = {record.sequence_id: record.sequence for record in records}
    labels = {record.sequence_id: record.species for record in records}
    if reuse_historical:
        fasta, diagnostics, seconds, strategy = archived_alignment(version, expected)
        source = "historical_reduced_alignment"
        input_name = "reference_without_QB044644_1.fasta"
    else:
        start = perf_counter()
        result = run_mafft(input_fasta, executable)
        seconds = perf_counter() - start
        fasta = result.stdout
        diagnostics = result.stderr.replace(str(input_fasta.resolve()), input_fasta.name)
        diagnostics = diagnostics.replace(str(executable.parent), "<MAFFT installation>")
        match = re.search(r"Strategy:\s*\n\s*([^\n]+)", diagnostics)
        strategy = match.group(1).split(" (", 1)[0].strip() if match else "See diagnostics"
        source = "active_reference_fasta"
        input_name = input_fasta.name
    aligned = validate_alignment(fasta, expected)
    distances, counts = build_msa_distance_matrices(aligned)
    tree = build_nj_tree(distances)
    tree.ladderize(reverse=True)
    leaves = [tip.name for tip in tree.get_terminals()]
    if tree.rooted or sorted(leaves) != sorted(expected):
        raise RuntimeError(f"Invalid NJ tree for the active reference library.")

    write_fasta(aligned, TREES_DIR / f"{stem}_aligned.fasta")
    tree_path = TREES_DIR / f"{stem}_nj.nwk"
    Phylo.write(tree, tree_path, "newick", format_branch_length="%1.15f")
    if sorted(tip.name for tip in Phylo.read(tree_path, "newick").get_terminals()) != sorted(leaves):
        raise RuntimeError(f"Newick round trip changed specimen IDs for the active reference library.")
    distances.to_csv(TABLES_DIR / f"{stem}_p_distance.csv")
    counts.to_csv(TABLES_DIR / f"{stem}_comparable_positions.csv")
    (TREES_DIR / f"{stem}_mafft_diagnostics.txt").write_text(diagnostics, encoding="utf-8")

    species = sorted(set(labels.values()))
    pairs = specimen_pairs(distances, records)
    summary = summarize_species_pairs(pairs, species)
    splits = unrooted_splits(tree, set(expected))
    quality = alignment_statistics(aligned, counts)
    lengths = [node.branch_length or 0.0 for node in tree.find_clades() if node is not tree.root]
    quality.update(
        scenario="active", alignment_source=source, mafft_version=version, input_count=len(records),
        mafft_arguments=json.dumps([*MAFFT_OPTIONS, input_name]),
        mafft_strategy=strategy,
        mafft_seconds=round(seconds, 3), tree_leaves=len(leaves),
        negative_branches=sum(length < 0 for length in lengths),
        negative_branches_below_minus_1e_12=sum(length < -1e-12 for length in lengths),
        min_branch_length=min(lengths), max_branch_length=max(lengths),
        within_mean=pairs.loc[pairs["comparison"] == "within", "value"].mean(),
        between_mean=pairs.loc[pairs["comparison"] == "between", "value"].mean(),
    )
    for name in species:
        group = frozenset(name_id for name_id, label in labels.items() if label == name)
        complement = frozenset(expected) - group
        quality[f"split_{name.replace(' ', '_')}"] = frozenset((group, complement)) in splits

    summary.to_csv(TABLES_DIR / "p10_species_summary.csv", index=False)
    plot_nj_tree(tree, labels, "Neighbor-Joining tree — Active full-ITS library",
                 FIGURES_DIR / f"{stem}_nj", None)
    return quality


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mafft", help="MAFFT executable or Windows mafft.bat launcher")
    parser.add_argument("--reuse-historical", action="store_true",
                        help="Reuse the verified historical reduced MAFFT alignment.")
    args = parser.parse_args()
    start = perf_counter()
    try:
        executable = resolve_mafft(args.mafft)
        version = mafft_version(executable)
    except (FileNotFoundError, RuntimeError, ValueError) as error:
        parser.exit(1, f"{error}\n")

    import matplotlib

    matplotlib.use("Agg")
    matplotlib.rcParams["svg.hashsalt"] = "p10"
    records = sorted(load_reference_records(), key=lambda record: (record.species, record.sequence_id))
    for directory in (TABLES_DIR, FIGURES_DIR, TREES_DIR):
        directory.mkdir(parents=True, exist_ok=True)
    quality = analyze_library(
        records, PROCESSED_DATA_DIR / "reference.fasta", executable, version, args.reuse_historical
    )
    pd.DataFrame([quality]).to_csv(TABLES_DIR / "p10_alignment_quality.csv", index=False)
    print(f"MAFFT {version}. Source: {quality['alignment_source']}.")
    print(f"{quality['output_count']} specimens x {quality['alignment_length']} columns. "
          f"MAFFT runtime for alignment: {quality['mafft_seconds']:.2f} s.")
    print(f"Total: {perf_counter() - start:.2f} s.")


if __name__ == "__main__":
    main()
