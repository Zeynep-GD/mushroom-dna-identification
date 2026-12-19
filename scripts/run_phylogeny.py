"""Run both P10 scenarios with independent MAFFT alignments and NJ trees."""

import argparse
import json
import re
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
import pandas as pd
from Bio import Phylo, SeqIO
from Bio.Phylo.BaseTree import Tree
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from config import FIGURES_DIR, PROCESSED_DATA_DIR, TABLES_DIR, TREES_DIR
from src.analysis.mafft_adapter import (
    MAFFT_OPTIONS, mafft_version, resolve_mafft, run_mafft, validate_alignment,
)
from src.analysis.msa_distance import build_msa_distance_matrices
from src.analysis.phylogenetic_tree import build_nj_tree, unrooted_splits
from src.analysis.species_comparison import (
    SPECIES_PAIR, resolve_accession_id, specimen_pairs, summarize_species_pairs,
)
from src.data.fasta_reader import load_reference_metadata, load_reference_records
from src.models import ReferenceRecord

SUSPECT_ACCESSION = "QB044644.1"
FULL = "A_full"
WITHOUT = "B_without_QB044644_1"


def exclude_accession(
    records: list[ReferenceRecord], metadata: list[dict[str, str]], accession: str
) -> tuple[list[ReferenceRecord], str]:
    sequence_id = resolve_accession_id(metadata, accession)
    retained = [record for record in records if record.sequence_id != sequence_id]
    if len(retained) != len(records) - 1:
        raise ValueError(f"Expected one reference specimen for {accession}.")
    return retained, sequence_id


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


def analyze_scenario(
    scenario: str, records: list[ReferenceRecord], input_fasta: Path,
    executable: Path, version: str, flagged_id: str,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, Tree, dict]:
    from src.analysis.phylogenetic_visualization import plot_nj_tree

    stem = f"p10_{scenario}"
    expected = {record.sequence_id: record.sequence for record in records}
    labels = {record.sequence_id: record.species for record in records}
    start = perf_counter()
    result = run_mafft(input_fasta, executable)
    seconds = perf_counter() - start
    aligned = validate_alignment(result.stdout, expected)
    distances, counts = build_msa_distance_matrices(aligned)
    tree = build_nj_tree(distances)
    tree.ladderize(reverse=True)
    leaves = [tip.name for tip in tree.get_terminals()]
    if tree.rooted or sorted(leaves) != sorted(expected):
        raise RuntimeError(f"Invalid NJ tree for {scenario}.")

    write_fasta(aligned, TREES_DIR / f"{stem}_aligned.fasta")
    tree_path = TREES_DIR / f"{stem}_nj.nwk"
    Phylo.write(tree, tree_path, "newick", format_branch_length="%1.15f")
    if sorted(tip.name for tip in Phylo.read(tree_path, "newick").get_terminals()) != sorted(leaves):
        raise RuntimeError(f"Newick round trip changed specimen IDs for {scenario}.")
    distances.to_csv(TABLES_DIR / f"{stem}_p_distance.csv")
    counts.to_csv(TABLES_DIR / f"{stem}_comparable_positions.csv")
    # Keep tool diagnostics without absolute paths to the machine or temporary directory.
    diagnostics = result.stderr.replace(str(input_fasta.resolve()), input_fasta.name)
    diagnostics = diagnostics.replace(str(executable.parent), "<MAFFT installation>")
    (TREES_DIR / f"{stem}_mafft_diagnostics.txt").write_text(diagnostics, encoding="utf-8")

    species = sorted(set(labels.values()))
    pairs = specimen_pairs(distances, records)
    summary = summarize_species_pairs(pairs, species)
    splits = unrooted_splits(tree, set(expected))
    quality = alignment_statistics(aligned, counts)
    strategy = re.search(r"Strategy:\s*\n\s*([^\n]+)", diagnostics)
    lengths = [node.branch_length or 0.0 for node in tree.find_clades() if node is not tree.root]
    quality.update(
        scenario=scenario, mafft_version=version, input_count=len(records),
        mafft_arguments=json.dumps([*MAFFT_OPTIONS, input_fasta.name]),
        mafft_strategy=strategy.group(1).split(" (", 1)[0].strip() if strategy else "See diagnostics",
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

    title = ("A | Full ITS library" if scenario == FULL else
             "B | Full ITS library without QB044644.1")
    plot_nj_tree(tree, labels, f"Neighbor-Joining tree — {title}",
                 FIGURES_DIR / f"{stem}_nj", flagged_id)
    return distances, counts, summary, tree, quality


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mafft", help="MAFFT executable or Windows mafft.bat launcher")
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
    retained, flagged_id = exclude_accession(records, load_reference_metadata(), SUSPECT_ACCESSION)
    for directory in (TABLES_DIR, FIGURES_DIR, TREES_DIR):
        directory.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="p10-mafft-") as temporary:
        reduced_fasta = Path(temporary) / "reference_without_QB044644_1.fasta"
        # Use source FASTA order for both alignments, and species/ID order for the outputs.
        retained_ids = {record.sequence_id for record in retained}
        full_path = PROCESSED_DATA_DIR / "reference.fasta"
        write_fasta({
            item.id: str(item.seq) for item in SeqIO.parse(full_path, "fasta")
            if item.id in retained_ids
        }, reduced_fasta)
        full = analyze_scenario(FULL, records, full_path, executable, version, flagged_id)
        reduced = analyze_scenario(WITHOUT, retained, reduced_fasta, executable, version, flagged_id)
    full_distance, full_counts, a, full_tree, a_quality = full
    reduced_distance, reduced_counts, b, reduced_tree, b_quality = reduced
    pd.DataFrame([a_quality, b_quality]).to_csv(TABLES_DIR / "p10_alignment_quality.csv", index=False)
    pd.concat([a.assign(scenario=FULL), b.assign(scenario=WITHOUT)], ignore_index=True).to_csv(
        TABLES_DIR / "p10_species_summary.csv", index=False
    )
    comparison = a.set_index(SPECIES_PAIR).add_prefix("full_").join(
        b.set_index(SPECIES_PAIR).add_prefix("without_")
    )
    comparison["mean_change_without_minus_full"] = comparison["without_mean"] - comparison["full_mean"]
    comparison.to_csv(TABLES_DIR / "p10_sensitivity_species_comparison.csv")
    ids = reduced_distance.index
    rows, cols = np.triu_indices(len(ids), k=1)
    difference = (reduced_distance - full_distance.loc[ids, ids]).to_numpy()[rows, cols]
    counts_difference = (reduced_counts - full_counts.loc[ids, ids]).to_numpy()[rows, cols]
    a_splits = unrooted_splits(full_tree, set(ids))
    b_splits = unrooted_splits(reduced_tree, set(ids))
    pd.DataFrame([{
        "retained_pairs": len(difference),
        "pairs_with_changed_p_distance": int(np.count_nonzero(np.abs(difference) > 1e-12)),
        "max_absolute_p_distance_change": float(np.abs(difference).max()),
        "pairs_with_changed_comparable_count": int(np.count_nonzero(counts_difference)),
        "max_absolute_comparable_count_change": int(np.abs(counts_difference).max()),
        "full_projected_nonzero_splits": len(a_splits),
        "reduced_nonzero_splits": len(b_splits),
        "shared_nonzero_splits": len(a_splits & b_splits),
    }]).to_csv(TABLES_DIR / "p10_sensitivity_retained_pairs.csv", index=False)
    relationships = pd.DataFrame({
        "p_distance": full_distance.loc[flagged_id],
        "comparable_positions": full_counts.loc[flagged_id],
    }).drop(index=flagged_id)
    relationships["species"] = relationships.index.map({r.sequence_id: r.species for r in records})
    relationships.sort_values(["p_distance", "sequence_id"]).to_csv(
        TABLES_DIR / "p10_QB044644_1_relationships.csv"
    )
    print(f"MAFFT {version}")
    for quality in (a_quality, b_quality):
        print(f"{quality['scenario']}: {quality['output_count']} specimens × "
              f"{quality['alignment_length']} columns, {quality['mafft_seconds']:.2f} s MAFFT.")
    print(f"Total: {perf_counter() - start:.2f} s.")


if __name__ == "__main__":
    main()
