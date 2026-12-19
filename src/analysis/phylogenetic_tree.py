"""Build and inspect unrooted, specimen-level Neighbor-Joining trees."""

import numpy as np
import pandas as pd
from Bio.Phylo.BaseTree import Tree
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor


def build_nj_tree(distances: pd.DataFrame) -> Tree:
    """Convert a labeled p-distance matrix to a Biopython NJ tree."""
    ids = list(distances.index)
    if (
        len(ids) < 2 or not distances.index.is_unique
        or not distances.index.equals(distances.columns)
        or any(not isinstance(name, str) or not name for name in ids)
    ):
        raise ValueError("NJ requires matching unique specimen IDs for at least two sequences.")
    values = distances.to_numpy(dtype=float)
    if (
        not np.isfinite(values).all() or ((values < 0) | (values > 1)).any()
        or not np.array_equal(values, values.T) or np.any(values.diagonal())
    ):
        raise ValueError("NJ requires symmetric distances in [0, 1] with a zero diagonal.")
    lower = [values[i, :i + 1].tolist() for i in range(len(ids))]
    return DistanceTreeConstructor().nj(DistanceMatrix(ids, lower))


def unrooted_splits(tree: Tree, retained_ids: set[str]) -> set[frozenset[frozenset[str]]]:
    """Find nontrivial splits on retained tips, omitting zero-length internal edges."""
    splits = set()
    for clade in tree.get_nonterminals():
        if clade is tree.root or abs(clade.branch_length or 0) <= 1e-12:
            continue
        side = retained_ids & {tip.name for tip in clade.get_terminals()}
        other = retained_ids - side
        if len(side) > 1 and len(other) > 1:
            splits.add(frozenset((frozenset(side), frozenset(other))))
    return splits
