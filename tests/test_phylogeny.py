"""P10 contract tests with one optional local MAFFT smoke test."""

import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from Bio import Phylo

from scripts.run_phylogeny import archived_alignment
from src.analysis import mafft_adapter
from src.analysis.mafft_adapter import mafft_version, resolve_mafft, run_mafft, validate_alignment
from src.analysis.msa_distance import build_msa_distance_matrices
from src.analysis.phylogenetic_tree import build_nj_tree, unrooted_splits
from src.data.fasta_reader import load_reference_records


def test_validate_alignment_preserves_gaps_ids_and_sequences():
    observed = validate_alignment(">b\nac-t\n>a\na-cg\n", {"a": "ACG", "b": "ACT"})
    assert list(observed.items()) == [("a", "A-CG"), ("b", "AC-T")]


@pytest.mark.parametrize(
    ("text", "error"),
    [
        (">a\nACGT\n", "Missing"),
        (">a\nACGT\n>a\nACGT\n", "Duplicate"),
        (">a\nACGT\n>b\nACG-\n>c\nACGT\n", "Extra"),
        (">a\nACGT\n>b\nACG-\n-\n", "one common"),
        (">a\nACGT\n>b\nA?C-\n", "Invalid aligned DNA"),
        (">a\nACGT\n>b\nATA-\n", "Ungapped aligned sequence changed"),
    ],
)
def test_validate_alignment_rejects_invalid_output(text, error):
    with pytest.raises(ValueError, match=error):
        validate_alignment(text, {"a": "ACGT", "b": "ACG"})


def test_msa_p_distance_and_comparable_positions():
    distances, counts = build_msa_distance_matrices({
        "a": "AC-GTN", "b": "ATCG-N", "copy": "AC-GTN",
    })
    assert distances.at["a", "b"] == pytest.approx(1 / 3)
    assert distances.at["a", "copy"] == 0.0
    assert counts.at["a", "copy"] == 4
    assert counts.at["a", "b"] == 3
    assert list(distances.index) == ["a", "b", "copy"]
    pd.testing.assert_frame_equal(distances, distances.T)
    pd.testing.assert_frame_equal(counts, counts.T)
    np.testing.assert_array_equal(np.diag(distances), [0, 0, 0])
    np.testing.assert_array_equal(np.diag(counts), [4, 4, 4])


def test_msa_p_distance_rejects_uncomparable_pair():
    with pytest.raises(ValueError, match="No comparable nucleotide positions for a and b"):
        build_msa_distance_matrices({"a": "AC--", "b": "--GT"})


def test_nj_tree_newick_round_trip(tmp_path):
    aligned = {"n_a.1": "AAAA", "n_copy.1": "AAAA", "n_b.1": "CCCT", "n_b2.1": "CCCC"}
    distances, _ = build_msa_distance_matrices(aligned)
    tree = build_nj_tree(distances)
    assert not tree.rooted
    path = tmp_path / "tree.nwk"
    Phylo.write(tree, path, "newick")
    reloaded = Phylo.read(path, "newick")
    assert sorted(tip.name for tip in reloaded.get_terminals()) == sorted(aligned)
    assert reloaded.distance("n_a.1", "n_copy.1") == 0
    assert unrooted_splits(reloaded, set(aligned)) == {
        frozenset((frozenset(("n_a.1", "n_copy.1")), frozenset(("n_b.1", "n_b2.1"))))
    }


def test_nj_rejects_inconsistent_labels():
    matrix = pd.DataFrame([[0, .5], [.5, 0]], index=["a", "b"], columns=["b", "a"])
    with pytest.raises(ValueError, match="matching"):
        build_nj_tree(matrix)


def test_p10_archived_alignment_matches_active_library():
    expected = {record.sequence_id: record.sequence for record in load_reference_records()}
    fasta, _, _, strategy = archived_alignment("v7.526 (2024/Apr/26)", expected)
    aligned = validate_alignment(fasta, expected)
    assert len(aligned) == 70 and "ncbi_QB044644.1" not in aligned
    assert strategy == "L-INS-i"
    assert len({len(sequence) for sequence in aligned.values()}) == 1


def test_resolve_mafft_missing(tmp_path):
    with pytest.raises(FileNotFoundError, match="launcher not found"):
        resolve_mafft(str(tmp_path / "missing-mafft.exe"))


def test_mafft_subprocess_captures_arguments_and_errors(monkeypatch, tmp_path):
    def fail(command, **kwargs):
        assert command[1:-1] == list(mafft_adapter.MAFFT_OPTIONS)
        assert Path(command[-1]) == tmp_path / "input.fa"
        assert kwargs["capture_output"] and kwargs["timeout"] == 2
        return subprocess.CompletedProcess(command, 3, "", "test diagnostic")

    monkeypatch.setattr(subprocess, "run", fail)
    with pytest.raises(RuntimeError, match="code 3.*test diagnostic"):
        run_mafft(tmp_path / "input.fa", tmp_path / "mafft.exe", timeout=2)

    def time_out(command, **kwargs):
        raise subprocess.TimeoutExpired(command, 2)

    monkeypatch.setattr(subprocess, "run", time_out)
    with pytest.raises(RuntimeError, match="timed out"):
        run_mafft(tmp_path / "input.fa", tmp_path / "mafft.exe", timeout=2)


def test_local_mafft_smoke_with_spaces_in_path(tmp_path):
    try:
        executable = resolve_mafft()
    except FileNotFoundError:
        pytest.skip("Local MAFFT is unavailable")
    assert mafft_version(executable)
    path = tmp_path / "input with spaces.fasta"
    sequences = {"a": "CCCGTAGTCTGTTGTA", "b": "CCCGTAGCTGTTGTA", "copy": "CCCGTAGTCTGTTGTA"}
    path.write_text("".join(f">{name}\n{seq}\n" for name, seq in sequences.items()))
    observed = validate_alignment(run_mafft(path, executable).stdout, sequences)
    assert len(observed) == 3
    assert observed["a"] == observed["copy"]
    assert "-" in observed["b"]
