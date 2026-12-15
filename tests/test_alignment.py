"""Tests for NW (P06), SW (P07) and the Biopython comparison (P08)."""

from itertools import product
from random import Random

import pytest

import config
from src.alignment.biopython_adapter import biopython_score
from src.alignment.needleman_wunsch import global_score_matrix, needleman_wunsch
from src.alignment.smith_waterman import local_score_matrix, smith_waterman
from src.data.fasta_reader import load_reference_records
from src.models import AlignmentResult, ScoringConfig


def test_nw_global_alignment_with_a_gap():
    # Align A and G and skip C: 2 - 2 + 2 = 2.
    result = needleman_wunsch("ACG", "AG", ScoringConfig())
    assert (result.aligned_query, result.aligned_reference) == ("ACG", "A-G")
    assert result.score == 2
    assert (result.matches, result.mismatches, result.gaps) == (2, 0, 1)
    assert result.identity_pct == pytest.approx(200 / 3)


def test_nw_counts_a_mismatch():
    # The middle bases differ: 2 - 1 + 2 = 3.
    result = needleman_wunsch("ACT", "AGT", ScoringConfig())
    assert (result.aligned_query, result.aligned_reference) == ("ACT", "AGT")
    assert result.score == 3
    assert (result.matches, result.mismatches, result.gaps) == (2, 1, 0)


def test_nw_traceback_prefers_diagonal_over_up():
    # Either A can match for 2 - 2 = 0. Diagonal matches the final A.
    result = needleman_wunsch("AA", "A", ScoringConfig())
    assert (result.aligned_query, result.aligned_reference) == ("AA", "-A")
    assert result.score == 0


def test_nw_traceback_prefers_up_over_left():
    # Two gaps score -4 versus -5 for a mismatch. The last move consumes A.
    result = needleman_wunsch("A", "C", ScoringConfig(mismatch=-5))
    assert (result.aligned_query, result.aligned_reference) == ("-A", "C-")
    assert result.score == -4


def test_nw_charges_each_gap_column_with_custom_scores():
    # Four matches and two consecutive gaps give 4*3 - 2*1 = 10.
    scoring = ScoringConfig(match=3, mismatch=-4, gap=-1)
    result = needleman_wunsch("AACCGG", "AAGG", scoring)
    assert (result.aligned_query, result.aligned_reference) == ("AACCGG", "AA--GG")
    assert result.score == 10
    assert result.gaps == 2


def test_sw_reports_partial_spans_and_coverages():
    # ACG is the shared run: 3*2 = 6, covering 3/8 of each sequence.
    result = smith_waterman("TTACGTAA", "GGACGCCC", ScoringConfig())
    assert (result.aligned_query, result.aligned_reference) == ("ACG", "ACG")
    assert result.score == 6
    assert (result.query_start, result.query_end) == (2, 5)
    assert (result.reference_start, result.reference_end) == (2, 5)
    assert result.query_coverage_pct == pytest.approx(37.5)
    assert result.reference_coverage_pct == pytest.approx(37.5)


def test_sw_returns_an_empty_result_when_no_alignment_scores_above_zero():
    # Every possible column costs at least one point, so the best score is 0.
    result = smith_waterman("AAA", "CG", ScoringConfig())
    assert result == AlignmentResult(
        algorithm="sw", score=0, aligned_query="", aligned_reference="",
        query_start=0, query_end=0, reference_start=0, reference_end=0,
        matches=0, mismatches=0, gaps=0,
        identity_pct=0, query_coverage_pct=0, reference_coverage_pct=0,
    )


@pytest.mark.parametrize("query,reference,reference_start", [("AC", "CA", 1), ("A", "AA", 0)])
def test_sw_uses_the_first_maximum_in_row_major_order(query, reference, reference_start):
    # A alone scores 2 in the earliest query row and earliest tied column.
    result = smith_waterman(query, reference, ScoringConfig())
    assert (result.aligned_query, result.aligned_reference) == ("A", "A")
    assert result.score == 2
    assert (result.query_start, result.query_end) == (0, 1)
    assert (result.reference_start, result.reference_end) == (reference_start, reference_start + 1)


def test_sw_traceback_prefers_diagonal_over_up():
    # Either C can match for 3*2 + 0 = 6. Diagonal matches the second C.
    result = smith_waterman("ACCG", "ACG", ScoringConfig(gap=0))
    assert (result.aligned_query, result.aligned_reference) == ("ACCG", "A-CG")
    assert result.score == 6


def test_sw_can_keep_an_internal_gap():
    # Joining the two matching runs gives 2*2 - 2 + 2*2 = 6.
    result = smith_waterman("AACGG", "AAGG", ScoringConfig())
    assert (result.aligned_query, result.aligned_reference) == ("AACGG", "AA-GG")
    assert result.score == 6


@pytest.mark.parametrize("invalid", ["", "Ac", "AN", "AU", "AC "])
def test_both_algorithms_reject_invalid_bases_in_either_sequence(invalid):
    for align in (needleman_wunsch, smith_waterman):
        with pytest.raises(ValueError):
            align(invalid, "AC", ScoringConfig())
        with pytest.raises(ValueError):
            align("AC", invalid, ScoringConfig())


def assert_alignment_consistent(result, algorithm, query, reference, scoring):
    assert isinstance(result, AlignmentResult)
    assert result.algorithm == algorithm
    assert 0 <= result.query_start <= result.query_end <= len(query)
    assert 0 <= result.reference_start <= result.reference_end <= len(reference)
    if algorithm == "nw":
        assert (result.query_start, result.query_end) == (0, len(query))
        assert (result.reference_start, result.reference_end) == (0, len(reference))

    aligned_query, aligned_reference = result.aligned_query, result.aligned_reference
    assert len(aligned_query) == len(aligned_reference)
    assert aligned_query.replace("-", "") == query[result.query_start:result.query_end]
    assert aligned_reference.replace("-", "") == reference[result.reference_start:result.reference_end]

    columns = list(zip(aligned_query, aligned_reference))
    assert ("-", "-") not in columns
    gaps = sum("-" in column for column in columns)
    matches = sum(q == r for q, r in columns)
    mismatches = len(columns) - gaps - matches
    assert (result.matches, result.mismatches, result.gaps) == (matches, mismatches, gaps)
    assert result.score == matches * scoring.match + mismatches * scoring.mismatch + gaps * scoring.gap
    expected_identity = 100 * matches / len(columns) if columns else 0
    assert result.identity_pct == pytest.approx(expected_identity)
    assert result.query_coverage_pct == pytest.approx(
        100 * (result.query_end - result.query_start) / len(query)
    )
    assert result.reference_coverage_pct == pytest.approx(
        100 * (result.reference_end - result.reference_start) / len(reference)
    )


def test_seeded_random_alignments_are_internally_consistent():
    random = Random(2026)
    scoring_options = (ScoringConfig(), ScoringConfig(match=3, mismatch=-4, gap=-1))
    for i in range(100):
        query = "".join(random.choices("ACGT", k=random.randint(1, 8)))
        reference = "".join(random.choices("ACGT", k=random.randint(1, 8)))
        scoring = scoring_options[i % len(scoring_options)]
        global_result = needleman_wunsch(query, reference, scoring)
        local_result = smith_waterman(query, reference, scoring)
        assert_alignment_consistent(global_result, "nw", query, reference, scoring)
        assert_alignment_consistent(local_result, "sw", query, reference, scoring)
        assert local_result.score >= max(0, global_result.score), (query, reference, scoring)


def brute_force_global_score(query, reference, scoring):
    # Try every possible first column and recurse on the remaining bases.
    if not query:
        return len(reference) * scoring.gap
    if not reference:
        return len(query) * scoring.gap
    pair_score = scoring.match if query[0] == reference[0] else scoring.mismatch
    return max(
        pair_score + brute_force_global_score(query[1:], reference[1:], scoring),
        scoring.gap + brute_force_global_score(query[1:], reference, scoring),
        scoring.gap + brute_force_global_score(query, reference[1:], scoring),
    )


def nonempty_substrings(sequence):
    for start in range(len(sequence)):
        for end in range(start + 1, len(sequence) + 1):
            yield sequence[start:end]


def test_optimal_scores_match_brute_force_on_short_sequences():
    sequences = ["".join(bases) for length in range(1, 4) for bases in product("AC", repeat=length)]
    for scoring in (ScoringConfig(), ScoringConfig(match=3, mismatch=-5, gap=-1)):
        for query, reference in product(sequences, repeat=2):
            case = (query, reference, scoring)
            expected_global = brute_force_global_score(*case)
            # A local alignment is global on some pair of substrings, or empty.
            expected_local = max(0, max(
                brute_force_global_score(q, r, scoring)
                for q, r in product(nonempty_substrings(query), nonempty_substrings(reference))
            ))
            assert needleman_wunsch(*case).score == expected_global, case
            assert smith_waterman(*case).score == expected_local, case


def textbook_matrix(query, reference, scoring, local):
    """Fill the score matrix with the three-way rule, one cell at a time."""
    scores = [[0] * (len(reference) + 1) for _ in range(len(query) + 1)]
    if not local:
        scores[0] = [scoring.gap * j for j in range(len(reference) + 1)]
        for i in range(len(query) + 1):
            scores[i][0] = scoring.gap * i
    for i in range(1, len(query) + 1):
        for j in range(1, len(reference) + 1):
            same = query[i - 1] == reference[j - 1]
            best = max(
                scores[i - 1][j - 1] + (scoring.match if same else scoring.mismatch),
                scores[i - 1][j] + scoring.gap,
                scores[i][j - 1] + scoring.gap,
            )
            scores[i][j] = max(0, best) if local else best
    return scores


def test_matrices_match_a_hand_filled_example():
    assert global_score_matrix("AG", "ACG", ScoringConfig()).tolist() == [
        [0, -2, -4, -6],
        [-2, 2, 0, -2],
        [-4, 0, 1, 2],
    ]
    assert local_score_matrix("AG", "ACG", ScoringConfig()).tolist() == [
        [0, 0, 0, 0],
        [0, 2, 0, 0],
        [0, 0, 1, 2],
    ]


def test_row_wise_matrices_equal_the_cell_by_cell_version():
    random = Random(config.RANDOM_SEED)
    for scoring in (ScoringConfig(), ScoringConfig(match=1, mismatch=-3, gap=-1)):
        for _ in range(20):
            query = "".join(random.choices("ACGT", k=random.randint(1, 40)))
            reference = "".join(random.choices("ACGT", k=random.randint(1, 40)))
            assert global_score_matrix(query, reference, scoring).tolist() == textbook_matrix(
                query, reference, scoring, local=False
            )
            assert local_score_matrix(query, reference, scoring).tolist() == textbook_matrix(
                query, reference, scoring, local=True
            )


@pytest.mark.parametrize("algorithm,align", [("nw", needleman_wunsch), ("sw", smith_waterman)])
def test_scores_equal_biopython_on_real_its_sequences(algorithm, align):
    first_per_species = {}
    for record in load_reference_records():
        first_per_species.setdefault(record.species, record.sequence)
    sequences = list(first_per_species.values())
    for query in sequences:
        for reference in (sequences[0], sequences[0][200:400]):
            result = align(query, reference, config.DEFAULT_SCORING)
            assert_alignment_consistent(result, algorithm, query, reference, config.DEFAULT_SCORING)
            assert result.score == biopython_score(
                query, reference, config.DEFAULT_SCORING, algorithm
            )


def test_unusable_settings_are_rejected():
    for scoring in (ScoringConfig(match=0), ScoringConfig(gap=1)):
        with pytest.raises(ValueError):
            needleman_wunsch("A", "A", scoring)
    with pytest.raises(ValueError):
        biopython_score("A", "A", ScoringConfig(), "blast")
