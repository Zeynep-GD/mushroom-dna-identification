"""Decision policy and the short or conserved queries that motivated it."""

import pytest
from streamlit.testing.v1 import AppTest

from Bio import SeqIO

import config
from src.data.fasta_reader import load_reference_records
from src.identification.blast_adapter import BlastError, find_program
from src.identification.policy import Policy
from src.ui.identification import policy_for, run_method


def test_minimum_length_withholds_a_name_even_for_a_perfect_match():
    policy = Policy(95, 80, 1, 50)
    assert policy.decide(49, 100, 100, float("inf")) == "unknown"
    assert policy.decide(50, 100, 100, float("inf")) == "identified"


def test_thresholds_are_inclusive_and_the_margin_is_strict():
    policy = Policy(96.5, 80, 1.5)
    assert policy.decide(600, 96.5, 80, 1.5) == "ambiguous"
    assert policy.decide(600, 96.5, 80, 1.51) == "identified"
    assert policy.decide(600, 96.4, 80, 9) == "unknown"


@pytest.mark.parametrize("method", ["sw", "nw"])
def test_a_twelve_base_piece_of_a_reference_is_not_named(method):
    records = load_reference_records()
    query = records[0].sequence[40:52]
    baseline = run_method(method, records[0].sequence, records, policy_for("Baseline", method))
    assert baseline.result.status == "identified"
    run = run_method(method, query, records, policy_for("Calibrated", method))
    assert run.result.status == "unknown" and run.result.predicted_species is None


def test_the_application_uses_the_frozen_policy():
    for method, values in config.APPLICATION_POLICIES.items():
        assert policy_for("Calibrated", method) == Policy(*values)
    assert policy_for("Baseline", "sw") == Policy(95.0, 80.0, 1.0, 0)


def test_short_queries_show_a_warning_and_the_reason():
    at = AppTest.from_file(str(config.PROJECT_ROOT / "app.py"), default_timeout=30).run()
    at.text_area[0].set_value(load_reference_records()[0].sequence[40:80])
    at.selectbox(key="dna_algorithm").set_value("Smith–Waterman").run()
    at.button(key="run_identification").click().run()
    assert any("only 40 bp" in box.value for box in at.warning)
    assert "query length 40 bp < 50 bp" in at.info[0].value
    assert not at.exception


def test_conserved_fragment_of_an_outside_species_is_not_named_by_blast():
    """Centre 146 bp of A. muscaria OR058506.1: the baseline policy named a wrong species."""
    try:
        for program in ("blastn", "makeblastdb", "blastdbcmd"):
            find_program(program)
    except BlastError:
        pytest.skip("BLAST+ is not installed")
    record = SeqIO.read(config.NCBI_RAW_DIR / "OR058506.1.gb", "genbank")
    its = str(record.seq).upper()[40:623]
    start = (len(its) - 146) // 2
    query, records = its[start : start + 146], load_reference_records()
    assert run_method("blastn", query, records, policy_for("Baseline", "blastn")).result.status == "identified"
    assert run_method("blastn", query, records, policy_for("Calibrated", "blastn")).result.status != "identified"
