"""Exercise the three pages through the Streamlit entry point."""

import pandas as pd
from streamlit.testing.v1 import AppTest

import config
from src.data.fasta_reader import load_reference_records
from src.identification.blast_adapter import BlastError, find_program
from src.models import ReferenceRecord
from src.ui import identification


def app() -> AppTest:
    return AppTest.from_file(str(config.PROJECT_ROOT / "app.py"), default_timeout=30).run()


def test_navigation_and_saved_analysis_views():
    at = app()
    assert at.title[0].value == "DNA Identification"
    assert at.radio(key="page").options == ["DNA Identification", "Genetic Analysis", "Algorithm Comparison"]
    at.radio(key="page").set_value("Genetic Analysis").run()
    assert [tab.label for tab in at.tabs] == ["Reference Dataset", "Similarity & Distance", "Phylogenetic Tree"]
    assert {metric.label: metric.value for metric in at.metric} == {
        "Specimens": "70", "Species": "5", "Assigned haplotypes": "31", "Edible category": "34",
        "Poisonous category": "36", "Mean within-species identity": "99.56%",
        "Mean between-species identity": "69.60%", "Aligned specimens": "70",
        "Alignment columns": "802", "Tree method": "NJ",
    }
    assert any("unrooted Neighbor-Joining tree" in caption.value for caption in at.caption)
    assert len(at.dataframe[0].value) == 70
    assert "QB044644.1" not in set(at.dataframe[0].value["accession"])
    at.multiselect[0].set_value(["Agaricus bisporus"]).run()
    assert len(at.dataframe[0].value) == 12
    assert len(at.dataframe[1].value) == 15
    assert len(at.get("download_button")) == 5
    at.radio(key="page").set_value("Algorithm Comparison").run()
    assert list(at.dataframe[0].value["Accuracy (%)"]) == [100, 100, 100]
    at.selectbox(key="bench_scheme").set_value("LOHO")
    at.selectbox(key="bench_policy").set_value("Fixed baseline policy (95/80/1)")
    at.selectbox(key="bench_length").set_value(25).run()
    assert at.dataframe[0].value["Accuracy (%)"].round(2).tolist() == [0, 98.57, 100]
    assert at.dataframe[1].value["unknown"].sum() == 70
    assert at.tabs[1].label == "Independent test"
    assert set(at.tabs[1].dataframe[0].value["Policy"]) == {"Baseline", "Calibrated"}
    assert not at.exception and not at.error


def test_paste_and_select_a_record_from_a_fasta_upload():
    at = app()
    at.button(key="run_identification").click().run()
    assert "Enter a DNA sequence" in at.error[0].value
    at.text_area[0].set_value("acgtN").run()
    assert "invalid character" in at.error[0].value
    at.radio(key="query_source").set_value("Upload FASTA").run()
    upload = at.get("file_uploader")[0]
    upload.upload("empty.fasta", b"").run()
    assert "empty" in at.error[0].value
    reference = load_reference_records()[0]
    at.get("file_uploader")[0].upload("queries.fasta", f">one\nACGT\n>two\n{reference.sequence}\n".encode()).run()
    one_two = next(box for box in at.selectbox if box.label == "Query record")
    one_two.set_value("two").run()
    at.button(key="run_identification").click().run()
    assert at.success[0].value == f"IDENTIFIED · {reference.species}"
    assert at.code[0].value.startswith("Query")
    assert not at.exception


def test_full_and_partial_demo_compare_all_and_preserve_runs():
    at = app()
    at.radio(key="query_source").set_value("Demo example").run()
    assert at.checkbox[0].value is True
    at.selectbox(key="dna_algorithm").set_value("Compare All").run()
    at.button(key="run_identification").click().run()
    result = at.dataframe[0].value.copy()
    assert result["Status"].iloc[:2].tolist() == ["IDENTIFIED", "IDENTIFIED"]
    try:
        for name in ("blastn", "makeblastdb", "blastdbcmd"):
            find_program(name)
    except BlastError:
        assert result["Status"].iloc[2] == "UNAVAILABLE"
    else:
        assert result["Status"].iloc[2] == "IDENTIFIED"
    assert "MH856148.1" not in at.dataframe[1].value["Accession"].tolist()
    next(box for box in at.selectbox if box.label == "Inspect method").set_value("Smith–Waterman").run()
    pd.testing.assert_frame_equal(at.dataframe[0].value, result)

    next(box for box in at.selectbox if box.label == "Reference example").set_value("Partial ITS (50%)").run()
    assert not at.dataframe
    at.button(key="run_identification").click().run()
    partial = at.dataframe[0].value
    assert partial["Status"].iloc[:2].tolist() == ["UNKNOWN", "IDENTIFIED"]
    assert pd.isna(partial["Predicted species"].iloc[0])
    assert "49.92% < 95%" in at.info[0].value
    at.radio(key="decision_policy").set_value("Custom").run()
    assert not at.dataframe and not at.exception
    at.number_input[0].set_value(96.0).run()
    assert not at.dataframe and not at.exception


def test_ambiguous_and_unavailable_blast_are_distinct(monkeypatch):
    records = [
        ReferenceRecord("a", "Species A", "edible", "ACGTTGCA"),
        ReferenceRecord("b", "Species B", "poisonous", "ACGTTGCA"),
    ]
    metadata = pd.DataFrame({"sequence_id": ["a", "b"], "accession": ["A.1", "B.1"]})
    monkeypatch.setattr(identification, "reference_library", lambda: (records, metadata))

    def missing(_program):
        raise BlastError("BLAST+ missing for test")

    monkeypatch.setattr(identification, "find_program", missing)
    at = app()
    at.text_area[0].set_value("acgttgca")
    at.radio(key="decision_policy").set_value("Baseline")  # no minimum length
    at.selectbox(key="dna_algorithm").set_value("Compare All").run()
    at.button(key="run_identification").click().run()
    assert at.dataframe[0].value["Status"].tolist() == ["AMBIGUOUS", "AMBIGUOUS", "UNAVAILABLE"]
    assert at.dataframe[0].value["Predicted species"].isna().all()
    assert any("BLAST+ missing" in box.value for box in at.warning)
    assert any(box.value.startswith("AMBIGUOUS") for box in at.warning)
    assert not at.success and not at.exception
