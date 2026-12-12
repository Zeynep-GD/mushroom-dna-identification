"""Bounded candidate selection and separate manifests, without NCBI requests."""

from pathlib import Path

import pytest

from src.data import download_sequences as collector
from src.data import supplementary_collection as supplement


def test_targeted_selection_caps_and_excludes_aliases(monkeypatch):
    queries = []

    def search(query, count):
        queries.append(query)
        assert count == 6
        if "Geml" in query:
            return 5, ["EU000001.2", "AAAA00000000.1", "NR_11111.1", "EU000002.1", "EU000003.1"]
        return 2, ["EU000002.2", "EU000004.1"]

    monkeypatch.setattr(supplement, "search_accessions", search)
    lead = dict(study_filter="Geml[Author]", diversity_filter='"voucher"[Title]', evidence_url="https://example.org")
    rows = supplement.candidate_batch("Amanita muscaria", "full", lead, {"EU000001"}, 2)
    assert [row["accession"] for row in rows] == ["EU000002.2", "EU000004.1"]
    assert all("internal transcribed spacer 1" in query and "[Organism:noexp]" in query
               and "NOT refseq[filter]" in query for query in queries)


def test_supplement_preflight_preserves_original_manifest(tmp_path: Path, monkeypatch):
    original = tmp_path / "raw" / "manifest.csv"
    collector.write_table(original, collector.MANIFEST_FIELDS, [])
    original_content = original.read_bytes()
    species = "Amanita phalloides"
    collector.write_table(tmp_path / "species.csv", collector.SPECIES_FIELDS, [
        dict(species=species, category="poisonous", taxonomy_source_url="https://example.org",
             category_source_url="https://example.org")])
    collector.write_table(tmp_path / "p04r2_collection_queries.csv", supplement.QUERY_FIELDS, [
        dict(species=species, study_filter="Pringle[Author]", diversity_filter="voucher[Title]",
             evidence_url="https://example.org")])
    monkeypatch.setattr(supplement, "configure_entrez", lambda: None)
    monkeypatch.setattr(supplement, "search_accessions", lambda query, limit: (1, ["EU000123.1"]))
    calls = []

    def collect(item, accessions, directory, path, manifest, *, raw_path):
        assert raw_path == supplement.SUPPLEMENT_PATH
        assert path.parent == directory and path != original
        assert (directory / "selection.csv").exists()
        calls.append(accessions)
        return [], {"retrieved": 0, "cached": 0, "failed": 1}

    monkeypatch.setattr(supplement, "collect_species", collect)
    for _ in range(2):
        rows = supplement.collect_supplement(tmp_path, "full", species, 1)
        assert rows[0]["selected"] == rows[0]["failed"] == 1
        assert original.read_bytes() == original_content
    assert calls == [["EU000123.1"], ["EU000123.1"]]


def test_curated_publication_first_collection_for_replacement_species(tmp_path: Path, monkeypatch):
    collector.write_table(tmp_path / "raw" / "manifest.csv", collector.MANIFEST_FIELDS, [])
    collector.write_table(tmp_path / "species.csv", collector.SPECIES_FIELDS, [
        dict(species="Amanita muscaria", category="poisonous",
             taxonomy_source_url="https://www.ncbi.nlm.nih.gov/taxonomy/41956",
             category_source_url="https://pubmed.ncbi.nlm.nih.gov/1347320/"),
    ])
    collector.write_table(tmp_path / "p04r2_collection_queries.csv", supplement.QUERY_FIELDS, [
        dict(species="Chlorophyllum molybdites", study_filter="Ge[Author]", diversity_filter="voucher[Title]",
             evidence_url="https://pmc.ncbi.nlm.nih.gov/articles/PMC5904524/"),
    ])
    collector.write_table(tmp_path / "p04r4_chlorophyllum_candidates.csv", supplement.CURATED_CANDIDATE_FIELDS, [
        dict(accession_stem="MG741985", species="Chlorophyllum molybdites", voucher_id="HKAS 45051",
             origin="China", source_publication="Ge et al. 2018",
             source_url="https://pmc.ncbi.nlm.nih.gov/articles/PMC5904524/",
             taxonomy_evidence="4-locus", resolution_mode="accession_lookup"),
        dict(accession_stem="", species="Chlorophyllum molybdites", voucher_id="SWU-C01",
             origin="Thailand", source_publication="Parnmen et al. 2025",
             source_url="https://pmc.ncbi.nlm.nih.gov/articles/PMC11905836/",
             taxonomy_evidence="Table 1", resolution_mode="voucher_query"),
    ])
    monkeypatch.setattr(supplement, "configure_entrez", lambda: None)

    def fake_search(query, limit):
        if "MG741985[ACCN]" in query:
            assert supplement.COMPLETE_FLANK_CLAUSE in query
            return 1, ["MG741985.1"]
        if "SWU-C01" in query:
            assert supplement.COMPLETE_FLANK_CLAUSE in query
            return 1, ["PQ000101.1"]
        return 1, ["OQ000202.1"]

    monkeypatch.setattr(supplement, "search_accessions", fake_search)
    collected = []

    def fake_collect(item, accessions, directory, path, manifest, *, raw_path):
        assert item.name == "Chlorophyllum molybdites" and item.category == "poisonous"
        collected.append(accessions)
        return [], {"retrieved": len(accessions), "cached": 0, "failed": 0}

    monkeypatch.setattr(supplement, "collect_species", fake_collect)
    rows = supplement.collect_supplement(tmp_path, "full", "Chlorophyllum molybdites", 3)
    assert rows[0]["selected"] == 3 and rows[0]["retrieved"] == 3
    # Curated accession first, then Study 1 voucher query, then fallback diversity search.
    assert collected == [["MG741985.1", "PQ000101.1", "OQ000202.1"]]


def test_finalize_species_replacement_enforces_specimen_minimum(tmp_path: Path):
    catalog = tmp_path / "species.csv"
    collector.write_table(catalog, collector.SPECIES_FIELDS, [
        dict(species="Agaricus bisporus", category="edible",
             taxonomy_source_url="https://www.ncbi.nlm.nih.gov/taxonomy/5341",
             category_source_url="https://doi.org/10.3390/molecules26092463"),
        dict(species="Amanita muscaria", category="poisonous",
             taxonomy_source_url="https://www.ncbi.nlm.nih.gov/taxonomy/41956",
             category_source_url="https://pubmed.ncbi.nlm.nih.gov/1347320/"),
    ])
    with pytest.raises(collector.CollectionError, match="below the minimum 8"):
        supplement.finalize_species_replacement(tmp_path, "Amanita muscaria", "Chlorophyllum molybdites", 7)
    assert [item.name for item in collector.load_species(catalog)] == ["Agaricus bisporus", "Amanita muscaria"]

    supplement.finalize_species_replacement(tmp_path, "Amanita muscaria", "Chlorophyllum molybdites", 10)
    assert [item.name for item in collector.load_species(catalog)] == ["Agaricus bisporus", "Chlorophyllum molybdites"]


def test_cli_finalize_replacement_initializes_marker_before_validation(tmp_path: Path, monkeypatch):
    from scripts import prepare_data as cli
    from src.data import preprocessing as qc
    from src.data import preprocessing_report as report

    # Passing --marker its2 with --finalize-replacement must fail argument validation cleanly,
    # never raising UnboundLocalError.
    with pytest.raises(SystemExit) as err:
        cli.main([
            "--preprocess", "--marker", "its2", "--include-supplement",
            "--itsx-prefix", str(tmp_path / "itsx"),
            "--replace-species", "Amanita muscaria=Chlorophyllum molybdites",
            "--finalize-replacement",
        ])
    assert err.value.code == 2

    # Exercising the real CLI entry point with --marker full reaches the preprocessing workflow
    # and enforces the guarded finalization threshold cleanly.
    finalized = []
    monkeypatch.setattr(cli, "DATA_DIR", tmp_path)
    monkeypatch.setattr(cli, "NCBI_RAW_DIR", tmp_path / "raw" / "ncbi")
    monkeypatch.setattr(cli, "TABLES_DIR", tmp_path / "tables")
    monkeypatch.setattr(cli, "load_plans", lambda path: {})
    monkeypatch.setattr(qc, "active_species_catalog", lambda data, rep: {"Chlorophyllum molybdites": "poisonous"})
    monkeypatch.setattr(qc, "read_archive", lambda data, plans: [])
    monkeypatch.setattr(qc, "read_supplement", lambda data, recs: [])
    monkeypatch.setattr(qc, "audit_archive", lambda *args, **kwargs: [])
    monkeypatch.setattr(report, "write_reports", lambda *args, **kwargs: [])
    monkeypatch.setattr(report, "write_p04r3_reports", lambda *args, **kwargs: [dict(
        species="Chlorophyllum molybdites", benchmark_scope="active",
        p04r3_verified_specimens=8, p04r3_unique_accepted_haplotypes=3,
        loso_eligible_specimens=8, loso_feasible="yes",
        loho_eligible_specimens=8, loho_feasible="yes",
    )])
    monkeypatch.setattr(supplement, "finalize_species_replacement",
                        lambda data, old, new, n, min_specimens=8: finalized.append((old, new, n, min_specimens)))

    exit_code = cli.main([
        "--preprocess", "--marker", "full", "--include-supplement",
        "--itsx-prefix", str(tmp_path / "itsx"),
        "--replace-species", "Amanita muscaria=Chlorophyllum molybdites",
        "--finalize-replacement",
    ])
    assert exit_code == 0
    assert finalized == [("Amanita muscaria", "Chlorophyllum molybdites", 8, 8)]


def test_cli_publish_final_requires_full_marker():
    from scripts import prepare_data as cli

    with pytest.raises(SystemExit) as err:
        cli.main(["--publish-final", "--marker", "its2"])
    assert err.value.code == 2
