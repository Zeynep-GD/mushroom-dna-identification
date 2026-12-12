"""Bounded candidate selection and separate manifests, without NCBI requests."""

from pathlib import Path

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
