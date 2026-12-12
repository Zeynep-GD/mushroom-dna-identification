"""Offline collection checks using synthetic GenBank records and mock responses."""

import csv
import io
import json
from datetime import datetime, timedelta, timezone
from email.utils import format_datetime
from urllib.error import HTTPError

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord
import pytest

from src.data import download_sequences as collection
from scripts import prepare_data

SPECIES = collection.Species("Agaricus bisporus", "edible")
FULL_TITLE = ("Agaricus bisporus small subunit ribosomal RNA, partial sequence; "
              "internal transcribed spacer 1, 5.8S rRNA and internal transcribed spacer 2, complete sequence; "
              "and large subunit ribosomal RNA, partial sequence")


@pytest.fixture(autouse=True)
def request_clock(monkeypatch):
    elapsed = 0.0
    sleeps = []

    def sleep(seconds):
        nonlocal elapsed
        sleeps.append(seconds)
        elapsed += seconds

    monkeypatch.setattr(collection, "_next_request_at", 0.0)
    monkeypatch.setattr(collection, "monotonic", lambda: elapsed)
    monkeypatch.setattr(collection, "sleep", sleep)
    return sleeps


def synthetic_genbank(accession="TEST000001.1", sequence="TAACCGGTAT", *,
                      precise=True, title=FULL_TITLE, reported=SPECIES.name, voucher="TEST:1"):
    record = SeqRecord(Seq(sequence), id=accession, name="Synthetic", description=title)
    record.annotations.update(molecule_type="DNA", organism=reported)
    source = {"specimen_voucher": [voucher]} if voucher else {}
    record.features.append(SeqFeature(SimpleLocation(0, len(sequence)), type="source", qualifiers=source))
    if precise:
        for start, end, product in [(1, 3, "internal transcribed spacer 1"), (3, 5, "5.8S ribosomal RNA"),
                                    (5, 9, "internal transcribed spacer 2")]:
            record.features.append(SeqFeature(SimpleLocation(start, end, strand=1), type="misc_RNA",
                                              qualifiers={"product": [product]}))
    else:
        record.features.append(SeqFeature(SimpleLocation(0, len(sequence)), type="misc_RNA",
                                          qualifiers={"note": ["contains ITS1, 5.8S rRNA, ITS2"]}))
    handle = io.StringIO()
    SeqIO.write(record, handle, "genbank")
    return handle.getvalue()


def test_species_catalog(tmp_path):
    catalog = tmp_path / "species.csv"
    head = ",".join(collection.SPECIES_FIELDS)
    row = "Agaricus bisporus,edible,https://example.test/taxonomy,https://example.test/category"
    catalog.write_text(f"{head}\n{row}\n", encoding="utf-8")
    assert collection.load_species(catalog) == [SPECIES]
    catalog.write_text(f"{head}\n{row}\n{row}\n", encoding="utf-8")
    with pytest.raises(collection.CollectionError, match="repeated"):
        collection.load_species(catalog)
    catalog.write_text("category,species\n", encoding="utf-8")
    with pytest.raises(collection.CollectionError, match="header"):
        collection.load_species(catalog)


def test_queries_and_search_pagination(monkeypatch):
    calls = []

    def search(**params):
        calls.append(params)
        offset = params["retstart"]
        ids = [f"TEST{i + 1:06d}.1" for i in range(offset, offset + params["retmax"])]
        return io.StringIO(json.dumps({"esearchresult": {"count": "40", "idlist": ids}}))

    monkeypatch.setattr(collection.Entrez, "esearch", search)
    queries = collection.search_queries(SPECIES.name, extended=True)
    assert '"Agaricus bisporus"[Organism:noexp]' in queries["primary"]
    assert "ITS2[Title]" in queries["both_spacer"] and "rDNA[Title]" in queries["expanded"]
    count, accessions = collection.search_accessions(queries["primary"], 31)
    assert (count, len(accessions)) == (40, 31)
    assert [params["retstart"] for params in calls] == [0, 25]
    assert all(params["idtype"] == "acc" for params in calls)


def test_credentials_are_required(monkeypatch):
    monkeypatch.delenv("NCBI_EMAIL", raising=False)
    with pytest.raises(collection.CollectionError, match="Set NCBI_EMAIL"):
        collection.configure_entrez()


def test_metadata_and_missing_qualifiers():
    raw = synthetic_genbank(voucher="")
    row = collection.inspect_record(collection.parse_record(raw), raw, SPECIES, "2026-12-12")
    assert row["accession"] == "TEST000001.1" and row["sequence_id"] == "ncbi_TEST000001.1"
    assert row["region"] == "likely_complete" and row["its_interval"] == "2..9"
    assert row["its_group_basis"] == "annotated_interval" and row["its_sha256"]
    assert row["voucher_id"] == row["isolate_id"] == ""
    assert row["preliminary_status"] == "manual_review"


def test_partial_its_and_taxonomic_conflict():
    title = "Agaricus bisporus internal transcribed spacer 1, partial sequence; 5.8S rRNA and ITS2, complete sequence"
    raw = synthetic_genbank(title=title, reported="Agaricus campestris")
    row = collection.inspect_record(collection.parse_record(raw), raw, SPECIES, "2026-12-12")
    assert row["region"] == "partial" and not row["its_sha256"]
    assert row["preliminary_status"] == "manual_review" and "differs" in row["notes"]


def test_invalid_search_does_not_echo_request_url(monkeypatch):
    def fail(**kwargs):
        raise HTTPError("https://example.test/?email=test-secret", 429, "rate limited", {}, None)

    monkeypatch.setattr(collection.Entrez, "esearch", fail)
    with pytest.raises(collection.CollectionError, match=r"^NCBI search failed \(HTTP 429\)\.$"):
        collection.search_accessions(collection.search_queries(SPECIES.name)["primary"], 5)


def test_rate_limit_backoff_and_request_spacing(monkeypatch, request_clock):
    responses = iter(({"Retry-After": "3"}, {}, None, None))

    def fetch(**params):
        headers = next(responses)
        if headers is not None:
            raise HTTPError("https://example.test", 429, "rate limited", headers, None)
        return io.StringIO(synthetic_genbank())

    monkeypatch.setattr(collection.Entrez, "efetch", fetch)
    assert collection.fetch_records(["TEST000001.1"])
    assert collection.fetch_records(["TEST000001.1"])
    assert request_clock == [3, 4, 0.5]
    retry_date = format_datetime(datetime.now(timezone.utc) + timedelta(seconds=30), usegmt=True)
    assert 28 <= collection.retry_after_seconds(retry_date) <= 30
    assert collection.retry_after_seconds("invalid date") == 0


@pytest.mark.parametrize("status, attempts", [(429, 4), (503, 4), (404, 1)])
def test_fetch_retries_are_bounded(monkeypatch, request_clock, status, attempts):
    calls = []

    def fail(**params):
        calls.append(params["id"])
        raise HTTPError("https://example.test", status, "error", {}, None)

    monkeypatch.setattr(collection.Entrez, "efetch", fail)
    with pytest.raises(collection.CollectionError, match=f"HTTP {status}"):
        collection.fetch_records(["TEST000001.1"])
    assert len(calls) == attempts
    assert request_clock == ([2, 4, 8] if attempts == 4 else [])
    if status == 429:
        monkeypatch.setattr(collection.Entrez, "efetch", lambda **params: io.StringIO(synthetic_genbank()))
        assert collection.fetch_records(["TEST000001.1"])
        assert request_clock[-1] == 16


def test_fetch_preserves_text_and_ignores_invalid_or_wrong_version(monkeypatch):
    original = synthetic_genbank()
    other_version = synthetic_genbank("TEST000002.2")
    monkeypatch.setattr(collection.Entrez, "efetch", lambda **kwargs: io.StringIO(
        original + other_version + "incomplete response"))
    valid = collection.fetch_records(["TEST000001.1", "TEST000002.1"])
    assert list(valid) == ["TEST000001.1"]
    assert valid["TEST000001.1"][0] == original
    with pytest.raises(collection.CollectionError, match="terminator"):
        collection.parse_record(original.replace("//", ""))


def test_collection_resume_and_annotated_its_group(tmp_path, monkeypatch):
    anchor = synthetic_genbank()
    aggregate = synthetic_genbank("TEST000002.1", "TTTAACCGGTACCC", precise=False, voucher="TEST:2")
    # One valid result survives an interrupted batch response. Resume asks for the missing version only.
    payloads = iter((anchor, aggregate))
    requested = []

    def fetch(**params):
        requested.append(params["id"])
        return io.StringIO(next(payloads))

    monkeypatch.setattr(collection.Entrez, "efetch", fetch)
    manifest_path = tmp_path / "manifest.csv"
    accessions = ["TEST000001.1", "TEST000002.1"]
    _, first = collection.collect_species(SPECIES, accessions, tmp_path, manifest_path, {})
    assert first == {"retrieved": 1, "failed": 1}
    records, counts = collection.collect_species(
        SPECIES, accessions, tmp_path, manifest_path, collection.load_manifest(manifest_path))
    assert counts == {"retrieved": 1, "cached": 1}
    assert requested == ["TEST000001.1,TEST000002.1", "TEST000002.1"]
    assert (tmp_path / "TEST000001.1.gb").read_bytes() == anchor.encode()
    assert records[0]["its_sha256"] == records[1]["its_sha256"]
    assert records[1]["its_group_basis"] == "exact_anchor_match"
    assert collection.group_counts(records)["repeated_provisional_its_groups"] == 1


def test_master_filter_preserves_individual_project_members(tmp_path, monkeypatch):
    master = "KJME00000000.1"
    member = "KJME01000001.1"
    other_master = "ABCDEF000000000.1"
    monkeypatch.setattr(collection, "priority_accessions", lambda *args: [])
    monkeypatch.setattr(collection, "search_accessions", lambda *args: (3, [master, other_master, member]))
    plan = collection.make_selection(SPECIES, 1, tmp_path / "evidence.csv", False)
    assert plan["accessions"] == [member]
    assert set(plan["exclusions"]) == {master, other_master}


def test_saved_master_replacement_keeps_history_and_reuses_valid_file(tmp_path, monkeypatch):
    master = "KJME00000000.1"
    valid, missing, replacement = "TEST000001.1", "TEST000002.1", "TEST000003.1"
    manifest = tmp_path / "manifest.csv"
    (tmp_path / f"{valid}.gb").write_bytes(synthetic_genbank().encode())
    plan = {"accessions": [valid, master, missing], "exclusions": collection.candidate_exclusions([master])}
    monkeypatch.setattr(collection, "search_accessions", lambda *args: (3, [master, valid, replacement]))
    collection.add_replacements(plan, SPECIES, 3, {valid}, 1)
    assert plan["accessions"] == [valid, master, missing]
    assert plan["replacements"] == [replacement]
    monkeypatch.setattr(collection, "search_accessions", lambda *args: pytest.fail("Replacements already saved"))
    collection.add_replacements(plan, SPECIES, 3, {valid}, 1)

    def fetch(**params):
        assert params["id"] == f"{missing},{replacement}"
        return io.StringIO(synthetic_genbank(missing) + synthetic_genbank(replacement))

    monkeypatch.setattr(collection.Entrez, "efetch", fetch)
    records, counts = collection.collect_species(SPECIES, [*plan["accessions"], replacement], tmp_path, manifest, {})
    assert counts == {"excluded": 1, "cached": 1, "retrieved": 2}
    assert collection.group_counts(records)["repeated_specimen_label_groups"] == 1
    assert all("Primary specimen label is repeated" in row["notes"] for row in records)


def test_manifest_rejects_duplicate_ids_and_preserves_corrupt_cache(tmp_path, monkeypatch):
    raw = synthetic_genbank()
    accession = "TEST000001.1"
    manifest_path = tmp_path / "manifest.csv"
    row = collection.inspect_record(collection.parse_record(raw), raw, SPECIES, "2026-12-12")
    collection.write_table(manifest_path, collection.MANIFEST_FIELDS, [row, row])
    with pytest.raises(collection.CollectionError, match="repeated accession"):
        collection.load_manifest(manifest_path)
    collection.write_table(manifest_path, collection.MANIFEST_FIELDS, [row])
    cache = tmp_path / f"{accession}.gb"
    cache.write_text("preserve corrupt evidence", encoding="utf-8")
    monkeypatch.setattr(collection.Entrez, "efetch", lambda **kwargs: pytest.fail("Unexpected fetch"))
    rows, counts = collection.collect_species(
        SPECIES, [accession], tmp_path, manifest_path, collection.load_manifest(manifest_path))
    assert counts == {"failed": 1} and not rows
    assert cache.read_text(encoding="utf-8") == "preserve corrupt evidence"
    with manifest_path.open(encoding="utf-8", newline="") as handle:
        assert list(csv.DictReader(handle)) == [row]


@pytest.mark.parametrize("locked_attempts", [1, 3])
def test_atomic_write_handles_windows_replace_denial(tmp_path, monkeypatch, request_clock, locked_attempts):
    target = tmp_path / "manifest.csv"
    target.write_text("original", encoding="utf-8")
    replace = type(target).replace
    attempts = 0

    def temporarily_locked(source, destination):
        nonlocal attempts
        attempts += 1
        if attempts <= locked_attempts:
            assert destination.read_text(encoding="utf-8") == "original"
            error = PermissionError("Windows refused the replace")
            error.winerror = 5
            raise error
        return replace(source, destination)

    monkeypatch.setattr(type(target), "replace", temporarily_locked)
    if locked_attempts == 3:
        with pytest.raises(PermissionError):
            collection.atomic_write(target, "updated")
        assert target.read_text(encoding="utf-8") == "original"
        assert request_clock == [0.2, 0.5]
    else:
        collection.atomic_write(target, "updated")
        assert target.read_text(encoding="utf-8") == "updated"
        assert request_clock == [0.2]
    assert list(tmp_path.iterdir()) == [target]


def test_unite_cross_reference_marks_conflict_without_adding_records():
    raw = synthetic_genbank()
    row = collection.inspect_record(collection.parse_record(raw), raw, SPECIES, "2026-12-12")
    records = [row]
    link = dict(species=SPECIES.name, linked_accession="TEST000001", unite_version="10.2",
                species_hypothesis="synthetic-test-hypothesis", gap_pct="1.0",
                sh_taxon_label="Agaricus campestris")
    collection.annotate_unite(records, [link])
    collection.annotate_unite(records, [link])
    assert len(records) == 1 and row["preliminary_status"] == "manual_review"
    assert row["notes"].count("synthetic-test-hypothesis") == 1


def test_pilot_entry_point_resumes_saved_selection(tmp_path, monkeypatch):
    data = tmp_path / "data"
    raw = data / "raw"
    tables = tmp_path / "results" / "tables"
    monkeypatch.setattr(prepare_data, "DATA_DIR", data)
    monkeypatch.setattr(prepare_data, "RAW_DATA_DIR", raw)
    monkeypatch.setattr(prepare_data, "NCBI_RAW_DIR", raw / "ncbi")
    monkeypatch.setattr(prepare_data, "UNITE_RAW_DIR", raw / "unite")
    monkeypatch.setattr(prepare_data, "TABLES_DIR", tables)
    monkeypatch.setattr(prepare_data, "configure_entrez", lambda: None)
    collection.write_table(data / "species.csv", collection.SPECIES_FIELDS, [
        dict(species=SPECIES.name, category=SPECIES.category, taxonomy_source_url="https://example.test/taxon",
             category_source_url="https://example.test/label"),
    ])
    tables.mkdir(parents=True)
    (tables / "inspected_accessions.csv").write_text(
        "species,accession_version,preliminary_assessment,reason\n", encoding="utf-8")
    accession = "TEST000001.1"
    monkeypatch.setattr(collection.Entrez, "esearch", lambda **params: io.StringIO(
        json.dumps({"esearchresult": {"count": "1", "idlist": [accession]}})))
    monkeypatch.setattr(collection.Entrez, "efetch", lambda **params: io.StringIO(synthetic_genbank()))
    argv = ["--pilot", "--max-per-species", "1"]
    assert prepare_data.main(argv) == 0
    assert list(collection.load_manifest(raw / "manifest.csv")) == [accession]
    monkeypatch.setattr(collection.Entrez, "esearch", lambda **params: pytest.fail("Resume repeated the search"))
    monkeypatch.setattr(collection.Entrez, "efetch", lambda **params: pytest.fail("Resume fetched cached evidence"))
    assert prepare_data.main([*argv, "--resume"]) == 0
    row, = collection.read_table(tables / "data_collection_summary.csv", collection.SUMMARY_FIELDS)
    assert row["retrieved"] == "0" and row["cached"] == "1" and row["run_status"] == "searched"
