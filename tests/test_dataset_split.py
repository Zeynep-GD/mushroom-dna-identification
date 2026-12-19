"""Synthetic independent groups exercise the dataset success and failure paths."""

import csv

import pytest
from Bio import SeqIO
from Bio.Seq import reverse_complement

from src.data import dataset_split as split
from src.data import preprocessing as qc
from src.data.download_sequences import CollectionError, sequence_hash


def synthetic_candidate(number, species, method="annotated_components", specimen=None):
    accession = f"TEST{number:06d}.1"
    bases = "".join("ACGT"[int(bit)] for bit in f"{number:08b}")
    sequence = f"AAA{bases}GGG"
    row = dict(accession=accession, sequence_id=f"ncbi_{accession}", requested_species=species, category="edible",
               source="ncbi", voucher_id=f"TEST:{number}", raw_sequence_sha256=sequence_hash(sequence),
               source_url="https://example.test/synthetic", retrieved_at="2026-12-12")
    return qc.Candidate(row, qc.Interval(0, len(sequence), 1, method, "Synthetic annotation"),
                        sequence, its_hash=sequence_hash(sequence), specimen_keys={specimen or accession})


def test_balanced_deterministic_split_and_shared_output(tmp_path):
    species = {"Agaricus bisporus", "Lentinula edodes"}
    candidates = [synthetic_candidate(n, name) for i, name in enumerate(sorted(species))
                  for n in range(1 + 30 * i, 17 + 30 * i)]
    first = candidates[0]
    copy = synthetic_candidate(90, first.species, "exact_annotated_anchor")
    copy.sequence = first.sequence
    copy.its_hash = first.its_hash
    candidates.append(copy)
    qc.group_candidates(candidates)
    output = split.split_dataset(candidates, species)
    assert output == split.split_dataset(candidates[::-1], species)
    assert [len(items) for items in output.values()] == [20, 6, 6]
    assert copy not in [item for items in output.values() for item in items]
    summary = split.write_dataset(output, species, tmp_path / "processed", tmp_path / "tables")
    assert len(summary) == 6
    with (tmp_path / "processed" / "metadata.csv").open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        assert tuple(reader.fieldnames) == split.METADATA_FIELDS
        metadata = {row["sequence_id"]: row for row in reader}
    seen = set()
    for partition, items in output.items():
        fasta = {record.id: str(record.seq) for record in
                 SeqIO.parse(tmp_path / "processed" / f"{partition}.fasta", "fasta")}
        assert len(fasta) == len(items) and seen.isdisjoint(fasta)
        for identifier, sequence in fasta.items():
            assert metadata[identifier]["split"] == partition
            assert metadata[identifier]["region"] == "ITS_full"
            assert int(metadata[identifier]["length_bp"]) == len(sequence)
        seen.update(fasta)
    assert seen == metadata.keys()


def test_group_minimum_blocks_dataset_and_missing_species(tmp_path):
    species = "Pleurotus ostreatus"
    candidates = [synthetic_candidate(n, species, specimen="shared") for n in range(1, 17)]
    qc.group_candidates(candidates)
    with pytest.raises(CollectionError, match="Pleurotus ostreatus 1/15"):
        split.split_dataset(candidates, {species})
    with pytest.raises(CollectionError, match="Lentinula edodes 0/15"):
        split.split_dataset(candidates, {species, "Lentinula edodes"})
    assert not list(tmp_path.iterdir())


def test_markers_group_differently_and_mixed_benchmark_is_blocked():
    species = "Agaricus bisporus"
    a, b = (synthetic_candidate(n, species) for n in (1, 2))
    qc.group_candidates([a, b])
    assert len(split.analysis_units([a, b])[species]) == 2
    a.marker = "its2"
    with pytest.raises(CollectionError, match="cannot mix"):
        split.analysis_units([a, b])
    # Two distinct full barcodes may share the shorter ITS2 segment.
    a.sequence = b.sequence = "ACCGT"
    a.its_hash = b.its_hash = sequence_hash(a.sequence)
    b.marker = "its2"
    qc.group_candidates([a, b])
    assert len(split.analysis_units([a, b])[species]) == 1
    b.row["requested_species"] = "Agaricus xanthodermus"
    qc.group_candidates([a, b])
    assert a.status == b.status == "review"


@pytest.mark.parametrize("duplicate, reason", [
    ("accession", "Duplicate sequence ID or accession"),
    ("sequence", "ITS leaks"),
    ("group", "group leaks"),
    ("specimen", "specimen leaks"),
])
def test_leakage_validation(duplicate, reason):
    species = "Agaricus bisporus"
    a, b, c = (synthetic_candidate(n, species) for n in (1, 2, 3))
    qc.group_candidates([a, b, c])
    if duplicate == "accession":
        b.row["accession"] = a.accession
    elif duplicate == "sequence":
        b.sequence = str(reverse_complement(a.sequence))
    elif duplicate == "group":
        b.leakage_group = a.leakage_group
    else:
        b.specimen_keys = a.specimen_keys
    with pytest.raises(CollectionError, match=reason):
        split.validate_partitions(dict(reference=[a], validation=[b], test=[c]), {species})


def test_specimen_units_collapses_same_specimen_and_keeps_shared_haplotypes():
    species = "Amanita phalloides"
    a = synthetic_candidate(1, species, method="itsx_profile", specimen="voucher:1")
    b = synthetic_candidate(2, species, method="itsx_profile", specimen="voucher:2")
    b.sequence = a.sequence
    b.its_hash = a.its_hash
    a_repeat = synthetic_candidate(3, species, method="itsx_profile", specimen="voucher:1")
    a_repeat.sequence = a.sequence
    a_repeat.its_hash = a.its_hash
    uncertain = synthetic_candidate(4, species, method="itsx_profile")
    uncertain.specimen_keys = set()
    uncertain.flag("review", "specimen_provenance_unresolved")

    qc.group_candidates([a, b, a_repeat, uncertain])
    units = split.specimen_units([a, b, a_repeat, uncertain])[species]
    assert [item.accession for item in units] == [a.accession, b.accession]


def test_loso_and_loho_exclusions_species_representation_and_determinism():
    # Species 1: 3 verified specimens; s1 and s2 share a haplotype (s1 also has a repeat record with a 2nd copy),
    # s3 has a distinct haplotype.
    s1 = synthetic_candidate(1, "Agaricus bisporus", method="itsx_profile", specimen="cbs:1")
    s1_dup = synthetic_candidate(2, "Agaricus bisporus", method="itsx_profile", specimen="cbs:1")
    s2 = synthetic_candidate(3, "Agaricus bisporus", method="itsx_profile", specimen="cbs:2")
    s2.sequence = s1.sequence
    s2.its_hash = s1.its_hash
    s3 = synthetic_candidate(4, "Agaricus bisporus", method="itsx_profile", specimen="cbs:3")

    # Species 2: 2 verified specimens sharing ONE haplotype (eligible for LOSO, ineligible for LOHO).
    p1 = synthetic_candidate(5, "Amanita phalloides", method="annotated_components", specimen="gdgm:1")
    p2 = synthetic_candidate(6, "Amanita phalloides", method="itsx_profile", specimen="inat:2")
    # Simulate boundary-standardized equivalence via alternative_its_hashes.
    p2.alternative_its_hashes.add(p1.its_hash)

    # Species 3: 1 verified specimen only (ineligible for BOTH LOSO and LOHO).
    m1 = synthetic_candidate(7, "Amanita muscaria", method="itsx_profile", specimen="bjtc:1")

    candidates = [s1, s1_dup, s2, s3, p1, p2, m1]
    qc.group_candidates(candidates)

    loso = split.build_loso_folds(candidates)
    loho = split.build_loho_folds(candidates)

    # Deterministic regardless of candidate ordering.
    reversed_candidates = list(reversed(candidates))
    qc.group_candidates(reversed_candidates)
    assert loso == split.build_loso_folds(reversed_candidates)
    assert loho == split.build_loho_folds(reversed_candidates)

    loso_by_acc = {row["query_accession"]: row for row in loso}
    loho_by_acc = {row["query_accession"]: row for row in loho}

    # LOSO: s1 excludes BOTH s1 and s1_dup, retains s2 (same barcode -> known_barcode) and s3.
    assert loso_by_acc[s1.accession]["eligible"] == "true"
    assert loso_by_acc[s1.accession]["barcode_status"] == "known_barcode"
    assert loso_by_acc[s1.accession]["excluded_accessions"] == f"{s1.accession}|{s1_dup.accession}"
    assert s1.row["sequence_id"] not in loso_by_acc[s1.accession]["reference_sequence_ids"].split("|")
    assert s2.row["sequence_id"] in loso_by_acc[s1.accession]["reference_sequence_ids"].split("|")
    assert loso_by_acc[s3.accession]["barcode_status"] == "unseen_barcode"

    # LOSO: p1 and p2 are different specimens so both are LOSO-eligible (known_barcode).
    assert loso_by_acc[p1.accession]["eligible"] == loso_by_acc[p2.accession]["eligible"] == "true"
    assert loso_by_acc[p1.accession]["barcode_status"] == "known_barcode"

    # LOSO: single-specimen species m1 has zero remaining same-species references -> ineligible.
    assert loso_by_acc[m1.accession]["eligible"] == "false"
    assert loso_by_acc[m1.accession]["ineligible_reason"] == "no_same_species_reference_after_specimen_exclusion"
    assert loso_by_acc[m1.accession]["reference_sequence_ids"] == ""

    # LOHO: s1 excludes s1, s1_dup AND s2 (same haplotype), leaving only s3 for Agaricus bisporus.
    assert loho_by_acc[s1.accession]["eligible"] == "true"
    assert loho_by_acc[s1.accession]["same_species_reference_count"] == "1"
    s1_loho_refs = loho_by_acc[s1.accession]["reference_sequence_ids"].split("|")
    assert s2.row["sequence_id"] not in s1_loho_refs and s3.row["sequence_id"] in s1_loho_refs

    # LOHO: p1 and p2 share one biological haplotype via boundary-standardized equivalence -> ineligible for LOHO.
    assert loho_by_acc[p1.accession]["eligible"] == loho_by_acc[p2.accession]["eligible"] == "false"
    assert loho_by_acc[p1.accession]["ineligible_reason"] == "insufficient_haplotype_diversity"

    # LOHO: single-specimen m1 is also ineligible.
    assert loho_by_acc[m1.accession]["eligible"] == "false"

    # Summary table reflects exact feasibility without fabricating unsupported scenarios.
    summary = {row["species"]: row for row in split.summarize_evaluation_feasibility(candidates)}
    assert summary["Agaricus bisporus"]["loso_feasible"] == "yes"
    assert summary["Agaricus bisporus"]["loho_feasible"] == "yes"
    assert summary["Amanita phalloides"]["loso_feasible"] == "yes"
    assert summary["Amanita phalloides"]["loho_feasible"] == "no"
    assert summary["Amanita muscaria"]["loso_feasible"] == "no"
    assert summary["Amanita muscaria"]["loho_feasible"] == "no"


def test_inactive_historical_species_excluded_from_active_evaluation_pool():
    c1 = synthetic_candidate(1, "Chlorophyllum molybdites", method="itsx_profile", specimen="hkas:45051")
    c2 = synthetic_candidate(2, "Chlorophyllum molybdites", method="itsx_profile", specimen="hkas:101322")
    retired = synthetic_candidate(3, "Amanita muscaria", method="itsx_profile", specimen="bjtc:l491")
    retired.benchmark_scope = "historical_inactive"

    candidates = [c1, c2, retired]
    qc.group_candidates(candidates)
    units = split.specimen_units(candidates)
    assert list(units) == ["Chlorophyllum molybdites"]
    loso = split.build_loso_folds(candidates)
    assert [row["species"] for row in loso] == ["Chlorophyllum molybdites", "Chlorophyllum molybdites"]
    assert all(retired.row["sequence_id"] not in row["reference_sequence_ids"] for row in loso)


def test_write_final_dataset_publishes_reference_and_folds_without_static_splits(tmp_path):
    active_species = {"Agaricus bisporus", "Agaricus xanthodermus"}
    a1 = synthetic_candidate(1, "Agaricus bisporus", method="itsx_profile", specimen="cbs:1")
    a2 = synthetic_candidate(2, "Agaricus bisporus", method="itsx_profile", specimen="cbs:2")
    x1 = synthetic_candidate(3, "Agaricus xanthodermus", method="itsx_profile", specimen="nsk:1")
    x2 = synthetic_candidate(4, "Agaricus xanthodermus", method="itsx_profile", specimen="nsk:2")
    x2.sequence = x1.sequence
    x2.its_hash = x1.its_hash
    x3 = synthetic_candidate(5, "Agaricus xanthodermus", method="itsx_profile", specimen="nsk:3")
    for item in (x1, x2, x3):
        item.row["category"] = "poisonous"
    inactive_am = synthetic_candidate(6, "Amanita muscaria", method="itsx_profile", specimen="bjtc:1")
    inactive_am.benchmark_scope = "historical_inactive"
    inactive_cm = synthetic_candidate(7, "Chlorophyllum molybdites", method="itsx_profile", specimen="hkas:1")
    inactive_cm.benchmark_scope = "historical_inactive"

    candidates = [a1, a2, x1, x2, x3, inactive_am, inactive_cm]
    qc.group_candidates(candidates)
    processed = tmp_path / "processed"
    tables = tmp_path / "tables"
    summary = split.write_final_dataset(candidates, active_species, processed, tables)
    assert [row["species"] for row in summary] == ["Agaricus bisporus", "Agaricus xanthodermus"]
    assert (processed / "reference.fasta").exists()
    assert (processed / "metadata.csv").exists()
    assert (processed / "loso_folds.csv").exists()
    assert (processed / "loho_folds.csv").exists()
    assert not (processed / "validation.fasta").exists()
    assert not (processed / "test.fasta").exists()

    fasta = {rec.id: str(rec.seq) for rec in SeqIO.parse(processed / "reference.fasta", "fasta")}
    with (processed / "metadata.csv").open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        assert tuple(reader.fieldnames) == split.METADATA_FIELDS
        meta = list(reader)
    assert {row["sequence_id"] for row in meta} == fasta.keys()
    assert {row["species"] for row in meta} == active_species
    assert all(row["split"] == "reference" and row["region"] == "ITS_full" for row in meta)
    assert inactive_am.row["sequence_id"] not in fasta and inactive_cm.row["sequence_id"] not in fasta


def test_published_five_species_dataset_contract_and_leakage_invariants():
    import config
    from src.data.download_sequences import load_species
    from src.models import ReferenceRecord

    expected_active = {
        "Agaricus bisporus",
        "Pleurotus ostreatus",
        "Lentinula edodes",
        "Agaricus xanthodermus",
        "Amanita phalloides",
    }
    inactive_species = {"Amanita muscaria", "Chlorophyllum molybdites"}
    catalog = load_species(config.DATA_DIR / "species.csv")
    assert {item.name for item in catalog} == expected_active
    assert sum(item.category == "edible" for item in catalog) == 3
    assert sum(item.category == "poisonous" for item in catalog) == 2

    processed = config.PROCESSED_DATA_DIR
    assert (processed / "reference.fasta").is_file()
    assert (processed / "metadata.csv").is_file()
    assert (processed / "loso_folds.csv").is_file()
    assert (processed / "loho_folds.csv").is_file()
    assert not (processed / "validation.fasta").exists()
    assert not (processed / "test.fasta").exists()

    fasta = {rec.id: str(rec.seq) for rec in SeqIO.parse(processed / "reference.fasta", "fasta")}
    with (processed / "metadata.csv").open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        assert tuple(reader.fieldnames) == split.METADATA_FIELDS
        meta_rows = list(reader)

    assert len(meta_rows) == len(fasta) == 70
    assert "ncbi_QB044644.1" not in fasta
    meta_by_id = {row["sequence_id"]: row for row in meta_rows}
    assert meta_by_id.keys() == fasta.keys()
    assert {row["species"] for row in meta_rows} == expected_active
    assert inactive_species.isdisjoint({row["species"] for row in meta_rows})

    # Verify compatibility with shared ReferenceRecord model and strict A/C/G/T uppercase contract.
    records = [
        ReferenceRecord(
            sequence_id=row["sequence_id"],
            species=row["species"],
            category=row["category"],
            sequence=fasta[row["sequence_id"]],
        )
        for row in meta_rows
    ]
    assert all(rec.sequence and set(rec.sequence) <= qc.DNA for rec in records)
    assert all(int(meta_by_id[rec.sequence_id]["length_bp"]) == len(rec.sequence) for rec in records)
    assert all(meta_by_id[rec.sequence_id]["region"] == "ITS_full"
               and meta_by_id[rec.sequence_id]["split"] == "reference" for rec in records)

    # Verify specimen/haplotype lookup and zero leakage across all LOSO and LOHO folds.
    with (config.TABLES_DIR / "p04_final_specimen_haplotype_map.csv").open(encoding="utf-8", newline="") as handle:
        map_by_id = {row["sequence_id"]: row for row in csv.DictReader(handle)}
    assert len({map_by_id[identifier]["haplotype_group"] for identifier in fasta}) == 31
    assert len(set(fasta.values())) == 32
    assert map_by_id["ncbi_QB044644.1"]["status"] == "rejected"
    assert map_by_id["ncbi_QB044644.1"]["reason"] == "p14_unresolved_taxonomy_or_provenance"
    boundary_group = {
        identifier for identifier in fasta
        if map_by_id[identifier]["haplotype_group"] == "hap_80baf9c48aae"
    }
    assert len(boundary_group) == 19 and "ncbi_KT003193.1" in boundary_group

    for scenario, filename in (("loso", "loso_folds.csv"), ("loho", "loho_folds.csv")):
        with (processed / filename).open(encoding="utf-8", newline="") as handle:
            folds = list(csv.DictReader(handle))
        assert len(folds) == 70
        assert all(row["eligible"] == "true" and row["species"] in expected_active for row in folds)
        for row in folds:
            qid = row["query_sequence_id"]
            ref_ids = row["reference_sequence_ids"].split("|")
            assert qid in meta_by_id and qid not in ref_ids
            assert all(rid in meta_by_id for rid in ref_ids)
            q_spec = map_by_id[qid]["specimen_group"]
            q_hap = map_by_id[qid]["haplotype_group"]
            assert all(map_by_id[rid]["specimen_group"] != q_spec for rid in ref_ids)
            excluded = {rid for rid in fasta if map_by_id[rid]["specimen_group"] == q_spec}
            if scenario == "loho":
                assert all(map_by_id[rid]["haplotype_group"] != q_hap for rid in ref_ids)
                assert all(fasta[rid] != fasta[qid] for rid in ref_ids)
                excluded.update(rid for rid in fasta if map_by_id[rid]["haplotype_group"] == q_hap)
            assert set(ref_ids) == fasta.keys() - excluded
            same_species = sum(meta_by_id[rid]["species"] == row["species"] for rid in ref_ids)
            assert same_species >= 1 and same_species == int(row["same_species_reference_count"])

    # Verify resolved holds retain original UNITE traceability while OM859367.1 stays held.
    with (config.TABLES_DIR / "taxonomy_review.csv").open(encoding="utf-8", newline="") as handle:
        tax_by_acc = {row["accession"]: row for row in csv.DictReader(handle)}
    for acc in ("MH856832.1", "MH859349.1", "PP998784.1"):
        assert tax_by_acc[acc]["decision"] == "resolved_sh_conflict"
        assert tax_by_acc[acc]["qc_status"] == "accepted"
        assert tax_by_acc[acc]["unite_sh"] != ""
    assert tax_by_acc["OM859367.1"]["decision"] == "hold"
    assert tax_by_acc["OM859367.1"]["qc_status"] == "review"
