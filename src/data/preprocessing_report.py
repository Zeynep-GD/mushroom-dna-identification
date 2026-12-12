"""Write the P04 audit tables and a few compact quality-control figures."""

from collections import Counter, defaultdict
from pathlib import Path

from src.data.dataset_split import (
    EVALUATION_FOLD_FIELDS, PARTITIONS, PROVISIONAL_SPECIMEN_TARGET_MAX, PROVISIONAL_SPECIMEN_TARGET_MIN,
    analysis_units, build_loho_folds, build_loso_folds, specimen_units, summarize_evaluation_feasibility,
)
from src.data.download_sequences import CollectionError, read_table, write_table
from src.data.preprocessing import IUPAC_DNA, Candidate, Interval

QC_FIELDS = (
    "sequence_id", "status", "reason", "accession", "species", "raw_length_bp",
    "extracted_length_bp", "its_start_0based", "its_end_exclusive", "original_strand",
    "extraction_method", "annotation_evidence", "ambiguous_base_fraction", "invalid_characters",
    "taxonomy_status", "specimen_group", "normalized_its_sha256", "leakage_group", "warnings", "source_url",
    "annotation_method", "annotation_coordinates", "itsx_coordinates", "itsx_status", "itsx_components",
    "method_comparison", "external_qc_reference_accessions",
    "specimen_evidence_url", "specimen_evidence_reason",
    "specimen_independence", "haplotype_group", "boundary_decision",
    "external_qc_reference_roles", "external_qc_reference_match_type", "benchmark_scope",
)
SUMMARY_FIELDS = (
    "species", "raw_records", "p03_likely_complete", "p03_partial", "p03_uncertain", "p03_manual_review",
    "extracted_complete_its", "accepted", "rejected", "manual_review",
    "extracted_its_min_bp", "extracted_its_max_bp", "unique_normalized_its",
    "unique_accepted_its", "potential_specimen_groups", "accepted_specimen_groups",
    "leakage_groups_with_extracts", "independent_analysis_units",
)
DUPLICATE_FIELDS = ("group_type", "group_id", "size", "species", "accessions", "accepted_members", "evidence")
COMPARED_FIELDS = ("extracted_complete_its", "accepted", "rejected", "manual_review",
                   "unique_normalized_its", "potential_specimen_groups", "accepted_specimen_groups",
                   "independent_analysis_units")
SPECIMEN_HAPLOTYPE_MAP_FIELDS = (
    "sequence_id", "accession", "species", "benchmark_scope", "status", "reason",
    "specimen_independence", "specimen_group", "specimen_keys",
    "haplotype_group", "normalized_its_sha256", "legacy_leakage_group",
    "extraction_method", "method_comparison", "boundary_decision",
    "external_qc_reference_accessions", "external_qc_reference_roles", "external_qc_reference_match_type",
    "is_specimen_representative",
)
BOUNDARY_DECISION_FIELDS = (
    "accession", "species", "previous_p04r2_status", "previous_p04r2_reason",
    "annotation_method", "annotation_coordinates", "itsx_coordinates",
    "selected_method", "selected_coordinates", "method_comparison",
    "boundary_decision", "revised_status", "revised_reason",
)
P04R3_COMPARISON_FIELDS = (
    "species", "benchmark_scope",
    "p04r2_extracted_complete_its", "p04r3_extracted_complete_its",
    "p04r2_accepted", "p04r3_accepted",
    "p04r2_independent_groups",
    "p04r3_verified_specimens",
    "p04r3_unique_accepted_haplotypes",
    "p04r3_uncertain_specimen_with_its",
    "recovered_boundary_disagreements_extracted",
    "recovered_boundary_disagreements_accepted",
    "qc_overlap_reclassified_records",
    "recovered_qc_overlap_accepted",
    "remaining_taxonomy_holds_total",
    "remaining_taxonomy_holds_with_full_its",
    "loso_eligible_specimens", "loso_known_barcode", "loso_unseen_barcode", "loso_feasible",
    "loho_eligible_specimens", "loho_feasible",
    "shortfall_to_8_specimens", "shortfall_to_12_specimens",
)


def coordinates(interval: Interval | None) -> str:
    return f"[{interval.start}:{interval.end}) strand {interval.strand:+d}" if interval else ""


def write_comparison(candidates: list[Candidate], summary: list[dict], tables: Path) -> None:
    baseline_dir = tables / "p04_baseline"
    baseline = {row["species"]: row for row in
                read_table(baseline_dir / "preprocessing_summary.csv", SUMMARY_FIELDS)}
    before = {row["accession"]: row for row in
              read_table(baseline_dir / "qc_log.csv", QC_FIELDS[:QC_FIELDS.index("annotation_method")])}
    if baseline.keys() != {row["species"] for row in summary}:
        raise CollectionError("P04 baseline species do not match the current audit.")
    if before.keys() != {item.accession for item in candidates}:
        raise CollectionError("P04 baseline and revised archive accessions do not match.")
    result = []
    for row in summary:
        species = row["species"]
        items = [item for item in candidates if item.species == species]
        original_methods = Counter(before[item.accession]["extraction_method"] for item in items)
        previously_unbounded = [item for item in items if item.row["region"] == "likely_complete"
                                and not before[item.accession]["extraction_method"]]
        methods = Counter(item.annotation_interval.method for item in items if item.annotation_interval)
        agreements = Counter(item.method_comparison for item in items)
        ran = any(item.itsx_status != "not_run" for item in items)
        result.append(dict(
            species=species, raw_records=len(items),
            p04_likely_complete_without_interval=len(previously_unbounded),
            **{"previous_" + key: baseline[species][key] for key in COMPARED_FIELDS},
            previous_annotated_components=original_methods["annotated_components"],
            previous_annotated_flank_edges=original_methods["annotated_flank_edges"],
            previous_exact_anchor=original_methods["exact_annotated_anchor"],
            revised_annotated_components=methods["annotated_components"],
            revised_annotated_flank_edges=methods["annotated_flank_edges"],
            revised_explicit_cassette=methods["explicit_its_cassette"],
            revised_exact_anchor=methods["exact_annotated_anchor"],
            itsx_run="completed" if ran else "not_run",
            itsx_validated_complete=sum(item.itsx_interval is not None for item in items) if ran else "",
            itsx_resolved_previously_unbounded=sum(item.itsx_interval is not None
                                                  for item in previously_unbounded) if ran else "",
            itsx_its1_reported=sum("ITS1" in item.itsx_components for item in items) if ran else "",
            itsx_its2_reported=sum("ITS2" in item.itsx_components for item in items) if ran else "",
            itsx_only_selected=agreements["itsx_only"] if ran else "",
            both_methods_agree=agreements["agreement"] if ran else "",
            standardized_to_itsx_flank=agreements["standardized_to_itsx_flank"] if ran else "",
            boundary_or_strand_disagreements=agreements["boundary_or_strand_disagreement"] if ran else "",
            profile_conflicts_with_partial_or_features=(agreements["profile_conflicts_with_partial_annotation"]
                + agreements["profile_conflicts_with_features"]) if ran else "",
            **{"revised_" + key: row[key] for key in COMPARED_FIELDS},
        ))
    write_table(tables / "its_extraction_comparison.csv", tuple(result[0]), result)


def summarize(candidates: list[Candidate]) -> list[dict]:
    groups = analysis_units(candidates)
    result = []
    for species in sorted({item.species for item in candidates}):
        units = groups.get(species, [])
        entries = [item for item in candidates if item.species == species]
        extracted = [item for item in entries if item.interval]
        accepted = [item for item in entries if item.status == "accepted"]
        lengths = [len(item.sequence) for item in extracted]
        p03 = Counter(item.row["region"] for item in entries)
        status = Counter(item.status for item in entries)
        result.append(dict(
            species=species, raw_records=len(entries), p03_likely_complete=p03["likely_complete"],
            p03_partial=p03["partial"], p03_uncertain=p03["uncertain"],
            p03_manual_review=sum(item.row["preliminary_status"] == "manual_review" for item in entries),
            extracted_complete_its=len(extracted), accepted=len(accepted), rejected=status["rejected"],
            manual_review=status["review"], extracted_its_min_bp=min(lengths, default=""),
            extracted_its_max_bp=max(lengths, default=""),
            unique_normalized_its=len({item.its_hash for item in extracted if item.its_hash}),
            unique_accepted_its=len({item.its_hash for item in accepted}),
            potential_specimen_groups=len({item.specimen_group for item in entries if item.specimen_group}),
            accepted_specimen_groups=len({item.specimen_group for item in accepted if item.specimen_group}),
            leakage_groups_with_extracts=len({item.leakage_group for item in extracted}),
            independent_analysis_units=len(units),
        ))
    return result


def qc_rows(candidates: list[Candidate]) -> list[dict]:
    rows = []
    for item in candidates:
        interval = item.interval
        rows.append(dict(
            sequence_id=item.row["sequence_id"], status=item.status, reason="; ".join(item.reasons) or "passed",
            accession=item.accession, species=item.species, raw_length_bp=item.row["length_bp"],
            extracted_length_bp=len(item.sequence) if interval else "",
            its_start_0based=interval.start if interval else "", its_end_exclusive=interval.end if interval else "",
            original_strand=interval.strand if interval else "", extraction_method=interval.method if interval else "",
            annotation_evidence=interval.evidence if interval else item.row["its_features"],
            ambiguous_base_fraction=f"{item.ambiguous_fraction:.8f}" if item.ambiguous_fraction is not None else "",
            invalid_characters="".join(sorted(set(item.sequence) - IUPAC_DNA)), taxonomy_status=item.taxonomy["decision"],
            specimen_group=item.specimen_group, normalized_its_sha256=item.its_hash, leakage_group=item.leakage_group,
            warnings="; ".join(item.warnings), source_url=item.row["source_url"],
            annotation_method=item.annotation_interval.method if item.annotation_interval else "",
            annotation_coordinates=coordinates(item.annotation_interval),
            itsx_coordinates=coordinates(item.itsx_interval), itsx_status=item.itsx_status,
            itsx_components="; ".join(item.itsx_components), method_comparison=item.method_comparison,
            external_qc_reference_accessions="; ".join(item.qc_reference_accessions),
            specimen_evidence_url=item.specimen_evidence_url, specimen_evidence_reason=item.specimen_evidence_reason,
            specimen_independence=item.specimen_independence, haplotype_group=item.haplotype_group,
            boundary_decision=item.boundary_decision,
            external_qc_reference_roles="; ".join(item.qc_reference_roles),
            external_qc_reference_match_type=item.qc_reference_match_type,
            benchmark_scope=item.benchmark_scope,
        ))
    return rows


def duplicate_rows(candidates: list[Candidate]) -> list[dict]:
    groups = defaultdict(list)
    for item in candidates:
        for kind, key in (
            ("accession_stem", item.accession.split(".")[0]), ("raw_sequence", item.row["raw_sequence_sha256"]),
            ("normalized_its", item.its_hash), ("haplotype", item.haplotype_group),
            ("specimen", item.specimen_group), ("leakage", item.leakage_group),
        ):
            if key:
                groups[(kind, key)].append(item)
    result = []
    for (kind, key), items in sorted(groups.items()):
        if len(items) < 2:
            continue
        evidence = {
            "accession_stem": "Multiple versions of the same accession stem.",
            "raw_sequence": "Identical full raw sequences in either orientation.",
            "normalized_its": "Identical complete ITS intervals in either orientation.",
            "haplotype": "Identical normalized ITS sequences or boundary-standardized equivalents.",
            "specimen": "Connected via institutional, observation or study-scoped identifiers.",
            "leakage": "Connected via normalized ITS, accession versions or specimen evidence.",
        }[kind]
        if kind in {"specimen", "leakage"}:
            keys = Counter(key for item in items for key in item.specimen_keys)
            shared = [key for key, count in sorted(keys.items()) if count > 1]
            if shared:
                evidence += " Shared identifiers: " + " | ".join(shared)
        result.append(dict(group_type=kind, group_id=key, size=len(items), evidence=evidence,
                           species=" | ".join(sorted({item.species for item in items})),
                           accessions=" | ".join(sorted(item.accession for item in items)),
                           accepted_members=sum(item.status == "accepted" for item in items)))
    return result


def write_reports(candidates: list[Candidate], processed: Path, tables: Path, figures: Path, *,
                  marker: str = "full", supplementary: bool = False, canonical: bool = False) -> list[dict]:
    summary = summarize(candidates)
    label_conflicts = {"exact_match_to_taxonomy_hold", "conflicting_labels_in_leakage_group",
                       "identical_raw_with_conflicting_labels"}
    taxonomy = [dict(item.taxonomy, qc_status=item.status, qc_reasons="; ".join(item.reasons) or "passed",
                     external_qc_reference_accessions="; ".join(item.qc_reference_accessions),
                     specimen_evidence_url=item.specimen_evidence_url)
                for item in candidates if item.taxonomy["decision"] != "submitted_label"
                or item.row["preliminary_status"] == "manual_review" or label_conflicts.intersection(item.reasons)
                or item.qc_reference_accessions or item.specimen_evidence_url]
    taxonomy_fields = (*candidates[0].taxonomy, "qc_status", "qc_reasons",
                       "external_qc_reference_accessions", "specimen_evidence_url")
    suffix = "" if canonical else ("" if marker == "full" else "_its2") + ("_with_supplement" if supplementary else "")
    write_table(processed / f"qc_log{suffix}.csv", QC_FIELDS, qc_rows(candidates))
    write_table(tables / f"preprocessing_summary{suffix}.csv", SUMMARY_FIELDS, summary)
    write_table(tables / f"taxonomy_review{suffix}.csv", taxonomy_fields, taxonomy)
    write_table(tables / f"duplicate_groups{suffix}.csv", DUPLICATE_FIELDS, duplicate_rows(candidates))
    if not suffix:
        if not supplementary:
            write_comparison(candidates, summary, tables)
        plot_qc(candidates, summary, figures)
    return summary


def write_recovery_reports(audits: dict[str, list[Candidate]], tables: Path) -> None:
    before = {row["accession"]: row for row in read_table(
        tables / "p04r_baseline" / "qc_log.csv", QC_FIELDS[:QC_FIELDS.index("specimen_evidence_url")])}
    old_counts = {row["species"]: row for row in read_table(
        tables / "p04r_baseline" / "preprocessing_summary.csv", SUMMARY_FIELDS)}
    comparison, recovery, decisions = [], [], []
    for marker, candidates in audits.items():
        summary = summarize(candidates)
        balanced = min(int(row["independent_analysis_units"]) for row in summary)
        for row in summary:
            species = row["species"]
            items = [item for item in candidates if item.species == species]
            groups = row["independent_analysis_units"]
            original = [item for item in items if item.accession in before]
            supplementary = [item for item in items if item.accession not in before]
            accepted = [item for item in items if item.status == "accepted"]
            original_groups = {item.leakage_group for item in accepted if item.accession in before}
            new_groups = {item.leakage_group for item in supplementary if item.status == "accepted"}
            comparison.append(dict(
                marker=marker, species=species, raw_records=row["raw_records"],
                extracted_marker_intervals=row["extracted_complete_its"],
                **{key: value for key, value in row.items()
                   if key not in {"species", "raw_records", "extracted_complete_its"}},
                taxonomy_holds=sum(item.taxonomy["decision"] == "hold" for item in items),
                cross_species_holds=sum("conflicting_labels_in_leakage_group" in item.reasons for item in items),
                qc_reference_overlap=sum(bool(item.qc_reference_accessions) for item in items),
                balanced_groups_per_species=balanced, balanced_total=balanced * len(summary),
            ))
            recovery.append(dict(
                marker=marker, species=species, p04r_full_its_groups=old_counts[species]["independent_analysis_units"],
                p04r_full_its_accepted=old_counts[species]["accepted"],
                previous_review_pool=sum(before[item.accession]["status"] == "review" for item in original),
                previous_review_now_accepted=sum(item.status == "accepted" and before[item.accession]["status"] == "review"
                                                for item in original),
                full_partial_now_accepted=sum(item.status == "accepted" and item.row["region"] == "partial"
                                              for item in original),
                supplementary_downloaded=len(supplementary),
                supplementary_accepted=sum(item.status == "accepted" for item in supplementary),
                additional_groups_from_supplement=len(new_groups - original_groups),
                usable_groups=groups, shortfall_10=max(0, 10 - groups), shortfall_15=max(0, 15 - groups),
                shortfall_20=max(0, 20 - groups), shortfall_30=max(0, 30 - groups),
            ))
        for item in candidates:
            if item.accession not in before or before[item.accession]["status"] != "review":
                continue
            prior = before[item.accession]
            decisions.append(dict(
                accession=item.accession, species=item.species, marker=marker, previous_full_status=prior["status"],
                previous_reason=prior["reason"], previous_annotation=prior["annotation_coordinates"],
                previous_profile=prior["itsx_coordinates"], current_status=item.status,
                current_reason="; ".join(item.reasons) or "passed",
                endpoint_decision=(item.boundary_decision
                                   if item.method_comparison in {"standardized_to_itsx_flank", "boundary_or_strand_disagreement"}
                                   else ""),
                specimen_evidence=item.specimen_evidence_reason, evidence_url=item.specimen_evidence_url,
            ))
    for filename, rows in (("marker_feasibility_comparison.csv", comparison),
                           ("dataset_recovery_summary.csv", recovery),
                           ("p04r2_review_decisions.csv", decisions)):
        write_table(tables / filename, tuple(rows[0]), rows)


def write_p04r3_reports(candidates: list[Candidate], tables: Path, *, suffix: str = "") -> list[dict]:
    """Write P04-R3 specimen/haplotype mappings, boundary ledger, baseline comparison, and candidate folds."""
    p04r2_dir = tables / "p04r2_baseline"
    p04r2_qc_fields = QC_FIELDS[:QC_FIELDS.index("specimen_independence")]
    p04r2_qc = ({row["accession"]: row for row in read_table(p04r2_dir / "qc_log.csv", p04r2_qc_fields)}
                if (p04r2_dir / "qc_log.csv").exists() else {})
    p04r2_summary = ({row["species"]: row for row in read_table(p04r2_dir / "preprocessing_summary.csv", SUMMARY_FIELDS)}
                     if (p04r2_dir / "preprocessing_summary.csv").exists() else {})

    units = specimen_units(candidates)
    rep_accessions = {item.accession for items in units.values() for item in items}

    mapping_rows = []
    boundary_rows = []
    for item in sorted(candidates, key=lambda entry: (entry.species, entry.accession)):
        mapping_rows.append(dict(
            sequence_id=item.row["sequence_id"],
            accession=item.accession,
            species=item.species,
            benchmark_scope=item.benchmark_scope,
            status=item.status,
            reason="; ".join(item.reasons) or "passed",
            specimen_independence=item.specimen_independence,
            specimen_group=item.specimen_group,
            specimen_keys=" | ".join(sorted(item.specimen_keys)),
            haplotype_group=item.haplotype_group,
            normalized_its_sha256=item.its_hash,
            legacy_leakage_group=item.leakage_group,
            extraction_method=item.interval.method if item.interval else "",
            method_comparison=item.method_comparison,
            boundary_decision=item.boundary_decision,
            external_qc_reference_accessions="; ".join(item.qc_reference_accessions),
            external_qc_reference_roles="; ".join(item.qc_reference_roles),
            external_qc_reference_match_type=item.qc_reference_match_type,
            is_specimen_representative="yes" if item.accession in rep_accessions else "no",
        ))
        prior = p04r2_qc.get(item.accession, {})
        if (prior.get("method_comparison") == "boundary_or_strand_disagreement"
                or item.method_comparison in {"standardized_to_itsx_flank", "boundary_or_strand_disagreement"}):
            boundary_rows.append(dict(
                accession=item.accession,
                species=item.species,
                previous_p04r2_status=prior.get("status", ""),
                previous_p04r2_reason=prior.get("reason", ""),
                annotation_method=item.annotation_interval.method if item.annotation_interval else "",
                annotation_coordinates=coordinates(item.annotation_interval),
                itsx_coordinates=coordinates(item.itsx_interval),
                selected_method=item.interval.method if item.interval else "",
                selected_coordinates=coordinates(item.interval),
                method_comparison=item.method_comparison,
                boundary_decision=item.boundary_decision,
                revised_status=item.status,
                revised_reason="; ".join(item.reasons) or "passed",
            ))

    feasibility = {row["species"]: row for row in summarize_evaluation_feasibility(candidates)}
    comparison_rows = []
    for species in sorted({item.species for item in candidates}):
        items = [item for item in candidates if item.species == species]
        scope = items[0].benchmark_scope
        prior_row = p04r2_summary.get(species, {})
        eval_row = feasibility.get(species)
        accepted = [item for item in items if item.status == "accepted"]
        extracted = [item for item in items if item.interval]
        recovered_boundary_extracted = sum(
            1 for item in items
            if p04r2_qc.get(item.accession, {}).get("method_comparison") == "boundary_or_strand_disagreement"
            and item.interval is not None
        )
        recovered_boundary_accepted = sum(
            1 for item in items
            if p04r2_qc.get(item.accession, {}).get("method_comparison") == "boundary_or_strand_disagreement"
            and item.status == "accepted"
        )
        qc_reclassified = sum(
            1 for item in items
            if "external_qc_reference_overlap" in p04r2_qc.get(item.accession, {}).get("reason", "")
            and item.qc_reference_match_type == "qc_only_barcode_match"
        )
        recovered_qc_accepted = sum(
            1 for item in items
            if "external_qc_reference_overlap" in p04r2_qc.get(item.accession, {}).get("reason", "")
            and item.status == "accepted"
        )
        taxonomy_holds_total = sum(
            1 for item in items
            if item.taxonomy.get("decision") == "hold" or "exact_match_to_taxonomy_hold" in item.reasons
        )
        taxonomy_holds_full = sum(
            1 for item in items
            if item.interval is not None
            and (item.taxonomy.get("decision") == "hold" or "exact_match_to_taxonomy_hold" in item.reasons)
        )
        uncertain_clean = sum(
            1 for item in items
            if item.interval and item.status != "rejected" and item.specimen_independence == "uncertain"
        )
        verified_count = (eval_row["verified_specimens"] if eval_row
                          else len({item.specimen_group for item in accepted
                                    if item.specimen_independence == "verified" and item.specimen_group}))
        unique_haps = (eval_row["unique_specimen_haplotypes"] if eval_row
                       else len({item.haplotype_group for item in accepted if item.haplotype_group}))
        comparison_rows.append(dict(
            species=species,
            benchmark_scope=scope,
            p04r2_extracted_complete_its=prior_row.get("extracted_complete_its", ""),
            p04r3_extracted_complete_its=len(extracted),
            p04r2_accepted=prior_row.get("accepted", ""),
            p04r3_accepted=len(accepted),
            p04r2_independent_groups=prior_row.get("independent_analysis_units", ""),
            p04r3_verified_specimens=verified_count,
            p04r3_unique_accepted_haplotypes=unique_haps,
            p04r3_uncertain_specimen_with_its=uncertain_clean,
            recovered_boundary_disagreements_extracted=recovered_boundary_extracted,
            recovered_boundary_disagreements_accepted=recovered_boundary_accepted,
            qc_overlap_reclassified_records=qc_reclassified,
            recovered_qc_overlap_accepted=recovered_qc_accepted,
            remaining_taxonomy_holds_total=taxonomy_holds_total,
            remaining_taxonomy_holds_with_full_its=taxonomy_holds_full,
            loso_eligible_specimens=eval_row["loso_eligible_specimens"] if eval_row else 0,
            loso_known_barcode=eval_row["loso_known_barcode"] if eval_row else 0,
            loso_unseen_barcode=eval_row["loso_unseen_barcode"] if eval_row else 0,
            loso_feasible=eval_row["loso_feasible"] if eval_row else "inactive",
            loho_eligible_specimens=eval_row["loho_eligible_specimens"] if eval_row else 0,
            loho_feasible=eval_row["loho_feasible"] if eval_row else "inactive",
            shortfall_to_8_specimens=eval_row["shortfall_to_8_specimens"] if eval_row else "",
            shortfall_to_12_specimens=eval_row["shortfall_to_12_specimens"] if eval_row else "",
        ))

    fold_rows = build_loso_folds(candidates) + build_loho_folds(candidates)
    write_table(tables / f"p04r3_specimen_haplotype_map{suffix}.csv", SPECIMEN_HAPLOTYPE_MAP_FIELDS, mapping_rows)
    write_table(tables / f"p04r3_boundary_decisions{suffix}.csv", BOUNDARY_DECISION_FIELDS, boundary_rows)
    write_table(tables / f"p04r3_comparison{suffix}.csv", P04R3_COMPARISON_FIELDS, comparison_rows)
    write_table(tables / f"p04r3_evaluation_folds{suffix}.csv", EVALUATION_FOLD_FIELDS, fold_rows)
    if suffix == "":
        write_table(tables / "p04_final_specimen_haplotype_map.csv", SPECIMEN_HAPLOTYPE_MAP_FIELDS, mapping_rows)
    return comparison_rows


def plot_qc(candidates: list[Candidate], summary: list[dict], figures: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    figures.mkdir(parents=True, exist_ok=True)
    scope_by_species = {item.species: item.benchmark_scope for item in candidates}
    names = [row["species"] for row in summary]
    short = [
        f"{name[0]}. {name.split()[1]}"
        + (" (inactive)" if scope_by_species.get(name) != "active" else "")
        for name in names
    ]
    ids = list(range(len(names)))
    fig, ax = plt.subplots(figsize=(8.5, 4.4), layout="constrained")
    ax.barh(ids, [row["raw_records"] for row in summary], color="#d5e3e8", label="Raw records")
    colors = ["#147d78" if scope_by_species.get(name) == "active" else "#9aa8b4" for name in names]
    ax.barh(ids, [row["accepted"] for row in summary], color=colors, label="Accepted (teal = active)")
    ax.set(yticks=ids, yticklabels=short, xlabel="GenBank records", title="Raw and accepted candidates across archive")
    ax.invert_yaxis()
    ax.legend(loc="lower right")
    fig.savefig(figures / "p04_raw_vs_accepted.png", dpi=160)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8.5, 4.4), layout="constrained")
    for index, name in enumerate(names):
        counts = Counter(len(item.sequence) for item in candidates if item.species == name and item.interval)
        color = "#147d78" if scope_by_species.get(name) == "active" else "#9aa8b4"
        ax.scatter(list(counts), [index] * len(counts), s=[18 + 12 * n for n in counts.values()], color=color)
    ax.set(yticks=ids, yticklabels=short, xlabel="Extracted ITS length (bp)",
           title="Bounded full-ITS intervals by species · marker area scales with count")
    ax.invert_yaxis()
    ax.grid(axis="x", alpha=.25)
    fig.savefig(figures / "p04_extracted_its_lengths.png", dpi=160)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8.5, 4.4), layout="constrained")
    reasons = Counter(reason for item in candidates if item.status != "accepted" for reason in item.reasons)
    entries = reasons.most_common(7)
    ax.barh([name.replace("_", " ") for name, _ in entries], [count for _, count in entries], color="#546c84")
    ax.invert_yaxis()
    ax.set(xlabel="Records (one record can have several reasons)", title="Most frequent QC exclusions and holds")
    fig.savefig(figures / "p04_qc_reasons.png", dpi=160)
    plt.close(fig)


def plot_final_dataset(final_summary: list[dict], figures: Path) -> None:
    """Plot verified biological specimens, unique ITS haplotypes, and LOSO barcode composition."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    figures.mkdir(parents=True, exist_ok=True)
    species = [row["species"] for row in final_summary]
    labels = [f"{name[0]}. {name.split()[1]} ({row['category']})" for name, row in zip(species, final_summary)]
    y = list(range(len(species)))
    height = 0.34

    known = [int(row["loso_known_barcode"]) for row in final_summary]
    unseen = [int(row["loso_unseen_barcode"]) for row in final_summary]
    haplotypes = [int(row["unique_haplotypes"]) for row in final_summary]

    fig, ax = plt.subplots(figsize=(8.8, 4.6), layout="constrained")
    ax.axvspan(PROVISIONAL_SPECIMEN_TARGET_MIN, PROVISIONAL_SPECIMEN_TARGET_MAX,
               color="#edf5f4", alpha=0.85, zorder=0, label="Planning target (8–12 specimens)")
    ax.barh([pos - height / 2 for pos in y], known, height=height, color="#147d78",
            label="Verified specimens (LOSO known barcode)")
    ax.barh([pos - height / 2 for pos in y], unseen, left=known, height=height, color="#56b4a9",
            label="Verified specimens (LOSO unseen barcode)")
    ax.barh([pos + height / 2 for pos in y], haplotypes, height=height, color="#de9f54",
            label="Unique ITS haplotypes (LOHO diversity)")
    ax.set(yticks=y, yticklabels=labels, xlabel="Count per active species", xlim=(0, 26),
           title="Final five-species benchmark: verified specimens and ITS haplotype diversity")
    ax.invert_yaxis()
    ax.grid(axis="x", alpha=0.25)
    ax.legend(loc="upper right", fontsize=8.5)
    fig.savefig(figures / "p04_final_dataset_composition.png", dpi=160)
    plt.close(fig)


def plot_partitions(summary: list[dict], figures: Path) -> None:
    import matplotlib.pyplot as plt

    species = sorted({row["species"] for row in summary})
    short = [f"{name[0]}. {name.split()[1]}" for name in species]
    counts = {(row["species"], row["split"]): row["records"] for row in summary}
    fig, ax = plt.subplots(figsize=(8, 4), layout="constrained")
    left = [0] * len(species)
    for split, color in zip(PARTITIONS, ("#147d78", "#de9f54", "#546c84")):
        sizes = [counts[name, split] for name in species]
        ax.barh(short, sizes, left=left, label=split.capitalize(), color=color)
        left = [before + size for before, size in zip(left, sizes)]
    ax.set(xlabel="Independent analysis units", title="Benchmark partition sizes")
    ax.legend()
    fig.savefig(figures / "p04_partition_counts.png", dpi=160)
    plt.close(fig)
