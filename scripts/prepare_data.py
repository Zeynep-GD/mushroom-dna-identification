"""Run candidate collection or local ITS quality control from the repository root."""

import argparse
import json
from collections import Counter
from pathlib import Path

from config import DATA_DIR, NCBI_RAW_DIR, RAW_DATA_DIR, TABLES_DIR, UNITE_RAW_DIR
from src.data.download_sequences import (
    ACCESSION, MANIFEST_FIELDS, SUMMARY_FIELDS, UNITE_FIELDS, CollectionError,
    add_replacements, annotate_unite, atomic_write, candidate_exclusions, collect_species,
    configure_entrez, group_counts, load_manifest, load_species, make_selection, read_table, write_table,
)


def arguments() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--pilot", action="store_true", help="Run a bounded pilot from the species catalog (default).")
    modes.add_argument("--approved", action="store_true",
                       help="Confirm both students approved the updated main catalog and reviewed the pilot.")
    modes.add_argument("--preprocess", action="store_true", help="Audit the verified P03 archive offline.")
    modes.add_argument("--split", action="store_true", help="Check group counts before team approval of publication.")
    modes.add_argument("--compare-markers", action="store_true", help="Audit full ITS and ITS2 separately.")
    modes.add_argument("--supplement", action="store_true", help="Collect a targeted, separately archived batch.")
    modes.add_argument("--export-itsx", type=Path, metavar="FASTA", help="Export the checked raw archive for ITSx.")
    parser.add_argument("--itsx-prefix", type=Path, help="Import a completed ITSx run in preprocessing or splitting.")
    parser.add_argument("--marker", choices=("full", "its2"), help="Marker for audit or supplementary collection.")
    parser.add_argument("--include-supplement", action="store_true", help="Audit or export verified supplementary records too.")
    parser.add_argument("--species", metavar="BINOMIAL", help="Collect only the named catalog species.")
    parser.add_argument("--max-per-species", type=int, metavar="N",
                        help="Maximum candidate accessions per species (pilot 6, approved 50).")
    parser.add_argument("--extended", action="store_true", help="Also search broader ribosomal title terms.")
    parser.add_argument("--resume", action="store_true", help="Reuse matching saved accession selections.")
    return parser


def load_plans(path: Path) -> dict:
    if not path.exists():
        return {}
    try:
        plans = json.loads(path.read_text(encoding="utf-8"))
        if not isinstance(plans, dict):
            raise ValueError
        for plan in plans.values():
            accessions = plan["accessions"]
            queries = plan["queries"]
            replacements = plan.get("replacements", [])
            if (not isinstance(accessions, list) or not isinstance(replacements, list)
                    or len(accessions + replacements) != len(set(accessions + replacements))
                    or any(not isinstance(acc, str) or not ACCESSION.fullmatch(acc)
                           for acc in accessions + replacements)
                    or len(replacements) > len(candidate_exclusions(accessions))
                    or candidate_exclusions(replacements)
                    or not isinstance(plan.get("exclusions", {}), dict)
                    or not isinstance(plan["search_date"], str)
                    or not {"primary", "both_spacer"} <= queries.keys()
                    or any(not isinstance(query["count"], int) or not isinstance(query["query"], str)
                           for query in queries.values())):
                raise ValueError
    except (ValueError, KeyError, TypeError, AttributeError):
        raise CollectionError("Invalid collection_plan.json. Preserve it for review before proceeding.") from None
    return plans


def main(argv: list[str] | None = None) -> int:
    parser = arguments()
    args = parser.parse_args(argv)
    audit_mode = args.preprocess or args.split or args.compare_markers
    if args.itsx_prefix and not audit_mode:
        parser.error("--itsx-prefix requires an offline audit.")
    if args.include_supplement and not (audit_mode or args.export_itsx):
        parser.error("--include-supplement requires an offline audit or ITSx export.")
    if args.marker and (args.compare_markers or not (audit_mode or args.supplement)):
        parser.error("--marker applies to a single-marker audit or supplementary collection.")
    marker = args.marker or "full"
    if args.supplement:
        from src.data.supplementary_collection import collect_supplement

        if args.extended:
            parser.error("Supplementary collection uses its saved targeted queries.")
        try:
            rows = collect_supplement(DATA_DIR, marker, args.species,
                                      20 if args.max_per_species is None else args.max_per_species)
        except (CollectionError, OSError, ValueError) as error:
            parser.exit(2, f"Supplementary collection: {error}\n")
        for row in rows:
            print(f"{row['species']}: {row['selected']} selected, {row['retrieved']} new, "
                  f"{row['cached']} cached, {row['failed']} failed.")
        return int(any(row["failed"] for row in rows))
    if audit_mode or args.export_itsx:
        if args.species or args.extended or args.resume or args.max_per_species is not None:
            parser.error("Collection options do not apply to offline preprocessing or splitting.")
        from config import FIGURES_DIR, PROCESSED_DATA_DIR
        from src.data.dataset_split import split_dataset
        from src.data.itsx import export_fasta
        from src.data.preprocessing import APPROVED_CATEGORIES, audit_archive, read_archive, read_supplement
        from src.data.preprocessing_report import write_p04r3_reports, write_recovery_reports, write_reports

        try:
            plans = load_plans(NCBI_RAW_DIR / "collection_plan.json")
            records = read_archive(DATA_DIR, plans)
            if args.include_supplement:
                records.extend(read_supplement(DATA_DIR, records))
            if args.export_itsx:
                if args.export_itsx.suffix.lower() not in {".fa", ".fasta"} or args.export_itsx.exists():
                    raise CollectionError("Choose a new .fa or .fasta file for the ITSx export.")
                export_fasta(records, args.export_itsx)
                return 0
            if args.include_supplement and not args.itsx_prefix:
                raise CollectionError("Specify --itsx-prefix for a new ITSx run over the combined archive.")
            saved = TABLES_DIR.parent / "itsx" / "p04r"
            prefix = args.itsx_prefix or (saved if saved.with_suffix(".summary.txt").exists() else None)
            audits = {}
            for selected_marker in (("full", "its2") if args.compare_markers else (marker,)):
                candidates = audit_archive(DATA_DIR, plans, prefix, selected_marker, records)
                audits[selected_marker] = candidates
                summary = write_reports(candidates, PROCESSED_DATA_DIR, TABLES_DIR, FIGURES_DIR,
                                        marker=selected_marker, supplementary=args.include_supplement)
                for row in summary:
                    print(f"{selected_marker} | {row['species']}: {row['accepted']} accepted, "
                          f"{row['independent_analysis_units']} legacy groups.")
                if selected_marker == "full" and not args.include_supplement:
                    p04r3 = write_p04r3_reports(candidates, TABLES_DIR)
                    for row in p04r3:
                        print(f"p04r3 | {row['species']}: {row['p04r3_verified_specimens']} verified specimens, "
                              f"{row['p04r3_unique_accepted_haplotypes']} haplotypes, "
                              f"LOSO={row['loso_eligible_specimens']} ({row['loso_feasible']}), "
                              f"LOHO={row['loho_eligible_specimens']} ({row['loho_feasible']}).")
            if args.compare_markers:
                write_recovery_reports(audits, TABLES_DIR)
            if args.split:
                expected = set(APPROVED_CATEGORIES)
                split_dataset(candidates, expected)
                raise CollectionError("Counts meet the minimum. Dataset publication awaits team approval of marker, scope and evaluation.")
        except (CollectionError, OSError, ValueError) as error:
            parser.exit(2, f"Preprocessing: {error}\n")
        return 0
    limit = args.max_per_species if args.max_per_species is not None else (50 if args.approved else 6)
    if limit < 1 or (not args.approved and limit > 10):
        parser.error("Use a positive candidate limit, at most 10 per species in the pilot.")
    scope = "approved" if args.approved else "pilot"
    manifest_path = RAW_DATA_DIR / "manifest.csv"
    summary_path = TABLES_DIR / "data_collection_summary.csv"
    plans_path = NCBI_RAW_DIR / "collection_plan.json"
    evidence_path = TABLES_DIR / "inspected_accessions.csv"
    unite_path = UNITE_RAW_DIR / "verification.csv"
    try:
        catalog = load_species(DATA_DIR / "species.csv")
        species = catalog
        if args.species:
            species = [item for item in species if item.name == args.species]
            if not species:
                raise CollectionError("Species is absent from the selected catalog.")
        manifest = load_manifest(manifest_path)
        plans = load_plans(plans_path)
        summaries = {(row["scope"], row["species"]): row for row in read_table(summary_path, SUMMARY_FIELDS)
                     } if summary_path.exists() else {}
        unite = read_table(unite_path, UNITE_FIELDS) if unite_path.exists() else []
        if args.approved:
            for item in catalog:
                previous = summaries.get(("pilot", item.name), {})
                if (previous.get("run_status") != "searched"
                        or int(previous["retrieved"]) + int(previous["cached"]) == 0):
                    raise CollectionError("Expanded collection requires a successful pilot for every catalog species.")
        configure_entrez()
    except (CollectionError, OSError, ValueError) as error:
        parser.exit(2, f"Collection setup: {error}\n")

    if not manifest_path.exists():
        write_table(manifest_path, MANIFEST_FIELDS, [])
    incomplete = False
    for item in species:
        print(f"{scope.capitalize()} collection for {item.name}, up to {limit} candidates.")
        key = f"{scope}|{item.name}|{limit}|{args.extended}"
        plan = None
        records = []
        counts = Counter()
        selected = []
        run_status = "searched"
        notes = "Counts refer to the selected accessions in this run."
        try:
            plan = plans.get(key) if args.resume else None
            if plan is not None and len(plan["accessions"]) > limit:
                raise CollectionError("Saved selection exceeds the requested candidate limit.")
            if plan is None:
                plan = make_selection(item, limit, evidence_path, args.extended)
                plans[key] = plan
                atomic_write(plans_path, json.dumps(plans, indent=2) + "\n")
            excluded = {acc: reason for acc, reason in candidate_exclusions(plan["accessions"]).items()
                        if acc not in manifest and not (NCBI_RAW_DIR / f"{acc}.gb").exists()}
            if excluded:
                plan.setdefault("exclusions", {}).update(excluded)
                atomic_write(plans_path, json.dumps(plans, indent=2) + "\n")
                try:
                    add_replacements(plan, item, limit, set(manifest), len(excluded))
                except CollectionError as error:
                    notes += f" Replacement search failed: {error}"
                    print(f"{item.name}: {notes}")
                atomic_write(plans_path, json.dumps(plans, indent=2) + "\n")
            selected = [acc for acc in plan["accessions"] if acc not in excluded]
            replacements = plan.get("replacements", [])[:len(excluded)]
            selected.extend(replacements)
            if excluded:
                notes += f" {len(excluded)} original project master(s) excluded, {len(replacements)} replacement(s) selected."
            records, counts = collect_species(item, selected, NCBI_RAW_DIR, manifest_path, manifest)
            if records:
                annotate_unite(records, unite)
                write_table(manifest_path, MANIFEST_FIELDS, (manifest[key] for key in sorted(manifest)))
        except KeyboardInterrupt:
            print("Collection interrupted. Resume with the same options and --resume.")
            return 130
        except (CollectionError, OSError, UnicodeError) as error:
            run_status = "collection_error"
            notes = str(error)
            print(f"{item.name}: {error}")
        if counts["failed"]:
            run_status = "download_failures"
        elif plan is not None and not selected and run_status == "searched":
            run_status = "no_candidates"
        elif plan is not None and len(selected) < len(plan["accessions"]) and run_status == "searched":
            run_status = "short_selection"
        incomplete |= run_status != "searched"
        regions = Counter(row["region"] for row in records)
        queries = plan["queries"] if plan else {}
        usable = sum(row["region"] == "likely_complete" and row["preliminary_status"] != "manual_review"
                     for row in records)
        notes += f" {usable} likely complete without manual-review flags. Independence remains provisional."
        summaries[(scope, item.name)] = dict(
            scope=scope, species=item.name, run_status=run_status,
            search_date=plan["search_date"] if plan else "",
            primary_hits=queries.get("primary", {}).get("count", ""),
            both_spacer_hits=queries.get("both_spacer", {}).get("count", ""),
            expanded_hits=queries.get("expanded", {}).get("count", ""),
            unique_candidates=len(selected) if plan else "",
            retrieved=counts["retrieved"], cached=counts["cached"], failed=counts["failed"],
            likely_complete=regions["likely_complete"], partial=regions["partial"],
            uncertain=regions["uncertain"],
            manual_review=sum(row["preliminary_status"] == "manual_review" for row in records),
            unite_verification_links=len({row["source_url"] for row in unite if row["species"] == item.name}),
            unite_sequences_added=0, notes=notes,
            **group_counts(records),
        )
        write_table(summary_path, SUMMARY_FIELDS, (summaries[k] for k in sorted(summaries)))
    return int(incomplete)


if __name__ == "__main__":
    raise SystemExit(main())
