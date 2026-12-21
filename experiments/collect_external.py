"""Download and quality-check the independent evaluation records (evaluation v2).

Sends only species names and accessions to NCBI. Run from the repository root:

    python -m experiments.collect_external

The accepted records are frozen in data/external/manifest.csv, so running it again
is only needed to build a new set; NCBI results change over time.
"""

import csv
import hashlib
import re
import time
import urllib.parse
import urllib.request
from datetime import date
from io import StringIO

from Bio import SeqIO

import config

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
TOOL = "mushroom-its-eval"
OUTPUT = config.DATA_DIR / "external"
KNOWN = ("Agaricus bisporus", "Agaricus xanthodermus", "Amanita phalloides",
         "Lentinula edodes", "Pleurotus ostreatus")
OUTSIDE = ("Agaricus campestris", "Agaricus arvensis", "Agaricus subrufescens",
           "Amanita virosa", "Amanita pantherina", "Amanita verna", "Pleurotus eryngii",
           "Pleurotus pulmonarius", "Lentinula boryana", "Lentinula novae-zelandiae",
           "Galerina marginata", "Boletus edulis")
FIELDS = ("accession", "species", "group", "specimen", "title", "publication", "extraction",
          "record_length", "its_start_0based", "its_end_exclusive", "reverse_complemented",
          "length_bp", "sequence", "file_sha256", "retrieved_at", "source_url")


def request(script: str, **parameters) -> str:
    time.sleep(0.4)  # NCBI allows three requests per second without a key.
    url = EUTILS + script + "?" + urllib.parse.urlencode({**parameters, "tool": TOOL})
    with urllib.request.urlopen(url, timeout=60) as response:
        return response.read().decode("utf-8")


def seen_in_project() -> tuple[set[str], set[str]]:
    """Accessions and specimen vouchers that appear anywhere in the earlier project files."""
    accessions, vouchers = set(), set()
    pattern = re.compile(r"\b(?:[A-Z]{2}\d{6}|[A-Z]\d{5}|N[RC]_\d{6})(?:\.\d+)?\b")
    for root in (config.DATA_DIR, config.RESULTS_DIR, config.PROJECT_ROOT / "docs"):
        for path in root.rglob("*"):
            if not path.is_file() or OUTPUT in path.parents:
                continue
            if path.suffix.lower() in {".csv", ".json", ".md", ".fasta", ".gb", ".txt", ".tsv", ".nwk"}:
                text = path.read_text(encoding="utf-8", errors="replace")
                accessions.update(match.split(".")[0] for match in pattern.findall(text))
            if path.suffix.lower() == ".gb":
                for value in re.findall(r'/(?:specimen_voucher|strain|isolate|culture_collection)="([^"]+)"', text):
                    vouchers.add(normalise(value))
    return accessions, vouchers


def normalise(voucher: str) -> str:
    return re.sub(r"[^a-z0-9]", "", voucher.lower())


def interval(record) -> tuple[int, int, str] | None:
    """The ITS1-ITS2 span from annotation, otherwise from the flanking rRNA motifs."""
    spans = {}
    for feature in record.features:
        text = " ".join(feature.qualifiers.get("product", []) + feature.qualifiers.get("note", [])).lower()
        for name, key in (("internal transcribed spacer 1", "its1"), ("internal transcribed spacer 2", "its2")):
            if text.strip() == name:
                spans[key] = (int(feature.location.start), int(feature.location.end))
    if len(spans) == 2 and spans["its1"][0] < spans["its2"][0]:
        return spans["its1"][0], spans["its2"][1], "annotation"
    sequence = str(record.seq).upper()
    start = sequence.find("ATCATTA")
    end = sequence.find("TTGACCTC", start + 300)
    if start >= 0 and end >= 0:
        return start + len("ATCATTA"), end, "rRNA motifs"
    return None


def check(record, species: str, vouchers: set[str]) -> tuple[dict | None, str]:
    source = next((f.qualifiers for f in record.features if f.type == "source"), {})
    if record.annotations.get("organism") != species:
        return None, "organism name differs"
    title = record.description
    if "internal transcribed spacer" not in title.lower() or "unverified" in title.lower():
        return None, "title"
    names = [value for key in ("specimen_voucher", "strain", "isolate", "culture_collection")
             for value in source.get(key, [])]
    if not names:
        return None, "no specimen voucher, strain or isolate"
    if any(normalise(name) in vouchers for name in names):
        return None, "specimen already in the project"
    found = interval(record)
    if found is None:
        return None, "ITS boundaries not found"
    start, end, method = found
    sequence = str(record.seq).upper()[start:end]
    if not 450 <= len(sequence) <= 900:
        return None, f"ITS length {len(sequence)}"
    if set(sequence) - set("ACGT"):
        return None, "ambiguous bases"
    references = record.annotations.get("references", [])
    return {
        "specimen": "; ".join(names), "title": title,
        "publication": references[0].title if references else "",
        "extraction": method, "record_length": len(record.seq),
        "its_start_0based": start, "its_end_exclusive": end,
        "reverse_complemented": "no", "length_bp": len(sequence), "sequence": sequence,
    }, "accepted"


def main() -> None:
    (OUTPUT / "raw").mkdir(parents=True, exist_ok=True)
    seen, vouchers = seen_in_project()
    accepted, skipped = [], []
    for group, names, quota in (("known", KNOWN, 8), ("outside", OUTSIDE, 5)):
        for species in names:
            term = f'"{species}"[Organism] AND internal transcribed spacer[Title] AND 400:1500[SLEN]'
            found = request("esearch.fcgi", db="nuccore", term=term, retmax=600)
            identifiers = re.findall(r"<Id>(\d+)</Id>", found)
            taken = 0
            for offset in range(0, len(identifiers), 20):
                if taken >= quota:
                    break
                batch = request("efetch.fcgi", db="nuccore", id=",".join(identifiers[offset:offset + 20]),
                                rettype="gb", retmode="text")
                for block in (part for part in batch.split("\n//") if "LOCUS" in part):
                    text = block.lstrip("\n") + "\n//\n"
                    record = SeqIO.read(StringIO(text), "genbank")
                    if record.id.split(".")[0] in seen:
                        skipped.append((record.id, species, "accession already in the project"))
                        continue
                    row, reason = check(record, species, vouchers)
                    if row is None:
                        skipped.append((record.id, species, reason))
                        continue
                    if taken >= quota:
                        break
                    taken += 1
                    vouchers.update(normalise(name) for name in row["specimen"].split("; "))
                    raw = OUTPUT / "raw" / f"{record.id}.gb"
                    raw.write_bytes(text.encode("utf-8"))
                    accepted.append({
                        "accession": record.id, "species": species, "group": group, **row,
                        "file_sha256": hashlib.sha256(raw.read_bytes()).hexdigest(),
                        "retrieved_at": date.today().isoformat(),
                        "source_url": f"https://www.ncbi.nlm.nih.gov/nuccore/{record.id}",
                    })
            print(f"{group:8} {species:28} accepted {taken}/{quota} of {len(identifiers)} hits")
    with open(OUTPUT / "manifest.csv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(accepted)
    with open(OUTPUT / "skipped.csv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(("accession", "species", "reason"))
        writer.writerows(skipped)
    print(f"{len(accepted)} records accepted, {len(skipped)} skipped")


if __name__ == "__main__":
    main()
