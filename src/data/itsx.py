"""Export the verified archive and import official ITSx 1.1.3 results offline."""

import re
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import reverse_complement
from Bio.SeqRecord import SeqRecord

from src.data.download_sequences import CollectionError, atomic_write
from src.data.preprocessing import Interval, normalize

REGION_FILES = ("full", "ITS1", "5_8S", "ITS2")
POSITION_REGIONS = ("ITS1", "5.8S", "ITS2")
PROFILE_REGIONS = ("SSU", *POSITION_REGIONS, "LSU")


def export_fasta(records: list[tuple[dict[str, str], SeqRecord]], output: Path) -> None:
    atomic_write(output, "".join(f">{record.id}\n{normalize(str(record.seq))}\n" for _, record in records))


def read_itsx(prefix: Path, sequences: dict[str, str], marker: str = "full"
              ) -> dict[str, tuple[Interval | None, str, tuple[str, ...]]]:
    """Verify full ITS or an ITS2 flanked by adjacent 5.8S and LSU profile calls."""
    if marker not in {"full", "its2"}:
        raise CollectionError(f"Unknown ITS marker: {marker}.")
    def output(suffix: str) -> Path:
        return prefix.with_name(f"{prefix.name}.{suffix}")

    summary = output("summary.txt").read_text(encoding="utf-8")
    count = re.search(r"Number of sequences in input file:\s*(\d+)", summary)
    if not count or int(count[1]) != len(sequences) or "ITSx run finished" not in summary:
        raise CollectionError("ITSx summary does not show a completed run for the full archive.")

    fasta = {}
    for name in REGION_FILES:
        entries = {}
        for record in SeqIO.parse(output(f"{name}.fasta"), "fasta"):
            if record.id not in sequences or record.id in entries or not record.seq:
                raise CollectionError(f"Unknown, duplicate or empty ITSx {name} record: {record.id}.")
            entries[record.id] = normalize(str(record.seq))
        fasta[name] = entries

    positions = {}
    for line in output("positions.txt").read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        accession, *columns = line.split("\t")
        if accession not in sequences or accession in positions:
            raise CollectionError(f"Unknown or duplicate ITSx position row: {accession}.")
        if not columns or columns[0] != f"{len(sequences[accession])} bp.":
            raise CollectionError(f"{accession}: ITSx reported input length differs from the raw archive.")
        positions[accession] = columns
    if set().union(*(entries.keys() for entries in fasta.values())) - positions.keys():
        raise CollectionError("An ITSx FASTA entry has no corresponding positions row.")

    result = {}
    for accession, raw in sequences.items():
        columns = positions.get(accession, [])
        parts = tuple(marker for marker, name in zip(POSITION_REGIONS, REGION_FILES[1:])
                      if accession in fasta[name])
        if not columns:
            result[accession] = (None, "not_detected", parts)
            continue
        if any("chimeric!" in column.casefold() for column in columns):
            result[accession] = (None, "possible_chimera", parts)
            continue
        if marker == "full" and accession not in fasta["full"]:
            result[accession] = (None, "no_complete_profile", parts)
            continue
        if marker == "its2" and accession not in fasta["ITS2"]:
            result[accession] = (None, "no_complete_profile", parts)
            continue
        profile_regions = PROFILE_REGIONS if marker == "full" else ("5.8S", "ITS2", "LSU")
        component_files = REGION_FILES[1:] if marker == "full" else ("5_8S", "ITS2")
        spans = []
        for region in profile_regions:
            fields = [column for column in columns if column.startswith(f"{region}:")]
            match = re.fullmatch(r"[^:]+: (\d+)-(\d+)", fields[0]) if len(fields) == 1 else None
            if match:
                spans.append((int(match[1]) - 1, int(match[2])))
        if (len(spans) != len(profile_regions) or any(not 0 <= start < end <= len(raw) for start, end in spans)
                or any(left[1] != right[0] for left, right in zip(spans, spans[1:]))
                or any(accession not in fasta[name] for name in component_files)):
            result[accession] = (None, "inconsistent_profile_outputs", parts)
            continue

        middle = spans[1:-1] if marker == "full" else spans[:-1]
        start = middle[0][0] if marker == "full" else middle[-1][0]
        end = middle[-1][1]
        possible = []
        for strand, oriented in ((1, raw), (-1, str(reverse_complement(raw)))):
            # ITSx 1.1.3 can include the first LSU base in the full FASTA.
            # Accept only that exact overhang, with every component still verified.
            full = fasta["full"].get(accession, "")
            lsu_overhang = marker == "full" and len(full) == end - start + 1 and full == oriented[start:end + 1]
            if ((marker == "its2" or full == oriented[start:end] or lsu_overhang)
                    and all(oriented[a:b] == fasta[name][accession]
                            for (a, b), name in zip(middle, component_files))):
                lo, hi = (start, end) if strand == 1 else (len(raw) - end, len(raw) - start)
                flank_lo, flank_hi = ((spans[0][0], spans[-1][1]) if strand == 1
                                      else (len(raw) - spans[-1][1], len(raw) - spans[0][0]))
                evidence = (f"ITSx positions {start + 1}–{end} and all three component FASTAs match the raw bases."
                            if marker == "full" else
                            f"ITSx ITS2 {start + 1}–{end} matches raw bases between adjacent 5.8S and LSU calls.")
                if lsu_overhang:
                    evidence += " Full FASTA has one extra, verified LSU base outside the interval."
                possible.append(Interval(lo, hi, strand, "itsx_profile", evidence, flank_lo, flank_hi))
        result[accession] = ((possible[0], "complete", parts) if len(possible) == 1
                             else (None, "inconsistent_profile_outputs", parts))
    return result
