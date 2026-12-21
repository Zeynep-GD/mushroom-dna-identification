"""Run local MAFFT and validate its specimen-level FASTA output."""

import os
import re
import shutil
import subprocess
from io import StringIO
from pathlib import Path

from Bio import SeqIO

ALIGNED_DNA = frozenset("ACGTRYSWKMBDHVN-")
MAFFT_OPTIONS = ("--auto", "--nuc", "--thread", "1", "--inputorder")


def resolve_mafft(executable: str | None = None) -> Path:
    """Resolve an explicit launcher, MAFFT_EXE, or a MAFFT command on PATH."""
    configured = executable or os.environ.get("MAFFT_EXE")
    for candidate in ([configured] if configured else ["mafft", "mafft.bat"]):
        path = Path(candidate).expanduser()
        if path.is_file():
            return path.resolve()
        found = shutil.which(str(path))
        if found:
            return Path(found).resolve()
    raise FileNotFoundError(
        f"MAFFT launcher not found ({configured or 'PATH'}). "
        "Install MAFFT and pass --mafft or set MAFFT_EXE."
    )


def _run_mafft(
    executable: Path, arguments: list[str], timeout: float
) -> subprocess.CompletedProcess[str]:
    command = [str(executable), *arguments]
    cwd = None
    if os.name == "nt" and executable.suffix.lower() in {".bat", ".cmd"}:
        # cmd interprets metacharacters even when called with shell=False.
        if not re.fullmatch(r"[a-zA-Z0-9_.-]+", executable.name) or any(
            re.search(r'[%!&|<>^()"\r\n]', argument) for argument in arguments
        ):
            raise ValueError("MAFFT batch launcher or input path contains cmd metacharacters.")
        command = [os.environ.get("COMSPEC", "cmd.exe"), "/d", "/v:off", "/c",
                   # The explicit ".\\" keeps this working when Windows is told not to
                   # search the current folder (NoDefaultCurrentDirectoryInExePath).
                   f".\\{executable.name}", *arguments]
        cwd = executable.parent
    try:
        result = subprocess.run(
            command, cwd=cwd, capture_output=True, encoding="utf-8", errors="replace",
            stdin=subprocess.DEVNULL, timeout=timeout, check=False,
        )
    except subprocess.TimeoutExpired as error:
        raise RuntimeError(f"MAFFT timed out after {timeout:g} seconds.") from error
    except OSError as error:
        raise RuntimeError(f"Could not launch MAFFT ({executable}): {error}") from error
    if result.returncode:
        diagnostic = (result.stderr.strip() or result.stdout.strip())[-2400:]
        raise RuntimeError(f"MAFFT exited with code {result.returncode}. {diagnostic}")
    return result


def mafft_version(executable: Path, timeout: float = 30) -> str:
    """Return the version reported by the selected executable."""
    result = _run_mafft(executable, ["--version"], timeout)
    match = re.search(r"\bv?7\.\d+[^\r\n]*", result.stdout + "\n" + result.stderr)
    if not match:
        raise RuntimeError("MAFFT did not report a recognizable version.")
    return match.group().strip()


def run_mafft(
    input_fasta: Path, executable: Path, timeout: float = 300
) -> subprocess.CompletedProcess[str]:
    """Align one FASTA using MAFFT's automatic nucleotide strategy."""
    return _run_mafft(executable, [*MAFFT_OPTIONS, str(input_fasta.resolve())], timeout)


def validate_alignment(text: str, expected: dict[str, str]) -> dict[str, str]:
    """Parse aligned FASTA, verify each ungapped sequence, and restore expected ID order."""
    aligned = {}
    for item in SeqIO.parse(StringIO(text.lstrip()), "fasta"):
        if item.id in aligned:
            raise ValueError(f"Duplicate aligned sequence ID: {item.id}")
        sequence = str(item.seq).upper()
        if not sequence or set(sequence) - ALIGNED_DNA:
            raise ValueError(f"Invalid aligned DNA for {item.id}.")
        aligned[item.id] = sequence
    missing = sorted(expected.keys() - aligned.keys())
    extra = sorted(aligned.keys() - expected.keys())
    if missing or extra:
        raise ValueError(f"Aligned FASTA IDs differ from input. Missing {missing}. Extra {extra}.")
    if len({len(sequence) for sequence in aligned.values()}) != 1:
        raise ValueError("Aligned sequences must have one common nonzero length.")
    for sequence_id, original in expected.items():
        if aligned[sequence_id].replace("-", "") != original.upper():
            raise ValueError(f"Ungapped aligned sequence changed for {sequence_id}.")
    return {sequence_id: aligned[sequence_id] for sequence_id in expected}
