"""Reading, validating and writing protein sequences."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

from .codon_tables import AMINO_ACIDS, STANDARD_CODE


class SequenceError(ValueError):
    """Raised for malformed or non-standard protein input."""


@dataclass(frozen=True)
class ProteinRecord:
    name: str
    description: str
    sequence: str

    @property
    def length(self) -> int:
        return len(self.sequence)


def _clean_sequence(raw: str, source: str) -> str:
    seq = re.sub(r"\s+", "", raw).upper()
    if seq.endswith("*"):
        seq = seq[:-1]
    if not seq:
        raise SequenceError(f"empty protein sequence in {source}")
    bad = sorted(set(seq) - set(AMINO_ACIDS))
    if bad:
        positions = [i + 1 for i, ch in enumerate(seq) if ch not in AMINO_ACIDS][:5]
        raise SequenceError(
            f"non-standard residue(s) {', '.join(bad)} in {source} at position(s) {positions}; "
            "only the 20 standard amino acids are supported"
        )
    return seq


def parse_fasta(text: str, source: str = "<text>") -> list[ProteinRecord]:
    """Parse FASTA or plain protein text.

    FASTA input may contain multiple records.  Plain text (no '>') is treated as
    one sequence; whitespace and a single trailing stop '*' are ignored.
    """
    text = text.replace("\r\n", "\n").replace("\r", "\n").strip()
    if not text:
        raise SequenceError(f"empty input: {source}")
    records: list[ProteinRecord] = []
    if text.startswith(">") or "\n>" in text:
        header: str | None = None
        chunks: list[str] = []
        for line in text.split("\n"):
            if line.startswith(">"):
                if header is not None:
                    records.append(_make_record(header, "".join(chunks), source))
                header = line[1:].strip()
                chunks = []
            elif line.strip():
                if header is None:
                    raise SequenceError(f"sequence data before first FASTA header in {source}")
                chunks.append(line.strip())
        if header is not None:
            records.append(_make_record(header, "".join(chunks), source))
    else:
        records.append(ProteinRecord(name=Path(source).stem if source != "<text>" else "input",
                                     description="plain text input", sequence=_clean_sequence(text, source)))
    if not records:
        raise SequenceError(f"no protein records found in {source}")
    return records


def _make_record(header: str, raw: str, source: str) -> ProteinRecord:
    parts = header.split(maxsplit=1)
    name = parts[0] if parts else "protein"
    description = parts[1] if len(parts) > 1 else ""
    return ProteinRecord(name=name, description=description, sequence=_clean_sequence(raw, f"{source}:{name}"))


def read_proteins(path: str | Path) -> list[ProteinRecord]:
    path = Path(path)
    if not path.exists():
        raise SequenceError(f"input file not found: {path}")
    return parse_fasta(path.read_text(encoding="utf-8"), source=str(path))


def format_fasta(records: list[ProteinRecord]) -> str:
    out = []
    for rec in records:
        out.append(f">{rec.name} {rec.description}".rstrip())
        for i in range(0, len(rec.sequence), 60):
            out.append(rec.sequence[i:i + 60])
    return "\n".join(out) + "\n"


def write_fasta(records: list[ProteinRecord], path: str | Path) -> None:
    Path(path).write_text(format_fasta(records), encoding="utf-8")


def translate(cds: str) -> str:
    """Translate a DNA coding sequence with the standard genetic code."""
    cds = cds.upper()
    if len(cds) % 3:
        raise SequenceError(f"CDS length {len(cds)} is not a multiple of 3")
    protein = []
    for i in range(0, len(cds), 3):
        codon = cds[i:i + 3]
        try:
            aa = STANDARD_CODE[codon]
        except KeyError as exc:
            raise SequenceError(f"invalid codon '{codon}' at nucleotide {i + 1}") from exc
        if aa == "*":
            raise SequenceError(f"internal stop codon '{codon}' at nucleotide {i + 1}")
        protein.append(aa)
    return "".join(protein)
