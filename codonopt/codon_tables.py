"""Built-in codon usage tables and the standard genetic code.

The three tables shipped with CodonOpt were downloaded from the Kazusa Codon
Usage Database (Nakamura et al., 2000) on 2026-12-09.  Each CSV keeps the
original per-thousand frequencies and counts, and starts with comment lines
recording the source URL, GenBank release and download date.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from functools import lru_cache
from importlib.resources import files
from typing import Mapping

STANDARD_CODE: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
AA_NAMES = {
    "A": "Ala", "C": "Cys", "D": "Asp", "E": "Glu", "F": "Phe",
    "G": "Gly", "H": "His", "I": "Ile", "K": "Lys", "L": "Leu",
    "M": "Met", "N": "Asn", "P": "Pro", "Q": "Gln", "R": "Arg",
    "S": "Ser", "T": "Thr", "V": "Val", "W": "Trp", "Y": "Tyr",
}

AA_CODONS: dict[str, list[str]] = {}
for _codon, _aa in STANDARD_CODE.items():
    AA_CODONS.setdefault(_aa, []).append(_codon)

STOP_CODONS = tuple(AA_CODONS["*"])
SENSE_CODONS = tuple(c for c in STANDARD_CODE if STANDARD_CODE[c] != "*")


@dataclass(frozen=True)
class HostInfo:
    key: str
    species: str
    taxid: str
    label: str


HOST_INFO: dict[str, HostInfo] = {
    "e_coli": HostInfo("e_coli", "Escherichia coli", "37762", "E. coli"),
    "s_cerevisiae": HostInfo("s_cerevisiae", "Saccharomyces cerevisiae", "4932", "S. cerevisiae"),
    "h_sapiens": HostInfo("h_sapiens", "Homo sapiens", "9606", "H. sapiens"),
}


class CodonTableError(ValueError):
    """Raised when a codon usage table is missing, malformed or inconsistent."""


@dataclass(frozen=True)
class CodonTable:
    host: str
    species: str
    taxid: str
    n_cds: int
    n_codons: int
    source: str
    fetched_at: str
    url: str
    fractions: Mapping[str, float]
    per_thousand: Mapping[str, float]
    counts: Mapping[str, int]

    def codons_for(self, amino_acid: str) -> tuple[str, ...]:
        return tuple(c for c in AA_CODONS[amino_acid])

    def frequency(self, codon: str) -> float:
        return self.fractions[codon]

    def optimal_codon(self, amino_acid: str) -> str:
        return max(self.codons_for(amino_acid), key=lambda c: (self.fractions[c], c))

    @property
    def relative_adaptiveness(self) -> dict[str, float]:
        """Sharp & Li (1987) relative adaptiveness w_ij = f_ij / max_j(f_ij)."""
        weights: dict[str, float] = {}
        for aa in AMINO_ACIDS:
            codons = self.codons_for(aa)
            top = max(self.fractions[c] for c in codons)
            for codon in codons:
                weights[codon] = self.fractions[codon] / top if top > 0 else 0.0
        return weights

    @property
    def gc_at_optimal(self) -> float:
        seq = "".join(self.optimal_codon(aa) for aa in AMINO_ACIDS)
        return sum(1 for b in seq if b in "GC") / len(seq)


@lru_cache(maxsize=None)
def load_table(host: str) -> CodonTable:
    """Load a bundled Kazusa table by host key."""
    if host not in HOST_INFO:
        raise CodonTableError(f"unknown host '{host}'; choose from {', '.join(HOST_INFO)}")
    info = HOST_INFO[host]
    resource = files("codonopt").joinpath(f"data/codon_tables/{host}.csv")
    if not resource.is_file():
        raise CodonTableError(f"bundled codon table not found: {resource}")
    raw_lines = resource.read_text(encoding="utf-8").splitlines()
    comments: dict[str, str] = {}
    data_lines: list[str] = []
    for line in raw_lines:
        if line.startswith("#"):
            body = line[1:].strip()
            if ":" in body:
                key, value = body.split(":", 1)
                comments[key.strip()] = value.strip()
        elif line.strip():
            data_lines.append(line)
    rows = list(csv.DictReader(data_lines))
    if len(rows) != 64:
        raise CodonTableError(f"{host}.csv must contain 64 codons, found {len(rows)}")
    fractions = {r["codon"].strip().upper(): float(r["fraction"]) for r in rows}
    per_thousand = {r["codon"].strip().upper(): float(r["per_thousand"]) for r in rows}
    counts = {r["codon"].strip().upper(): int(r["count"]) for r in rows}
    if set(fractions) != set(STANDARD_CODE):
        missing = set(STANDARD_CODE) - set(fractions)
        extra = set(fractions) - set(STANDARD_CODE)
        raise CodonTableError(f"{host}.csv codon set mismatch; missing={sorted(missing)}, extra={sorted(extra)}")
    # Kazusa prints fractions rounded to two decimals (e.g. Ile may sum to 0.99),
    # so recompute frequencies from the exact integer codon counts.
    for aa in AMINO_ACIDS:
        aa_counts = sum(counts[c] for c in AA_CODONS[aa])
        if aa_counts:
            for codon in AA_CODONS[aa]:
                fractions[codon] = counts[codon] / aa_counts
        total = sum(fractions[c] for c in AA_CODONS[aa])
        if abs(total - 1.0) > 1e-6:
            raise CodonTableError(f"{host}: fractions for {aa} sum to {total:.6f}, expected 1")
    species = comments.get("organism", info.species)
    m = __import__("re").search(r"\(.*?(\d+)\)", species)
    taxid = m.group(1) if m else info.taxid
    n_cds = int(comments.get("cds_count", "0")) if comments.get("cds_count", "").isdigit() else 0
    if not n_cds:
        m2 = __import__("re").search(r"(\d+) CDS", comments.get("genbank_release", ""))
        n_cds = int(m2.group(1)) if m2 else 0
    m3 = __import__("re").search(r"([\d,]+) codons", comments.get("genbank_release", ""))
    n_codons = int(m3.group(1).replace(",", "")) if m3 else sum(counts.values())
    return CodonTable(
        host=host,
        species=species.split("(")[0].strip(),
        taxid=taxid,
        n_cds=n_cds,
        n_codons=n_codons,
        source=comments.get("source", "Kazusa Codon Usage Database"),
        fetched_at=comments.get("fetched_at", "unknown"),
        url=comments.get("url", ""),
        fractions=fractions,
        per_thousand=per_thousand,
        counts=counts,
    )


def list_hosts() -> list[str]:
    return list(HOST_INFO)
