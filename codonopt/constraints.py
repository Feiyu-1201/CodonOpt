"""Restriction-enzyme definitions, site scanning and constraint penalties."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Enzyme:
    name: str
    site: str
    note: str = ""

    @property
    def reverse_complement(self) -> str:
        return _revcomp(self.site)

    @property
    def is_palindromic(self) -> bool:
        return self.site == self.reverse_complement


DEFAULT_ENZYMES: dict[str, Enzyme] = {
    "EcoRI": Enzyme("EcoRI", "GAATTC", "G^AATTC"),
    "BamHI": Enzyme("BamHI", "GGATCC", "G^GATCC"),
    "HindIII": Enzyme("HindIII", "AAGCTT", "A^AGCTT"),
    "NotI": Enzyme("NotI", "GCGGCCGC", "GC^GGCCGC"),
    "XbaI": Enzyme("XbaI", "TCTAGA", "T^CTAGA"),
    "XhoI": Enzyme("XhoI", "CTCGAG", "C^TCGAG"),
    "SalI": Enzyme("SalI", "GTCGAC", "G^TCGAC"),
    "PstI": Enzyme("PstI", "CTGCAG", "CTGCA^G"),
    "KpnI": Enzyme("KpnI", "GGTACC", "GGTAC^C"),
    "SacI": Enzyme("SacI", "GAGCTC", "GAGCT^C"),
    "NdeI": Enzyme("NdeI", "CATATG", "CA^TATG"),
    "NheI": Enzyme("NheI", "GCTAGC", "G^CTAGC"),
    "BglII": Enzyme("BglII", "AGATCT", "A^GATCT"),
    "SmaI": Enzyme("SmaI", "CCCGGG", "CCC^GGG"),
}


class ConstraintError(ValueError):
    """Raised for unknown enzymes or invalid constraint parameters."""


def _revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def resolve_enzymes(names: list[str] | tuple[str, ...] | None) -> list[Enzyme]:
    """Resolve enzyme names (case-insensitive) to definitions."""
    if names is None:
        return list(DEFAULT_ENZYMES.values())
    resolved: list[Enzyme] = []
    seen: set[str] = set()
    lookup = {k.lower(): v for k, v in DEFAULT_ENZYMES.items()}
    for raw in names:
        for token in str(raw).replace(";", ",").split(","):
            name = token.strip()
            if not name:
                continue
            enzyme = lookup.get(name.lower())
            if enzyme is None:
                raise ConstraintError(
                    f"unknown restriction enzyme '{name}'; available: {', '.join(DEFAULT_ENZYMES)}"
                )
            if enzyme.name not in seen:
                resolved.append(enzyme)
                seen.add(enzyme.name)
    return resolved


def scan_sites(seq: str, enzymes: list[Enzyme] | tuple[Enzyme, ...], min_position: int = 0,
               max_position: int | None = None) -> list[dict]:
    """Scan both strands for enzyme recognition sites (1-based positions)."""
    seq = seq.upper()
    upper = len(seq) if max_position is None else min(len(seq), max_position)
    hits: list[dict] = []
    for enzyme in enzymes:
        patterns = [(enzyme.site, "+")]
        if not enzyme.is_palindromic:
            patterns.append((enzyme.reverse_complement, "-"))
        for pattern, strand in patterns:
            start = seq.find(pattern, min_position, upper)
            while start != -1:
                if start + len(pattern) <= upper:
                    hits.append({"enzyme": enzyme.name, "position": start + 1, "strand": strand,
                                 "site": pattern})
                start = seq.find(pattern, start + 1, upper)
    hits.sort(key=lambda h: (h["position"], h["enzyme"], h["strand"]))
    return hits


def gc_penalty(gc: float, low: float, high: float, scale: float = 0.01) -> float:
    """Smooth quadratic penalty for GC content outside [low, high]."""
    violation = max(0.0, low - gc, gc - high)
    return (violation / scale) ** 2


def homopolymer_penalty(seq: str, max_length: int) -> tuple[float, int]:
    """Return (excess-base penalty, longest run length)."""
    excess = 0
    longest = 0
    i = 0
    n = len(seq)
    while i < n:
        j = i + 1
        while j < n and seq[j] == seq[i]:
            j += 1
        run = j - i
        longest = max(longest, run)
        excess += max(0, run - max_length)
        i = j
    return float(excess), longest
