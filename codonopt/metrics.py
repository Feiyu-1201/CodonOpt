"""Sequence metrics: CAI, GC content and windows, restriction sites, homopolymers."""

from __future__ import annotations

import math
from collections import Counter
from dataclasses import dataclass, field

from .codon_tables import STANDARD_CODE, CodonTable
from .constraints import Enzyme, gc_penalty, homopolymer_penalty, scan_sites

EPS = 1e-6


def gc_content(seq: str) -> float:
    if not seq:
        return 0.0
    return sum(1 for b in seq.upper() if b in "GC") / len(seq)


def gc_windows(seq: str, window_nt: int = 90, step_nt: int = 30) -> list[dict]:
    """Sliding-window GC content.  Windows are 1-based inclusive in the output."""
    n = len(seq)
    if n == 0:
        return []
    if window_nt <= 0 or step_nt <= 0:
        raise ValueError("window_nt and step_nt must be positive")
    if n <= window_nt:
        return [{"start": 1, "end": n, "gc": gc_content(seq)}]
    starts = list(range(0, n - window_nt + 1, step_nt))
    if starts[-1] != n - window_nt:
        starts.append(n - window_nt)
    out = []
    for start in starts:
        window = seq[start:start + window_nt]
        out.append({"start": start + 1, "end": start + window_nt, "gc": gc_content(window)})
    return out


def cai(cds: str, table: CodonTable) -> float:
    """Codon Adaptation Index (Sharp & Li, 1987).

    Met, Trp and stop codons are excluded because they have a single codon.
    Relative adaptiveness is clamped at 1e-6 to keep the geometric mean finite.
    """
    weights = table.relative_adaptiveness
    logs = []
    for i in range(0, len(cds), 3):
        codon = cds[i:i + 3]
        aa = STANDARD_CODE.get(codon)
        if aa is None:
            raise ValueError(f"invalid codon '{codon}' at position {i // 3 + 1}")
        if aa in "MW*":
            continue
        logs.append(math.log(max(weights[codon], EPS)))
    if not logs:
        return 1.0
    return math.exp(sum(logs) / len(logs))


def longest_homopolymer(seq: str) -> tuple[str, int, int]:
    """Return (base, length, 1-based start) of the longest homopolymer run."""
    best_base, best_len, best_start = "", 0, 0
    i = 0
    n = len(seq)
    while i < n:
        j = i + 1
        while j < n and seq[j] == seq[i]:
            j += 1
        if j - i > best_len:
            best_base, best_len, best_start = seq[i], j - i, i + 1
        i = j
    return best_base, best_len, best_start


def homopolymer_runs(seq: str, min_length: int = 2) -> list[dict]:
    runs = []
    i = 0
    n = len(seq)
    while i < n:
        j = i + 1
        while j < n and seq[j] == seq[i]:
            j += 1
        if j - i >= min_length:
            runs.append({"base": seq[i], "start": i + 1, "length": j - i})
        i = j
    return runs


@dataclass
class SequenceMetrics:
    cai: float
    gc: float
    gc_windows: list[dict]
    gc_window_min: float
    gc_window_max: float
    gc_window_violations: int
    site_hits: list[dict]
    site_counts: dict[str, int]
    site_total: int
    longest_homopolymer: int
    longest_homopolymer_base: str
    longest_homopolymer_start: int
    homopolymer_excess: int
    homopolymer_runs: list[dict] = field(default_factory=list)

    def as_dict(self) -> dict:
        return {
            "cai": self.cai,
            "gc": self.gc,
            "gc_window_min": self.gc_window_min,
            "gc_window_max": self.gc_window_max,
            "gc_window_violations": self.gc_window_violations,
            "gc_windows": self.gc_windows,
            "restriction_sites_total": self.site_total,
            "restriction_sites": self.site_hits,
            "restriction_site_counts": self.site_counts,
            "longest_homopolymer": self.longest_homopolymer,
            "longest_homopolymer_base": self.longest_homopolymer_base,
            "longest_homopolymer_start": self.longest_homopolymer_start,
            "homopolymer_excess": self.homopolymer_excess,
            "homopolymer_runs": self.homopolymer_runs,
        }


def evaluate_sequence(cds: str, table: CodonTable, enzymes: list[Enzyme],
                      gc_low: float = 0.40, gc_high: float = 0.60,
                      max_homopolymer: int = 5, window_nt: int = 90,
                      step_nt: int = 30) -> SequenceMetrics:
    cds = cds.upper()
    windows = gc_windows(cds, window_nt, step_nt)
    hits = scan_sites(cds, enzymes)
    counts = Counter(h["enzyme"] for h in hits)
    hp_excess, hp_longest = homopolymer_penalty(cds, max_homopolymer)
    base, length, start = longest_homopolymer(cds)
    gc = gc_content(cds)
    return SequenceMetrics(
        cai=cai(cds, table),
        gc=gc,
        gc_windows=windows,
        gc_window_min=min((w["gc"] for w in windows), default=gc),
        gc_window_max=max((w["gc"] for w in windows), default=gc),
        gc_window_violations=sum(1 for w in windows if w["gc"] < gc_low or w["gc"] > gc_high),
        site_hits=hits,
        site_counts=dict(sorted(counts.items())),
        site_total=len(hits),
        longest_homopolymer=hp_longest,
        longest_homopolymer_base=base,
        longest_homopolymer_start=start,
        homopolymer_excess=int(hp_excess),
        homopolymer_runs=homopolymer_runs(cds, min_length=min(max_homopolymer + 1, 6)),
    )
