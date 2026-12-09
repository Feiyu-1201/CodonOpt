"""Multi-objective codon optimization with simulated annealing and constraint repair."""

from __future__ import annotations

import math
import random
import time
from dataclasses import dataclass

from .codon_tables import AA_CODONS, AMINO_ACIDS, HOST_INFO, CodonTable, load_table
from .constraints import Enzyme, homopolymer_penalty, resolve_enzymes, scan_sites
from .metrics import SequenceMetrics, cai, evaluate_sequence, gc_content, gc_windows, homopolymer_runs
from .seqio import translate

PENALTY_WEIGHTS = {
    "gc": 4.0,
    "window": 2.0,
    "site": 4.0,
    "homopolymer": 2.0,
}

PROFILE_WEIGHTS = {
    "cai_only": {"gc": 0.0, "window": 0.0, "site": 0.0, "homopolymer": 0.0},
    "gc": {"gc": 4.0, "window": 2.0, "site": 0.0, "homopolymer": 0.0},
    "gc_re": {"gc": 4.0, "window": 2.0, "site": 4.0, "homopolymer": 0.0},
    "full": {"gc": 4.0, "window": 2.0, "site": 4.0, "homopolymer": 2.0},
}

GC_WINDOW_SCALE = 0.02
GC_GLOBAL_SCALE = 0.01


class OptimizationError(ValueError):
    """Raised for invalid optimization parameters."""


@dataclass(frozen=True)
class OptimizationConfig:
    host: str = "e_coli"
    method: str = "full"
    profile: str = "full"
    gc_low: float = 0.40
    gc_high: float = 0.60
    enzymes: tuple[str, ...] | None = None
    max_homopolymer: int = 5
    seed: int = 42
    iterations: int = 8000
    window_nt: int = 90
    step_nt: int = 30
    history_every: int = 50
    repair_rounds: int = 6
    repair: bool = True

    def validate(self) -> None:
        if self.method not in {"full", "naive"}:
            raise OptimizationError("method must be 'full' or 'naive'")
        if self.profile not in PROFILE_WEIGHTS:
            raise OptimizationError(f"unknown profile '{self.profile}'")
        if not (0.0 <= self.gc_low < self.gc_high <= 1.0):
            raise OptimizationError("require 0 <= gc_low < gc_high <= 1")
        if self.max_homopolymer < 1:
            raise OptimizationError("max_homopolymer must be >= 1")
        if self.iterations < 1 and self.method == "full":
            raise OptimizationError("iterations must be >= 1")
        if self.window_nt < 3 or self.step_nt < 1:
            raise OptimizationError("invalid GC window parameters")


@dataclass
class OptimizationResult:
    name: str
    protein: str
    cds: str
    host: str
    method: str
    profile: str
    seed: int
    iterations: int
    runtime_s: float
    metrics: SequenceMetrics
    history: list[dict]
    config: OptimizationConfig
    table: CodonTable
    initial_score: float
    final_score: float
    initial_metrics: dict
    repair_moves: int = 0
    constraints_satisfied: bool = False

    def summary_row(self) -> dict:
        m = self.metrics
        return {
            "name": self.name,
            "protein_length": len(self.protein),
            "cds_length": len(self.cds),
            "host": self.host,
            "method": self.method,
            "profile": self.profile,
            "seed": self.seed,
            "iterations": self.iterations,
            "runtime_s": round(self.runtime_s, 4),
            "cai": round(m.cai, 6),
            "gc": round(m.gc, 6),
            "gc_in_range": int(self.config.gc_low <= m.gc <= self.config.gc_high),
            "gc_window_min": round(m.gc_window_min, 6),
            "gc_window_max": round(m.gc_window_max, 6),
            "gc_window_violations": m.gc_window_violations,
            "restriction_sites_total": m.site_total,
            "restriction_site_types": len(m.site_counts),
            "restriction_sites_detail": ";".join(
                f"{k}:{v}" for k, v in m.site_counts.items()
            ),
            "longest_homopolymer": m.longest_homopolymer,
            "homopolymer_ok": int(m.longest_homopolymer <= self.config.max_homopolymer),
            "initial_score": round(self.initial_score, 6),
            "final_score": round(self.final_score, 6),
            "repair_moves": self.repair_moves,
            "constraints_satisfied": int(self.constraints_satisfied),
        }


def _weighted_choice(rng: random.Random, codons: list[str], weights: list[float]) -> str:
    return rng.choices(codons, weights=weights, k=1)[0]


def naive_cds(protein: str, table: CodonTable) -> str:
    """Naive frequency method: always use the most frequent codon per amino acid."""
    codons = []
    for aa in protein:
        if aa not in AMINO_ACIDS:
            raise OptimizationError(f"invalid amino acid '{aa}'")
        codons.append(table.optimal_codon(aa))
    return "".join(codons)


def _log_weight(codon: str, weights: dict[str, float]) -> float:
    return math.log(max(weights[codon], 1e-6))


class _State:
    """Mutable optimization state with incremental metric updates."""

    def __init__(self, protein: str, table: CodonTable, enzymes: list[Enzyme],
                 config: OptimizationConfig, rng: random.Random):
        self.protein = protein
        self.table = table
        self.enzymes = enzymes
        self.config = config
        self.rng = rng
        self.weights = table.relative_adaptiveness
        self.profile_weights = PROFILE_WEIGHTS[config.profile]
        self.max_site_len = max((len(e.site) for e in enzymes), default=6)
        self.codons: list[str] = []
        for aa in protein:
            choices = AA_CODONS[aa]
            if len(choices) == 1:
                self.codons.append(choices[0])
            else:
                probs = [table.fractions[c] for c in choices]
                self.codons.append(_weighted_choice(rng, list(choices), probs))
        self.n = len(self.codons)
        self.dna = "".join(self.codons)
        self.gc_count = sum(1 for b in self.dna if b in "GC")
        windows = gc_windows(self.dna, config.window_nt, config.step_nt)
        self.window_starts = [w["start"] - 1 for w in windows]
        self.window_lengths = [w["end"] - w["start"] for w in windows]
        self.window_gc = [sum(1 for b in self.dna[s:s + length] if b in "GC")
                          for s, length in zip(self.window_starts, self.window_lengths)]
        self.window_pen = sum(
            self._window_pen(g / length) for g, length in zip(self.window_gc, self.window_lengths)
        )
        self.site_positions: dict[str, list[tuple[int, str]]] = {}
        self.site_counts: dict[str, int] = {}
        for enzyme in enzymes:
            positions: list[tuple[int, str]] = []
            patterns = [(enzyme.site, "+")]
            if not enzyme.is_palindromic:
                patterns.append((enzyme.reverse_complement, "-"))
            for pattern, strand in patterns:
                start = self.dna.find(pattern)
                while start != -1:
                    positions.append((start, strand))
                    start = self.dna.find(pattern, start + 1)
            self.site_positions[enzyme.name] = positions
            self.site_counts[enzyme.name] = len(positions)
        self.site_total = sum(self.site_counts.values())
        self.hp_excess = int(homopolymer_penalty(self.dna, config.max_homopolymer)[0])
        self.cai_n = sum(1 for aa in protein if aa not in "MW")
        self.cai_logsum = sum(_log_weight(c, self.weights) for aa, c in zip(protein, self.codons) if aa not in "MW")
        self.score = self.compute_score()

    def _window_pen(self, gc: float) -> float:
        violation = max(0.0, self.config.gc_low - gc, gc - self.config.gc_high)
        return (violation / GC_WINDOW_SCALE) ** 2

    @property
    def cai(self) -> float:
        if self.cai_n == 0:
            return 1.0
        return math.exp(self.cai_logsum / self.cai_n)

    @property
    def gc(self) -> float:
        return self.gc_count / len(self.dna) if self.dna else 0.0

    def score_components(self) -> dict:
        w = self.profile_weights
        gc_pen = max(0.0, self.config.gc_low - self.gc, self.gc - self.config.gc_high) ** 2 / GC_GLOBAL_SCALE ** 2
        return {
            "cai": self.cai,
            "gc_penalty": gc_pen,
            "window_penalty": self.window_pen,
            "site_penalty": self.site_total,
            "homopolymer_penalty": self.hp_excess,
            "objective": (self.cai - w["gc"] * gc_pen - w["window"] * self.window_pen
                          - w["site"] * self.site_total - w["homopolymer"] * self.hp_excess),
        }

    def compute_score(self) -> float:
        return self.score_components()["objective"]

    def _codon_gc(self, codon: str) -> int:
        return sum(1 for b in codon if b in "GC")

    def _old_local_sites(self, i: int) -> dict[str, int]:
        lo = max(0, 3 * i - self.max_site_len + 1)
        hi = 3 * i + 3
        counts = {}
        for enzyme in self.enzymes:
            counts[enzyme.name] = sum(1 for start, _ in self.site_positions[enzyme.name] if lo <= start < hi)
        return counts

    def _new_local_hits(self, seq: str, i: int) -> dict[str, list[tuple[int, str]]]:
        lo = max(0, 3 * i - self.max_site_len + 1)
        hi = 3 * i + 3
        found: dict[str, list[tuple[int, str]]] = {e.name: [] for e in self.enzymes}
        for enzyme in self.enzymes:
            patterns = [(enzyme.site, "+")]
            if not enzyme.is_palindromic:
                patterns.append((enzyme.reverse_complement, "-"))
            for pattern, strand in patterns:
                start = seq.find(pattern, lo, hi + len(pattern) - 1)
                while start != -1 and start < hi:
                    found[enzyme.name].append((start, strand))
                    start = seq.find(pattern, start + 1, hi + len(pattern) - 1)
        return found

    def delta(self, i: int, new_codon: str) -> float:
        old_codon = self.codons[i]
        if new_codon == old_codon:
            return 0.0
        old_log = _log_weight(old_codon, self.weights)
        new_log = _log_weight(new_codon, self.weights)
        d_cai = (new_log - old_log) / self.cai_n if self.cai_n else 0.0
        d_gc = self._codon_gc(new_codon) - self._codon_gc(old_codon)

        old_gc = self.gc_count / len(self.dna)
        new_gc = (self.gc_count + d_gc) / len(self.dna)
        d_gc_pen = ((max(0.0, self.config.gc_low - new_gc, new_gc - self.config.gc_high) ** 2
                     - max(0.0, self.config.gc_low - old_gc, old_gc - self.config.gc_high) ** 2)
                    / GC_GLOBAL_SCALE ** 2)

        d_window = 0.0
        pos = 3 * i
        for idx, start in enumerate(self.window_starts):
            length = self.window_lengths[idx]
            if start <= pos + 2 and start + length > pos:
                d_here = 0
                for offset in range(3):
                    p = pos + offset
                    if start <= p < start + length:
                        d_here += (1 if new_codon[offset] in "GC" else 0) - (1 if old_codon[offset] in "GC" else 0)
                if d_here:
                    old_pen = self._window_pen(self.window_gc[idx] / length)
                    new_pen = self._window_pen((self.window_gc[idx] + d_here) / length)
                    d_window += new_pen - old_pen

        old_sites = self._old_local_sites(i)
        seq = self.dna[:pos] + new_codon + self.dna[pos + 3:]
        new_hits = self._new_local_hits(seq, i)
        d_sites = sum(len(new_hits[e.name]) - old_sites[e.name] for e in self.enzymes)

        pad = self.config.max_homopolymer * 2 + 6
        lo = max(0, pos - pad)
        hi = min(len(self.dna), pos + 3 + pad)
        old_hp = int(homopolymer_penalty(self.dna[lo:hi], self.config.max_homopolymer)[0])
        new_hp = int(homopolymer_penalty(seq[lo:hi], self.config.max_homopolymer)[0])
        d_hp = new_hp - old_hp

        w = self.profile_weights
        return (d_cai - w["gc"] * d_gc_pen - w["window"] * d_window
                - w["site"] * d_sites - w["homopolymer"] * d_hp)

    def apply(self, i: int, new_codon: str) -> None:
        old_codon = self.codons[i]
        if new_codon == old_codon:
            return
        pos = 3 * i
        old_sites = self._old_local_sites(i)
        new_seq = self.dna[:pos] + new_codon + self.dna[pos + 3:]
        new_hits = self._new_local_hits(new_seq, i)
        pad = self.config.max_homopolymer * 2 + 6
        lo = max(0, pos - pad)
        hi = min(len(self.dna), pos + 3 + pad)
        old_hp = int(homopolymer_penalty(self.dna[lo:hi], self.config.max_homopolymer)[0])

        self.codons[i] = new_codon
        self.dna = new_seq
        self.gc_count += self._codon_gc(new_codon) - self._codon_gc(old_codon)

        for idx, start in enumerate(self.window_starts):
            length = self.window_lengths[idx]
            if start <= pos + 2 and start + length > pos:
                d_here = 0
                for offset in range(3):
                    p = pos + offset
                    if start <= p < start + length:
                        d_here += (1 if new_codon[offset] in "GC" else 0) - (1 if old_codon[offset] in "GC" else 0)
                if d_here:
                    old_pen = self._window_pen(self.window_gc[idx] / length)
                    self.window_gc[idx] += d_here
                    self.window_pen += self._window_pen(self.window_gc[idx] / length) - old_pen

        for enzyme in self.enzymes:
            positions = self.site_positions[enzyme.name]
            kept = [(s, strand) for s, strand in positions if not (pos + 1 - self.max_site_len <= s < pos + 3)]
            kept.extend(new_hits[enzyme.name])
            kept.sort()
            self.site_positions[enzyme.name] = kept
            self.site_counts[enzyme.name] = len(kept)
        self.site_total = sum(self.site_counts.values())

        new_hp = int(homopolymer_penalty(self.dna[lo:hi], self.config.max_homopolymer)[0])
        self.hp_excess += new_hp - old_hp

        if self.protein[i] not in "MW":
            self.cai_logsum += _log_weight(new_codon, self.weights) - _log_weight(old_codon, self.weights)
        self.score = self.compute_score()

    def _hp_excess_full(self) -> int:
        return int(homopolymer_penalty(self.dna, self.config.max_homopolymer)[0])


def _score_cds(cds: str, table: CodonTable, enzymes: list[Enzyme], config: OptimizationConfig) -> float:
    gc = gc_content(cds)
    hits = len(scan_sites(cds, enzymes))
    hp_excess = int(homopolymer_penalty(cds, config.max_homopolymer)[0])
    window_values = [w["gc"] for w in gc_windows(cds, config.window_nt, config.step_nt)]
    win_pen = sum(max(0.0, config.gc_low - g, g - config.gc_high) ** 2 / GC_WINDOW_SCALE ** 2
                  for g in window_values)
    gc_pen = max(0.0, config.gc_low - gc, gc - config.gc_high) ** 2 / GC_GLOBAL_SCALE ** 2
    w = PROFILE_WEIGHTS[config.profile]
    return (cai(cds, table) - w["gc"] * gc_pen - w["window"] * win_pen
            - w["site"] * hits - w["homopolymer"] * hp_excess)


def _repair(codons: list[str], protein: str, table: CodonTable, enzymes: list[Enzyme],
            config: OptimizationConfig, rng: random.Random, max_rounds: int) -> tuple[list[str], int]:
    """Greedy local repair of remaining constraint violations."""
    codons = list(codons)
    moves = 0
    for _ in range(max_rounds):
        cds = "".join(codons)
        hits = scan_sites(cds, enzymes)
        hp_excess, hp_longest = homopolymer_penalty(cds, config.max_homopolymer)
        gc = gc_content(cds)
        windows = gc_windows(cds, config.window_nt, config.step_nt)
        win_viol = [w for w in windows if w["gc"] < config.gc_low or w["gc"] > config.gc_high]
        if not hits and hp_excess == 0 and config.gc_low <= gc <= config.gc_high and not win_viol:
            break

        candidate_positions: set[int] = set()
        for hit in hits:
            start0 = hit["position"] - 1
            for p in range(start0 // 3, min(len(codons), (start0 + 5) // 3 + 1)):
                candidate_positions.add(p)
        for run in homopolymer_runs(cds, config.max_homopolymer + 1):
            start0 = run["start"] - 1
            for p in range(start0 // 3, min(len(codons), (start0 + run["length"] - 1) // 3 + 1)):
                candidate_positions.add(p)
        if config.gc_low > gc or gc > config.gc_high or win_viol:
            if win_viol:
                for w in windows:
                    if w["gc"] < config.gc_low or w["gc"] > config.gc_high:
                        for p in range((w["start"] - 1) // 3, min(len(codons), (w["end"] - 1) // 3 + 1)):
                            candidate_positions.add(p)
            else:
                candidate_positions.update(rng.sample(range(len(codons)), min(60, len(codons))))

        current_score = _score_cds(cds, table, enzymes, config)
        best_score = current_score
        best_move: tuple[int, str] | None = None
        for p in sorted(candidate_positions):
            aa = protein[p]
            alternatives = [c for c in AA_CODONS[aa] if c != codons[p]]
            if not alternatives:
                continue
            for alt in alternatives:
                trial = list(codons)
                trial[p] = alt
                score = _score_cds("".join(trial), table, enzymes, config)
                if score > best_score + 1e-9:
                    best_score = score
                    best_move = (p, alt)
        if best_move is None:
            break
        codons[best_move[0]] = best_move[1]
        moves += 1
    return codons, moves


def optimize(protein: str, config: OptimizationConfig | None = None, name: str = "protein") -> OptimizationResult:
    """Optimize a protein sequence for a host codon usage table."""
    config = config or OptimizationConfig()
    config.validate()
    if not protein or any(aa not in AMINO_ACIDS for aa in protein):
        raise OptimizationError("protein must contain only the 20 standard amino acids")
    if config.host not in HOST_INFO:
        raise OptimizationError(f"unknown host '{config.host}'; choose from {', '.join(HOST_INFO)}")
    table = load_table(config.host)
    enzymes = resolve_enzymes(list(config.enzymes) if config.enzymes is not None else None)
    rng = random.Random(config.seed)
    start = time.perf_counter()

    if config.method == "naive":
        cds = naive_cds(protein, table)
        metrics = evaluate_sequence(cds, table, enzymes, config.gc_low, config.gc_high,
                                    config.max_homopolymer, config.window_nt, config.step_nt)
        runtime = time.perf_counter() - start
        score = _score_cds(cds, table, enzymes, config)
        return OptimizationResult(
            name=name, protein=protein, cds=cds, host=config.host, method="naive",
            profile=config.profile, seed=config.seed, iterations=0, runtime_s=runtime,
            metrics=metrics, history=[], config=config, table=table,
            initial_score=score, final_score=score,
            initial_metrics=metrics.as_dict(),
            repair_moves=0,
            constraints_satisfied=(config.gc_low <= metrics.gc <= config.gc_high
                                   and metrics.site_total == 0
                                   and metrics.longest_homopolymer <= config.max_homopolymer
                                   and metrics.gc_window_violations == 0),
        )

    state = _State(protein, table, enzymes, config, rng)
    initial_score = state.score
    initial_metrics = evaluate_sequence(state.dna, table, enzymes, config.gc_low, config.gc_high,
                                        config.max_homopolymer, config.window_nt, config.step_nt)
    best_score = state.score
    best_codons = list(state.codons)
    history = []
    mutable = [i for i, aa in enumerate(protein) if len(AA_CODONS[aa]) > 1]
    if not mutable:
        # Nothing to optimize (e.g. poly-Met protein); still return valid output.
        pass
    t0, t1 = 0.05, 0.0008
    iterations = config.iterations
    for it in range(iterations):
        temp = t0 * (t1 / t0) ** (it / max(1, iterations - 1)) if iterations > 1 else t1
        if mutable:
            i = None
            if state.site_total > 0 and rng.random() < 0.45:
                enzyme = rng.choices(list(state.site_counts), weights=[max(1, state.site_counts[k]) for k in state.site_counts])[0]
                positions = state.site_positions[enzyme]
                if positions:
                    start0, _ = rng.choice(positions)
                    candidates = [p for p in range(start0 // 3, min(len(protein), (start0 + 5) // 3 + 1)) if len(AA_CODONS[protein[p]]) > 1]
                    if candidates:
                        i = rng.choice(candidates)
            if i is None:
                i = rng.choice(mutable)
            aa = protein[i]
            alternatives = [c for c in AA_CODONS[aa] if c != state.codons[i]]
            if alternatives:
                if rng.random() < 0.7:
                    probs = [table.fractions[c] for c in alternatives]
                    new_codon = _weighted_choice(rng, alternatives, probs)
                else:
                    new_codon = rng.choice(alternatives)
                delta = state.delta(i, new_codon)
                if delta >= 0 or rng.random() < math.exp(delta / temp):
                    state.apply(i, new_codon)
                    if state.score > best_score:
                        best_score = state.score
                        best_codons = list(state.codons)
        if it % 256 == 0:
            state.hp_excess = state._hp_excess_full()
            state.score = state.compute_score()
            if state.score > best_score:
                best_score = state.score
                best_codons = list(state.codons)
        if it % config.history_every == 0 or it == iterations - 1:
            history.append({
                "iteration": it + 1,
                "best_objective": round(best_score, 6),
                "current_cai": round(state.cai, 6),
                "current_gc": round(state.gc, 6),
                "current_sites": state.site_total,
                "current_hp_excess": state.hp_excess,
                "temperature": round(temp, 6),
            })

    if config.repair and config.profile == "full":
        codons, repair_moves = _repair(best_codons, protein, table, enzymes, config, rng, config.repair_rounds)
    else:
        codons, repair_moves = list(best_codons), 0
    cds = "".join(codons)
    if translate(cds) != protein:
        raise OptimizationError("internal error: optimized CDS does not translate to the input protein")
    metrics = evaluate_sequence(cds, table, enzymes, config.gc_low, config.gc_high,
                                config.max_homopolymer, config.window_nt, config.step_nt)
    runtime = time.perf_counter() - start
    final_score = _score_cds(cds, table, enzymes, config)
    satisfied = (config.gc_low <= metrics.gc <= config.gc_high
                 and metrics.site_total == 0
                 and metrics.longest_homopolymer <= config.max_homopolymer
                 and metrics.gc_window_violations == 0)
    return OptimizationResult(
        name=name, protein=protein, cds=cds, host=config.host, method="full",
        profile=config.profile, seed=config.seed, iterations=iterations, runtime_s=runtime,
        metrics=metrics, history=history, config=config, table=table,
        initial_score=initial_score, final_score=final_score,
        initial_metrics=initial_metrics.as_dict(), repair_moves=repair_moves,
        constraints_satisfied=satisfied,
    )
