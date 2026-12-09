"""Report generation for CodonOpt results (JSON, CSV, human-readable text)."""

from __future__ import annotations

import csv
import json
import platform
import sys
import time
from pathlib import Path

from . import __version__
from .optimizer import OptimizationResult

SCHEMA_VERSION = "1.0"


def _table_metadata(result: OptimizationResult) -> dict:
    t = result.table
    return {
        "host": t.host,
        "species": t.species,
        "taxid": t.taxid,
        "source": t.source,
        "source_url": t.url,
        "fetched_at": t.fetched_at,
        "n_cds": t.n_cds,
        "n_codons": t.n_codons,
    }


def result_to_dict(result: OptimizationResult) -> dict:
    cfg = result.config
    return {
        "schema_version": SCHEMA_VERSION,
        "tool": {"name": "CodonOpt", "version": __version__},
        "generated_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "sequence": {
            "name": result.name,
            "protein_length": len(result.protein),
            "cds_length": len(result.cds),
            "protein": result.protein,
            "cds": result.cds,
        },
        "run": {
            "host": result.host,
            "method": result.method,
            "profile": result.profile,
            "seed": result.seed,
            "iterations": result.iterations,
            "runtime_s": round(result.runtime_s, 4),
            "repair_moves": result.repair_moves,
            "initial_score": round(result.initial_score, 6),
            "final_score": round(result.final_score, 6),
            "constraints_satisfied": result.constraints_satisfied,
        },
        "parameters": {
            "gc_low": cfg.gc_low,
            "gc_high": cfg.gc_high,
            "forbidden_enzymes": [e for e in (cfg.enzymes or [])] or "default",
            "max_homopolymer": cfg.max_homopolymer,
            "gc_window_nt": cfg.window_nt,
            "gc_window_step_nt": cfg.step_nt,
        },
        "codon_table": _table_metadata(result),
        "metrics": result.metrics.as_dict(),
        "initial_metrics": {
            k: v for k, v in result.initial_metrics.items()
            if k not in {"gc_windows", "restriction_sites", "homopolymer_runs"}
        },
        "convergence": result.history,
        "environment": {
            "python": sys.version.split()[0],
            "platform": platform.platform(),
        },
    }


def write_json(result: OptimizationResult, path: str | Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(result_to_dict(result), indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return path


def write_text_report(result: OptimizationResult, path: str | Path) -> Path:
    m = result.metrics
    cfg = result.config
    lines = [
        "CodonOpt codon optimization report",
        "=" * 36,
        f"Sequence: {result.name} ({len(result.protein)} aa, {len(result.cds)} nt)",
        f"Host: {result.host} ({result.table.species})",
        f"Method: {result.method} / profile {result.profile} / seed {result.seed}",
        f"Algorithm budget: {result.iterations} iterations, repair moves {result.repair_moves}",
        f"Runtime: {result.runtime_s:.3f} s",
        f"Codon table: {result.table.source}, fetched {result.table.fetched_at}",
        "",
        "Metrics",
        "-------",
        f"CAI: {m.cai:.4f}",
        f"GC content: {m.gc * 100:.2f}% (target {cfg.gc_low * 100:.0f}-{cfg.gc_high * 100:.0f}%)",
        f"GC windows ({cfg.window_nt} nt): min {m.gc_window_min * 100:.2f}%, "
        f"max {m.gc_window_max * 100:.2f}%, outside target {m.gc_window_violations}",
        f"Forbidden restriction sites: {m.site_total}"
        + (f" ({', '.join(f'{k}={v}' for k, v in m.site_counts.items())})" if m.site_total else ""),
        f"Longest homopolymer: {m.longest_homopolymer_base} x {m.longest_homopolymer} "
        f"at position {m.longest_homopolymer_start} (limit {cfg.max_homopolymer})",
        f"Objective: {result.initial_score:.4f} -> {result.final_score:.4f}",
        f"Constraint satisfaction: {'PASS' if result.constraints_satisfied else 'FAIL'}",
        "",
        "Restriction site detail",
        "-----------------------",
    ]
    if m.site_hits:
        for hit in m.site_hits:
            lines.append(f"  {hit['enzyme']:8s} at {hit['position']:6d} ({hit['strand']}) {hit['site']}")
    else:
        lines.append("  none")
    lines += ["", "GC window profile (first 12)", "----------------------------"]
    for w in m.gc_windows[:12]:
        lines.append(f"  {w['start']:6d}-{w['end']:6d}: {w['gc'] * 100:6.2f}%")
    if len(m.gc_windows) > 12:
        lines.append(f"  ... {len(m.gc_windows) - 12} more windows in the JSON report")
    lines += ["", "Optimized CDS", "-------------"]
    for i in range(0, len(result.cds), 60):
        lines.append(result.cds[i:i + 60])
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


SUMMARY_FIELDS = [
    "run_id", "name", "protein_length", "cds_length", "host", "method", "profile", "seed",
    "iterations", "runtime_s", "cai", "gc", "gc_in_range", "gc_window_min", "gc_window_max",
    "gc_window_violations", "restriction_sites_total", "restriction_site_types",
    "restriction_sites_detail", "longest_homopolymer", "homopolymer_ok", "initial_score",
    "final_score", "repair_moves", "constraints_satisfied",
]


def write_summary_csv(rows: list[dict], path: str | Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=SUMMARY_FIELDS)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in SUMMARY_FIELDS})
    return path


def summary_row(result: OptimizationResult, run_id: str = "") -> dict:
    row = {"run_id": run_id}
    row.update(result.summary_row())
    return row
