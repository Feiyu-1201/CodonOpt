#!/usr/bin/env python3
"""Ablation study: isolate the contribution of each penalty term.

Profiles: cai_only (no constraints), gc (+ global/window GC), gc_re (+
restriction sites), full (+ homopolymers and repair).  Results are written to
results/ablation_results.csv and results/ablation_summary.json.
"""

from __future__ import annotations

import argparse
import csv
import json
import platform
import statistics
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from codonopt import __version__, optimize  # noqa: E402
from codonopt.optimizer import OptimizationConfig  # noqa: E402
from codonopt.report import summary_row  # noqa: E402
from codonopt.seqio import read_proteins  # noqa: E402

HOSTS = ["e_coli", "s_cerevisiae", "h_sapiens"]
PROTEINS = ["gfp", "insulin", "lysozyme", "albumin"]
PROFILES = ["cai_only", "gc", "gc_re", "full"]
SEEDS = [1, 2, 3]


def aggregate(rows: list[dict], key: str) -> dict:
    groups: dict[str, list[dict]] = {}
    for row in rows:
        groups.setdefault(row[key], []).append(row)
    out = {}
    for name, subset in groups.items():
        out[name] = {
            "runs": len(subset),
            "cai_mean": round(statistics.mean(r["cai"] for r in subset), 6),
            "cai_sd": round(statistics.pstdev([r["cai"] for r in subset]), 6),
            "gc_mean": round(statistics.mean(r["gc"] for r in subset), 6),
            "gc_in_range_rate": round(sum(r["gc_in_range"] for r in subset) / len(subset), 6),
            "restriction_sites_mean": round(statistics.mean(r["restriction_sites_total"] for r in subset), 4),
            "restriction_zero_rate": round(sum(1 for r in subset if r["restriction_sites_total"] == 0) / len(subset), 6),
            "homopolymer_ok_rate": round(sum(r["homopolymer_ok"] for r in subset) / len(subset), 6),
            "constraints_satisfied_rate": round(sum(r["constraints_satisfied"] for r in subset) / len(subset), 6),
            "runtime_s_mean": round(statistics.mean(r["runtime_s"] for r in subset), 4),
        }
    return out


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--iterations", type=int, default=8000)
    parser.add_argument("--seeds", type=int, nargs="+", default=SEEDS)
    parser.add_argument("--output", default=str(ROOT / "results"))
    args = parser.parse_args()

    outdir = Path(args.output)
    outdir.mkdir(parents=True, exist_ok=True)
    proteins = {name: read_proteins(ROOT / "examples" / f"{name}.fasta")[0] for name in PROTEINS}
    rows = []
    total = len(PROFILES) * len(HOSTS) * len(PROTEINS) * len(args.seeds)
    idx = 0
    start = time.time()
    for profile in PROFILES:
        for host in HOSTS:
            for name in PROTEINS:
                for seed in args.seeds:
                    idx += 1
                    cfg = OptimizationConfig(host=host, profile=profile, seed=seed,
                                             iterations=args.iterations)
                    result = optimize(proteins[name].sequence, cfg, name=name)
                    row = summary_row(result, run_id=f"{name}_{host}_{profile}_s{seed}")
                    row["profile_name"] = profile
                    rows.append(row)
                    print(f"[{idx:03d}/{total}] {profile:<8s} {host:<13s} {name:<9s} s{seed} "
                          f"CAI={result.metrics.cai:.4f} GC={result.metrics.gc:.4f} "
                          f"RE={result.metrics.site_total:2d} HP={result.metrics.longest_homopolymer:2d} "
                          f"{'PASS' if result.constraints_satisfied else 'FAIL'}")
    wall = time.time() - start

    fields = ["run_id", "profile_name"] + [k for k in rows[0].keys()
                                          if k not in {"run_id", "profile_name"}]
    with (outdir / "ablation_results.csv").open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in fields})

    summary = {
        "experiment": {
            "name": "CodonOpt ablation",
            "hosts": HOSTS, "proteins": PROTEINS, "profiles": PROFILES,
            "seeds": args.seeds, "iterations": args.iterations,
            "runs": len(rows), "wall_time_s": round(wall, 2),
            "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
        },
        "environment": {"python": sys.version.split()[0], "platform": platform.platform(),
                        "codonopt": __version__},
        "by_profile": aggregate(rows, "profile_name"),
        "by_profile_host": aggregate([{**r, "key": f"{r['profile_name']}|{r['host']}"} for r in rows], "key"),
        "runs": rows,
    }
    (outdir / "ablation_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print("\nAblation summary")
    print(f"{'profile':<10s} {'CAI':>7s} {'GC%':>7s} {'GC ok%':>7s} {'RE':>5s} {'HP ok%':>7s} {'pass%':>6s}")
    for profile, a in summary["by_profile"].items():
        print(f"{profile:<10s} {a['cai_mean']:7.4f} {a['gc_mean'] * 100:7.2f} "
              f"{a['gc_in_range_rate'] * 100:7.1f} {a['restriction_sites_mean']:5.2f} "
              f"{a['homopolymer_ok_rate'] * 100:7.1f} {a['constraints_satisfied_rate'] * 100:6.1f}")
    print(f"Wall time: {wall:.1f} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
