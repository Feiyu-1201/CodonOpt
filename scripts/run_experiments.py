#!/usr/bin/env python3
"""Run the full 3 hosts x 4 proteins x 2 methods x 3 seeds benchmark.

All numbers reported in the paper are produced by this script.  Outputs:
  results/experiment_results.csv       one row per run
  results/experiment_summary.json      aggregates + provenance + per-run rows
  results/sequences/*.fasta            optimized CDS for every run
  results/convergence/*.json           convergence history of full runs
  results/reports/*.json               representative full JSON reports
"""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import statistics
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from codonopt import __version__, optimize  # noqa: E402
from codonopt.codon_tables import HOST_INFO, load_table  # noqa: E402
from codonopt.optimizer import OptimizationConfig  # noqa: E402
from codonopt.report import SUMMARY_FIELDS, result_to_dict, summary_row  # noqa: E402
from codonopt.seqio import read_proteins, translate  # noqa: E402

HOSTS = ["e_coli", "s_cerevisiae", "h_sapiens"]
PROTEINS = ["gfp", "insulin", "lysozyme", "albumin"]
METHODS = ["full", "naive"]
SEEDS = [1, 2, 3]


def sha256(text: str) -> str:
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def stats(values: list[float]) -> dict:
    if not values:
        return {"n": 0}
    return {
        "n": len(values),
        "mean": round(statistics.mean(values), 6),
        "sd": round(statistics.pstdev(values), 6) if len(values) > 1 else 0.0,
        "min": round(min(values), 6),
        "max": round(max(values), 6),
    }


def aggregate(rows: list[dict]) -> dict:
    def block(subset: list[dict]) -> dict:
        return {
            "runs": len(subset),
            "cai": stats([r["cai"] for r in subset]),
            "gc": stats([r["gc"] for r in subset]),
            "gc_in_range_rate": round(sum(r["gc_in_range"] for r in subset) / len(subset), 6),
            "gc_window_violations_mean": round(statistics.mean(r["gc_window_violations"] for r in subset), 4),
            "restriction_sites_mean": round(statistics.mean(r["restriction_sites_total"] for r in subset), 4),
            "restriction_sites_zero_rate": round(sum(1 for r in subset if r["restriction_sites_total"] == 0) / len(subset), 6),
            "longest_homopolymer_mean": round(statistics.mean(r["longest_homopolymer"] for r in subset), 4),
            "homopolymer_ok_rate": round(sum(r["homopolymer_ok"] for r in subset) / len(subset), 6),
            "runtime_s": stats([r["runtime_s"] for r in subset]),
            "constraints_satisfied_rate": round(sum(r["constraints_satisfied"] for r in subset) / len(subset), 6),
        }

    result = {"overall": block(rows), "by_method": {}, "by_host": {}, "by_protein": {},
              "by_method_host": {}, "by_method_protein": {}, "by_host_protein": {}}
    for method in METHODS:
        subset = [r for r in rows if r["method"] == method]
        result["by_method"][method] = block(subset)
        for host in HOSTS:
            result["by_method_host"][f"{method}|{host}"] = block([r for r in subset if r["host"] == host])
        for protein in PROTEINS:
            result["by_method_protein"][f"{method}|{protein}"] = block([r for r in subset if r["name"] == protein])
    for host in HOSTS:
        result["by_host"][host] = block([r for r in rows if r["host"] == host])
        for protein in PROTEINS:
            result["by_host_protein"][f"{host}|{protein}"] = block(
                [r for r in rows if r["host"] == host and r["name"] == protein])
    for protein in PROTEINS:
        result["by_protein"][protein] = block([r for r in rows if r["name"] == protein])
    return result


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--iterations", type=int, default=8000)
    parser.add_argument("--seeds", type=int, nargs="+", default=SEEDS)
    parser.add_argument("--output", default=str(ROOT / "results"))
    args = parser.parse_args()

    outdir = Path(args.output)
    seqdir = outdir / "sequences"
    convdir = outdir / "convergence"
    repdir = outdir / "reports"
    for d in (seqdir, convdir, repdir):
        d.mkdir(parents=True, exist_ok=True)

    proteins = {}
    for name in PROTEINS:
        rec = read_proteins(ROOT / "examples" / f"{name}.fasta")[0]
        proteins[name] = rec
        print(f"loaded {name}: {len(rec.sequence)} aa, sha256={sha256(rec.sequence)[:16]}...")

    rows: list[dict] = []
    run_meta: list[dict] = []
    started = time.strftime("%Y-%m-%d %H:%M:%S")
    total = len(HOSTS) * len(PROTEINS) * len(METHODS) * len(args.seeds)
    idx = 0
    t_start = time.perf_counter()
    for method in METHODS:
        for host in HOSTS:
            for name in PROTEINS:
                rec = proteins[name]
                for seed in args.seeds:
                    idx += 1
                    cfg = OptimizationConfig(
                        host=host, method=method, seed=seed,
                        iterations=args.iterations if method == "full" else 1,
                    )
                    result = optimize(rec.sequence, cfg, name=name)
                    ok = translate(result.cds) == rec.sequence
                    if not ok:
                        raise RuntimeError(f"translation mismatch for {name} {host} {method} {seed}")
                    run_id = f"{name}_{host}_{method}_s{seed}"
                    fasta = f">{run_id}|CAI={result.metrics.cai:.4f}|GC={result.metrics.gc:.4f}\n" + \
                            "\n".join(result.cds[i:i + 60] for i in range(0, len(result.cds), 60)) + "\n"
                    (seqdir / f"{run_id}.fasta").write_text(fasta, encoding="ascii")
                    row = summary_row(result, run_id=run_id)
                    row["translation_ok"] = int(ok)
                    rows.append(row)
                    run_meta.append({
                        "run_id": run_id,
                        "protein": name,
                        "host": host,
                        "method": method,
                        "seed": seed,
                        "protein_length": len(rec.sequence),
                        "cds_sha256": sha256(result.cds),
                        "protein_sha256": sha256(rec.sequence),
                        "translation_ok": ok,
                    })
                    if method == "full":
                        (convdir / f"{run_id}.json").write_text(json.dumps({
                            "run_id": run_id, "host": host, "protein": name, "seed": seed,
                            "history": result.history,
                        }, indent=2) + "\n", encoding="utf-8")
                    if seed == args.seeds[0]:
                        (repdir / f"{run_id}.json").write_text(
                            json.dumps(result_to_dict(result), indent=2, ensure_ascii=False) + "\n",
                            encoding="utf-8")
                    print(f"[{idx:02d}/{total}] {run_id:<28s} CAI={result.metrics.cai:.4f} "
                          f"GC={result.metrics.gc:.4f} RE={result.metrics.site_total:2d} "
                          f"HP={result.metrics.longest_homopolymer:2d} "
                          f"win={result.metrics.gc_window_violations:2d} "
                          f"{'PASS' if result.constraints_satisfied else 'FAIL'} "
                          f"{result.runtime_s:6.2f}s")
    wall = time.perf_counter() - t_start

    fields = ["run_id"] + SUMMARY_FIELDS[1:] + ["translation_ok"]
    import csv
    with (outdir / "experiment_results.csv").open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in fields})

    summary = {
        "experiment": {
            "name": "CodonOpt benchmark",
            "started_at": started,
            "finished_at": time.strftime("%Y-%m-%d %H:%M:%S"),
            "wall_time_s": round(wall, 3),
            "hosts": HOSTS,
            "proteins": PROTEINS,
            "methods": METHODS,
            "seeds": args.seeds,
            "iterations": args.iterations,
            "gc_range": [0.40, 0.60],
            "max_homopolymer": 5,
            "enzymes": "14 default enzymes",
            "runs": len(rows),
            "total_residues": sum(r["protein_length"] for r in rows),
        },
        "environment": {
            "python": sys.version.split()[0],
            "platform": platform.platform(),
            "codonopt": __version__,
        },
        "codon_tables": {
            host: {
                "species": load_table(host).species,
                "taxid": load_table(host).taxid,
                "n_cds": load_table(host).n_cds,
                "n_codons": load_table(host).n_codons,
                "fetched_at": load_table(host).fetched_at,
            } for host in HOSTS
        },
        "aggregates": aggregate(rows),
        "runs": rows,
        "run_meta": run_meta,
    }
    (outdir / "experiment_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print("\nAggregate by method")
    print(f"{'method':<8s} {'runs':>5s} {'CAI mean':>9s} {'CAI sd':>7s} {'GC%':>7s} "
          f"{'GC ok%':>7s} {'RE mean':>8s} {'RE0%':>6s} {'HP ok%':>7s} {'time s':>8s} {'pass%':>6s}")
    for method, a in summary["aggregates"]["by_method"].items():
        print(f"{method:<8s} {a['runs']:5d} {a['cai']['mean']:9.4f} {a['cai']['sd']:7.4f} "
              f"{a['gc']['mean'] * 100:7.2f} {a['gc_in_range_rate'] * 100:7.1f} "
              f"{a['restriction_sites_mean']:8.2f} {a['restriction_sites_zero_rate'] * 100:6.1f} "
              f"{a['homopolymer_ok_rate'] * 100:7.1f} {a['runtime_s']['mean']:8.3f} "
              f"{a['constraints_satisfied_rate'] * 100:6.1f}")
    print("Aggregate by host and method")
    for key, a in summary["aggregates"]["by_method_host"].items():
        print(f"  {key:<24s} CAI={a['cai']['mean']:.4f} GC%={a['gc']['mean'] * 100:.2f} "
              f"RE={a['restriction_sites_mean']:.2f} pass%={a['constraints_satisfied_rate'] * 100:.1f}")
    print(f"\nWrote {outdir / 'experiment_results.csv'}")
    print(f"Wrote {outdir / 'experiment_summary.json'}")
    print(f"Wall time: {wall:.1f} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
