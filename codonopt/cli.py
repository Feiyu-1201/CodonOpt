"""Command-line interface for CodonOpt."""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
import time
from pathlib import Path

from . import __version__
from .codon_tables import list_hosts, load_table
from .constraints import DEFAULT_ENZYMES
from .optimizer import OptimizationConfig, optimize
from .report import summary_row, write_json, write_summary_csv, write_text_report
from .seqio import ProteinRecord, read_proteins

SUPPORTED_SUFFIXES = {".fasta", ".fa", ".faa", ".fas", ".txt"}


def _safe_name(name: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", name).strip("._")
    return cleaned or "protein"


def _parse_fraction(value: str) -> float:
    x = float(value)
    if x > 1.0:
        x /= 100.0
    if not 0.0 <= x <= 1.0:
        raise argparse.ArgumentTypeError("GC value must be within 0-1 or 0-100")
    return x


def _collect_records(inputs: list[str], name_override: str | None = None) -> list[ProteinRecord]:
    records: list[ProteinRecord] = []
    for raw in inputs:
        path = Path(raw)
        if path.is_dir():
            files = sorted(p for p in path.iterdir() if p.suffix.lower() in SUPPORTED_SUFFIXES)
            if not files:
                raise FileNotFoundError(f"no FASTA/text files found in directory {path}")
            for file in files:
                records.extend(read_proteins(file))
        elif path.is_file():
            records.extend(read_proteins(path))
        else:
            raise FileNotFoundError(f"input not found: {path}")
    if not records:
        raise FileNotFoundError("no protein records found")
    if name_override:
        if len(records) != 1:
            raise ValueError("--name can only be used with a single protein record")
        records = [ProteinRecord(name_override, records[0].description, records[0].sequence)]
    seen: dict[str, int] = {}
    unique: list[ProteinRecord] = []
    for rec in records:
        base = _safe_name(rec.name)
        count = seen.get(base, 0) + 1
        seen[base] = count
        unique.append(ProteinRecord(f"{base}_{count}" if count > 1 else base, rec.description, rec.sequence))
    return unique


def _print_run(result) -> None:
    m = result.metrics
    print(
        f"  {result.name:<18s} {result.host:<13s} {result.method:<5s} "
        f"CAI={m.cai:.4f} GC={m.gc * 100:5.2f}% RE={m.site_total:2d} "
        f"HP={m.longest_homopolymer:2d} win={m.gc_window_violations:2d} "
        f"{'PASS' if result.constraints_satisfied else 'FAIL'} {result.runtime_s:6.2f}s"
    )


def _run(args: argparse.Namespace, batch: bool = False) -> int:
    records = _collect_records(args.input, args.name)
    hosts = list_hosts() if args.host == "all" else [args.host]
    methods = ["full", "naive"] if args.method == "all" else [args.method]
    outdir = Path(args.outdir)
    seq_dir = outdir / "sequences"
    report_dir = outdir / "reports"
    seq_dir.mkdir(parents=True, exist_ok=True)
    report_dir.mkdir(parents=True, exist_ok=True)

    if args.enzymes.lower() == "none":
        enzymes: tuple[str, ...] = ()
    elif args.enzymes.lower() == "default":
        enzymes = tuple(DEFAULT_ENZYMES)
    else:
        enzymes = tuple(x.strip() for x in args.enzymes.split(",") if x.strip())

    rows: list[dict] = []
    fasta_records: list[ProteinRecord] = []
    total_start = time.perf_counter()
    print(f"CodonOpt {__version__}: {len(records)} protein(s), {len(hosts)} host(s), "
          f"{len(methods)} method(s), seed={args.seed}")
    print("  sequence           host          method  metrics")
    for rec in records:
        for host in hosts:
            for method in methods:
                cfg = OptimizationConfig(
                    host=host, method=method, profile=args.profile,
                    gc_low=args.gc_min, gc_high=args.gc_max, enzymes=enzymes,
                    max_homopolymer=args.max_homopolymer, seed=args.seed,
                    iterations=args.iterations, window_nt=args.window, step_nt=args.step,
                )
                run_name = f"{rec.name}_{host}_{method}"
                result = optimize(rec.sequence, cfg, name=rec.name)
                _print_run(result)
                header = (f"host={host} method={method} seed={args.seed} "
                          f"CAI={result.metrics.cai:.4f} GC={result.metrics.gc:.4f} "
                          f"RE={result.metrics.site_total} HP={result.metrics.longest_homopolymer}")
                fasta_records.append(ProteinRecord(run_name, header, result.cds))
                fasta_text = f">{run_name} {header}\n" + "\n".join(
                    result.cds[i:i + 60] for i in range(0, len(result.cds), 60)) + "\n"
                (seq_dir / f"{run_name}.cds.fasta").write_text(fasta_text, encoding="utf-8")
                write_json(result, report_dir / f"{run_name}.report.json")
                write_text_report(result, report_dir / f"{run_name}.report.txt")
                rows.append(summary_row(result, run_id=f"{rec.name}|{host}|{method}|{args.seed}"))
    elapsed = time.perf_counter() - total_start

    summary_name = "batch_summary.csv" if batch else "summary.csv"
    summary_path = write_summary_csv(rows, outdir / summary_name)
    combined = outdir / "optimized_sequences.fasta"
    combined.write_text("".join(
        f">{r.name} {r.description}\n" + "\n".join(r.sequence[i:i + 60] for i in range(0, len(r.sequence), 60)) + "\n"
        for r in fasta_records
    ), encoding="utf-8")
    print(f"Done: {len(rows)} run(s) in {elapsed:.1f}s")
    print(f"Summary CSV: {summary_path}")
    print(f"Combined FASTA: {combined}")
    return 0


def cmd_optimize(args: argparse.Namespace) -> int:
    return _run(args, batch=False)


def cmd_batch(args: argparse.Namespace) -> int:
    return _run(args, batch=True)


def cmd_list_hosts(_: argparse.Namespace) -> int:
    print(f"{'key':<14s} {'species':<28s} {'taxid':<8s} {'CDS':>8s} {'codons':>11s}  source")
    for host in list_hosts():
        t = load_table(host)
        print(f"{host:<14s} {t.species:<28s} {t.taxid:<8s} {t.n_cds:>8d} {t.n_codons:>11d}  "
              f"Kazusa, fetched {t.fetched_at}")
    return 0


def cmd_list_enzymes(_: argparse.Namespace) -> int:
    print(f"{'enzyme':<10s} {'site':<10s} cut")
    for enzyme in DEFAULT_ENZYMES.values():
        print(f"{enzyme.name:<10s} {enzyme.site:<10s} {enzyme.note}")
    return 0


def cmd_web(args: argparse.Namespace) -> int:
    from importlib.resources import files
    app = files("codonopt").joinpath("webapp.py")
    cmd = [sys.executable, "-m", "streamlit", "run", str(app),
           "--server.address", args.address, "--server.port", str(args.port),
           "--server.headless", "true"]
    print("Starting Streamlit:", " ".join(cmd))
    return subprocess.call(cmd)


def cmd_version(_: argparse.Namespace) -> int:
    print(f"CodonOpt {__version__}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="codonopt",
        description="CodonOpt: multi-objective codon optimization for synthetic biology.",
    )
    parser.add_argument("--version", action="version", version=f"CodonOpt {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    def add_common(p: argparse.ArgumentParser) -> None:
        p.add_argument("-i", "--input", nargs="+", required=True,
                       help="protein FASTA file(s) or directory (multi-record supported)")
        p.add_argument("-o", "--outdir", required=True, help="output directory")
        p.add_argument("--host", default="e_coli", choices=["e_coli", "s_cerevisiae", "h_sapiens", "all"])
        p.add_argument("--method", default="full", choices=["full", "naive", "all"])
        p.add_argument("--profile", default="full", choices=["full", "cai_only", "gc", "gc_re"],
                       help="penalty profile (used for ablation experiments)")
        p.add_argument("--gc-min", type=_parse_fraction, default=0.40, help="lower GC bound (0-1 or percent)")
        p.add_argument("--gc-max", type=_parse_fraction, default=0.60, help="upper GC bound (0-1 or percent)")
        p.add_argument("--enzymes", default="default",
                       help="comma-separated enzyme names, 'default' for all 14, or 'none'")
        p.add_argument("--max-homopolymer", type=int, default=5)
        p.add_argument("--seed", type=int, default=42)
        p.add_argument("--iterations", type=int, default=8000)
        p.add_argument("--window", type=int, default=90, help="GC window length in nt")
        p.add_argument("--step", type=int, default=30, help="GC window step in nt")
        p.add_argument("--name", default=None, help="rename a single input record")

    p_opt = sub.add_parser("optimize", help="optimize one or more protein sequences")
    add_common(p_opt)
    p_opt.set_defaults(func=cmd_optimize)

    p_batch = sub.add_parser("batch", help="batch mode (writes batch_summary.csv)")
    add_common(p_batch)
    p_batch.set_defaults(func=cmd_batch)

    p_hosts = sub.add_parser("list-hosts", help="list built-in host codon tables")
    p_hosts.set_defaults(func=cmd_list_hosts)

    p_enz = sub.add_parser("list-enzymes", help="list built-in restriction enzymes")
    p_enz.set_defaults(func=cmd_list_enzymes)

    p_web = sub.add_parser("web", help="launch the Streamlit web interface")
    p_web.add_argument("--port", type=int, default=8501)
    p_web.add_argument("--address", default="127.0.0.1")
    p_web.set_defaults(func=cmd_web)

    p_ver = sub.add_parser("version", help="print version")
    p_ver.set_defaults(func=cmd_version)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return int(args.func(args))
    except (ValueError, FileNotFoundError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
