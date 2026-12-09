import csv
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def run_cli(*args, cwd=ROOT):
    return subprocess.run(
        [sys.executable, "-m", "codonopt", *args],
        cwd=cwd, text=True, capture_output=True, timeout=120,
    )


def test_version_and_lists():
    out = run_cli("version")
    assert out.returncode == 0
    assert out.stdout.strip().startswith("CodonOpt")
    hosts = run_cli("list-hosts")
    assert hosts.returncode == 0
    assert "e_coli" in hosts.stdout and "h_sapiens" in hosts.stdout
    enzymes = run_cli("list-enzymes")
    assert enzymes.returncode == 0
    assert "EcoRI" in enzymes.stdout and "NotI" in enzymes.stdout


def test_cli_optimize(tmp_path):
    outdir = tmp_path / "run"
    proc = run_cli(
        "optimize", "-i", "examples/gfp.fasta", "-o", str(outdir),
        "--host", "e_coli", "--seed", "9", "--iterations", "800",
    )
    assert proc.returncode == 0, proc.stderr
    assert "PASS" in proc.stdout or "FAIL" in proc.stdout
    summary = list(csv.DictReader((outdir / "summary.csv").open(encoding="utf-8")))
    assert len(summary) == 1
    report = json.loads(next((outdir / "reports").glob("*.json")).read_text(encoding="utf-8"))
    assert report["run"]["seed"] == 9
    assert report["metrics"]["cai"] > 0.5
    fasta = next((outdir / "sequences").glob("*.fasta")).read_text(encoding="utf-8")
    assert fasta.startswith(">")
    assert len(fasta.splitlines()[1]) > 0


def test_cli_batch_directory(tmp_path):
    outdir = tmp_path / "batch"
    proc = run_cli(
        "batch", "-i", "examples", "-o", str(outdir),
        "--host", "s_cerevisiae", "--seed", "1", "--iterations", "300",
    )
    assert proc.returncode == 0, proc.stderr
    summary = list(csv.DictReader((outdir / "batch_summary.csv").open(encoding="utf-8")))
    assert len(summary) == 4
    assert {row["name"] for row in summary} == {"gfp", "insulin", "lysozyme", "albumin"}


def test_cli_multi_record_and_all_hosts(tmp_path):
    fasta = tmp_path / "two.fasta"
    fasta.write_text(">a\nMKTLL\n>b\nGGGSSS\n", encoding="utf-8")
    outdir = tmp_path / "multi"
    proc = run_cli(
        "optimize", "-i", str(fasta), "-o", str(outdir),
        "--host", "all", "--method", "all", "--seed", "2", "--iterations", "200",
    )
    assert proc.returncode == 0, proc.stderr
    summary = list(csv.DictReader((outdir / "summary.csv").open(encoding="utf-8")))
    assert len(summary) == 2 * 3 * 2


def test_cli_invalid_input(tmp_path):
    proc = run_cli("optimize", "-i", str(tmp_path / "missing.fasta"), "-o", str(tmp_path))
    assert proc.returncode == 2
    assert "error" in proc.stderr
