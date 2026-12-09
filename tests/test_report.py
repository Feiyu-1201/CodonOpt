import csv
import json

import pytest

from codonopt import OptimizationConfig, optimize
from codonopt.report import (
    SCHEMA_VERSION,
    SUMMARY_FIELDS,
    result_to_dict,
    summary_row,
    write_json,
    write_summary_csv,
    write_text_report,
)


@pytest.fixture(scope="module")
def result(gfp):
    return optimize(gfp.sequence,
                    OptimizationConfig(host="e_coli", seed=3, iterations=800),
                    name="gfp")


def test_result_to_dict_schema(result):
    data = result_to_dict(result)
    assert data["schema_version"] == SCHEMA_VERSION
    assert data["tool"]["name"] == "CodonOpt"
    assert data["sequence"]["protein_length"] == len(result.protein)
    assert data["sequence"]["cds"] == result.cds
    assert data["run"]["host"] == "e_coli"
    assert data["metrics"]["cai"] == pytest.approx(result.metrics.cai)
    assert data["codon_table"]["source"].startswith("Kazusa")
    assert data["codon_table"]["n_cds"] > 0
    assert len(data["codon_table"]["fetched_at"]) > 0
    assert data["convergence"]
    json.dumps(data)


def test_write_json(result, tmp_path):
    path = write_json(result, tmp_path / "r.json")
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["sequence"]["name"] == "gfp"


def test_write_text_report(result, tmp_path):
    path = write_text_report(result, tmp_path / "r.txt")
    text = path.read_text(encoding="utf-8")
    assert "CodonOpt codon optimization report" in text
    assert "CAI:" in text
    assert result.cds[:30] in text


def test_summary_row(result):
    row = summary_row(result, run_id="gfp|e_coli|full|3")
    assert row["run_id"].startswith("gfp")
    assert row["constraints_satisfied"] in (0, 1)
    assert 0 <= row["cai"] <= 1


def test_write_summary_csv(tmp_path):
    from codonopt import OptimizationConfig, optimize
    from codonopt.seqio import read_proteins

    rec = read_proteins("examples/insulin.fasta")[0]
    runs = [optimize(rec.sequence, OptimizationConfig(host=h, seed=1, iterations=300))
            for h in ["e_coli", "s_cerevisiae"]]
    rows = [summary_row(r, run_id=f"insulin|{r.host}") for r in runs]
    path = write_summary_csv(rows, tmp_path / "summary.csv")
    with path.open(encoding="utf-8") as fh:
        reader = list(csv.DictReader(fh))
    assert len(reader) == 2
    assert list(reader[0]) == SUMMARY_FIELDS
    assert {r["host"] for r in reader} == {"e_coli", "s_cerevisiae"}
