import pytest

from codonopt.codon_tables import load_table
from codonopt.constraints import (
    DEFAULT_ENZYMES,
    ConstraintError,
    Enzyme,
    homopolymer_penalty,
    resolve_enzymes,
    scan_sites,
)
from codonopt.metrics import (
    cai,
    evaluate_sequence,
    gc_content,
    gc_windows,
    homopolymer_runs,
    longest_homopolymer,
)
from codonopt.optimizer import naive_cds


def test_gc_content():
    assert gc_content("GGCC") == 1.0
    assert gc_content("ATAT") == 0.0
    assert gc_content("ATGC") == pytest.approx(0.5)
    assert gc_content("") == 0.0


def test_gc_windows_cover_sequence():
    seq = "AT" * 60
    windows = gc_windows(seq, window_nt=90, step_nt=30)
    assert windows[0]["start"] == 1
    assert windows[0]["end"] == 90
    assert windows[-1]["end"] == len(seq)
    assert all(w["gc"] == 0.0 for w in windows)


def test_gc_windows_short_sequence():
    windows = gc_windows("ATGC", window_nt=90, step_nt=30)
    assert windows == [{"start": 1, "end": 4, "gc": 0.5}]


def test_cai_of_optimal_codons_is_one(ec_table):
    protein = "MKTAAAFFLLSS"
    cds = naive_cds(protein, ec_table)
    assert cai(cds, ec_table) == pytest.approx(1.0)


def test_cai_of_rare_codons_is_lower(ec_table):
    protein = "LLLL"
    optimal = naive_cds(protein, ec_table)
    rare = "CTA" * 4  # CTA is a low-frequency Leu codon in E. coli
    assert cai(optimal, ec_table) == pytest.approx(1.0)
    assert cai(rare, ec_table) < 0.5


def test_cai_excludes_met_trp():
    table = load_table("e_coli")
    assert cai("ATGTGG", table) == pytest.approx(1.0)


def test_longest_homopolymer():
    assert longest_homopolymer("ATGAAAACCC") == ("A", 4, 4)
    assert longest_homopolymer("ATGC") == ("A", 1, 1)
    assert homopolymer_runs("AAAATTT", min_length=3) == [
        {"base": "A", "start": 1, "length": 4},
        {"base": "T", "start": 5, "length": 3},
    ]


def test_homopolymer_penalty():
    excess, longest = homopolymer_penalty("AAAAAACCC", 5)
    assert longest == 6
    assert excess == 1  # one extra adenine


def test_scan_sites_known_sequence():
    seq = "AAAGAATTCAAA"
    hits = scan_sites(seq, [DEFAULT_ENZYMES["EcoRI"]])
    assert len(hits) == 1
    assert hits[0]["position"] == 4
    assert hits[0]["enzyme"] == "EcoRI"


def test_scan_sites_overlapping():
    seq = "GGGGAATTCGAATTCGGG"
    hits = scan_sites(seq, [DEFAULT_ENZYMES["EcoRI"]])
    assert [h["position"] for h in hits] == [4, 10]


def test_scan_sites_both_strands_non_palindromic():
    enzyme = Enzyme("Test", "GACTC")
    hits = scan_sites("GACTCTTTGAGTC", [enzyme])
    assert len(hits) == 2
    assert {h["strand"] for h in hits} == {"+", "-"}


def test_resolve_enzymes():
    selected = resolve_enzymes(["EcoRI", "bamhi", "EcoRI"])
    assert [e.name for e in selected] == ["EcoRI", "BamHI"]
    assert resolve_enzymes([]) == []
    with pytest.raises(ConstraintError):
        resolve_enzymes(["UnknownI"])


def test_evaluate_sequence_schema(ec_table):
    metrics = evaluate_sequence("ATGGCTTTCAAA", ec_table, list(DEFAULT_ENZYMES.values()))
    data = metrics.as_dict()
    for key in ["cai", "gc", "gc_windows", "restriction_sites_total", "longest_homopolymer"]:
        assert key in data
    assert 0.0 <= data["cai"] <= 1.0
    assert 0.0 <= data["gc"] <= 1.0
    assert data["gc_window_min"] <= data["gc_window_max"]
