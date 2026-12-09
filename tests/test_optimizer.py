import pytest

from codonopt import OptimizationConfig, load_table, optimize
from codonopt.optimizer import OptimizationError, naive_cds
from codonopt.seqio import translate


@pytest.mark.parametrize("host", ["e_coli", "s_cerevisiae", "h_sapiens"])
@pytest.mark.parametrize("example", ["gfp", "insulin", "lysozyme", "albumin"])
def test_translation_fidelity(host, example, request):
    protein = request.getfixturevalue(example)
    result = optimize(protein.sequence,
                      OptimizationConfig(host=host, seed=11, iterations=300),
                      name=protein.name)
    assert translate(result.cds) == protein.sequence
    assert len(result.cds) == 3 * len(protein.sequence)
    assert 0.0 <= result.metrics.cai <= 1.0
    assert 0.0 <= result.metrics.gc <= 1.0


@pytest.mark.parametrize("host", ["e_coli", "s_cerevisiae", "h_sapiens"])
def test_constraints_satisfied(gfp, host):
    result = optimize(gfp.sequence,
                      OptimizationConfig(host=host, seed=7, iterations=3000),
                      name="gfp")
    assert result.constraints_satisfied
    assert result.metrics.site_total == 0
    assert result.metrics.longest_homopolymer <= 5
    assert 0.40 <= result.metrics.gc <= 0.60
    assert result.metrics.gc_window_violations == 0


def test_seed_reproducibility(gfp):
    cfg = OptimizationConfig(host="e_coli", seed=123, iterations=500)
    a = optimize(gfp.sequence, cfg, name="gfp")
    b = optimize(gfp.sequence, cfg, name="gfp")
    assert a.cds == b.cds
    assert a.metrics.cai == b.metrics.cai


def test_different_seed_changes_sequence(gfp):
    a = optimize(gfp.sequence, OptimizationConfig(host="e_coli", seed=1, iterations=500))
    b = optimize(gfp.sequence, OptimizationConfig(host="e_coli", seed=2, iterations=500))
    assert a.cds != b.cds


def test_naive_method(gfp):
    result = optimize(gfp.sequence,
                      OptimizationConfig(host="e_coli", method="naive"), name="gfp")
    assert result.method == "naive"
    assert result.iterations == 0
    assert result.cds == naive_cds(gfp.sequence, load_table("e_coli"))
    assert result.metrics.cai == pytest.approx(1.0)


def test_no_enzymes(gfp):
    cfg = OptimizationConfig(host="e_coli", enzymes=(), seed=2, iterations=800)
    result = optimize(gfp.sequence, cfg)
    assert result.metrics.site_total == 0


def test_all_met_protein():
    result = optimize("MMMM", OptimizationConfig(host="e_coli", seed=1, iterations=100))
    assert result.cds == "ATGATGATGATG"
    assert translate(result.cds) == "MMMM"


def test_invalid_config():
    with pytest.raises(OptimizationError):
        optimize("MKT", OptimizationConfig(gc_low=0.7, gc_high=0.4))
    with pytest.raises(OptimizationError):
        optimize("MKT", OptimizationConfig(iterations=0))
    with pytest.raises(OptimizationError):
        optimize("MKT", OptimizationConfig(profile="unknown"))
    with pytest.raises(OptimizationError):
        optimize("MKT", OptimizationConfig(host="mouse"))


def test_invalid_protein():
    with pytest.raises(OptimizationError):
        optimize("MKX", OptimizationConfig())


def test_report_metrics_are_consistent_with_sequence(gfp):
    from codonopt.constraints import DEFAULT_ENZYMES, scan_sites
    from codonopt.metrics import cai, gc_content, homopolymer_penalty

    result = optimize(gfp.sequence,
                      OptimizationConfig(host="h_sapiens", seed=5, iterations=1500))
    assert result.metrics.cai == pytest.approx(cai(result.cds, load_table("h_sapiens")), abs=1e-9)
    assert result.metrics.gc == pytest.approx(gc_content(result.cds), abs=1e-9)
    assert result.metrics.site_total == len(scan_sites(result.cds, list(DEFAULT_ENZYMES.values())))
    assert result.metrics.longest_homopolymer == homopolymer_penalty(result.cds, 5)[1]
