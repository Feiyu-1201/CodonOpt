import pytest

from codonopt.codon_tables import (
    AA_CODONS,
    AMINO_ACIDS,
    HOST_INFO,
    STANDARD_CODE,
    CodonTableError,
    list_hosts,
    load_table,
)


def test_standard_code_has_64_codons():
    assert len(STANDARD_CODE) == 64
    assert sum(1 for aa in STANDARD_CODE.values() if aa == "*") == 3
    assert set(AA_CODONS) == set(AMINO_ACIDS) | {"*"}


@pytest.mark.parametrize("host", ["e_coli", "s_cerevisiae", "h_sapiens"])
def test_tables_load_and_are_complete(host):
    table = load_table(host)
    assert table.host == host
    assert len(table.fractions) == 64
    assert table.n_cds > 0
    assert table.n_codons > 0
    assert table.source.startswith("Kazusa")
    assert table.fetched_at
    for aa in AMINO_ACIDS:
        codons = AA_CODONS[aa]
        assert abs(sum(table.fractions[c] for c in codons) - 1.0) < 1e-6
        assert table.optimal_codon(aa) in codons


def test_relative_adaptiveness_range():
    table = load_table("e_coli")
    weights = table.relative_adaptiveness
    assert all(0.0 <= w <= 1.0 + 1e-12 for w in weights.values())
    for aa in AMINO_ACIDS:
        assert max(weights[c] for c in AA_CODONS[aa]) == pytest.approx(1.0)


def test_unknown_host_raises():
    with pytest.raises(CodonTableError):
        load_table("mouse")


def test_host_registry():
    assert list_hosts() == ["e_coli", "s_cerevisiae", "h_sapiens"]
    assert HOST_INFO["h_sapiens"].taxid == "9606"
