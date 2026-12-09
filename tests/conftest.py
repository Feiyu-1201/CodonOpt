from pathlib import Path

import pytest

from codonopt import load_table
from codonopt.seqio import read_proteins

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"


@pytest.fixture(scope="session")
def ec_table():
    return load_table("e_coli")


@pytest.fixture(scope="session")
def yeast_table():
    return load_table("s_cerevisiae")


@pytest.fixture(scope="session")
def human_table():
    return load_table("h_sapiens")


@pytest.fixture(scope="session")
def gfp():
    return read_proteins(EXAMPLES / "gfp.fasta")[0]


@pytest.fixture(scope="session")
def insulin():
    return read_proteins(EXAMPLES / "insulin.fasta")[0]


@pytest.fixture(scope="session")
def lysozyme():
    return read_proteins(EXAMPLES / "lysozyme.fasta")[0]


@pytest.fixture(scope="session")
def albumin():
    return read_proteins(EXAMPLES / "albumin.fasta")[0]
