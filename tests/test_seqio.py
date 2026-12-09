import pytest

from codonopt.seqio import (
    ProteinRecord,
    SequenceError,
    format_fasta,
    parse_fasta,
    read_proteins,
    translate,
)


def test_parse_multi_record_fasta():
    text = ">alpha first protein\nMKT\nAYIAK\n>beta second\nGGGCCC\n"
    records = parse_fasta(text)
    assert [r.name for r in records] == ["alpha", "beta"]
    assert records[0].sequence == "MKTAYIAK"
    assert records[1].description == "second"


def test_parse_plain_text():
    records = parse_fasta("MKT AYI\nAK\n")
    assert len(records) == 1
    assert records[0].sequence == "MKTAYIAK"


def test_trailing_stop_is_removed():
    rec = parse_fasta(">p\nMKT*\n")[0]
    assert rec.sequence == "MKT"


def test_invalid_residue_rejected():
    with pytest.raises(SequenceError, match="non-standard"):
        parse_fasta(">p\nMKX\n")


def test_internal_stop_rejected():
    with pytest.raises(SequenceError, match="non-standard"):
        parse_fasta(">p\nMK*T\n")


def test_empty_input_rejected():
    with pytest.raises(SequenceError):
        parse_fasta("   \n")


def test_examples_have_expected_lengths():
    expected = {"gfp": 238, "insulin": 110, "lysozyme": 148, "albumin": 585}
    for name, length in expected.items():
        rec = read_proteins(f"examples/{name}.fasta")[0]
        assert len(rec.sequence) == length


def test_translate_known_sequence():
    assert translate("ATGGCTTTCAAA") == "MAFK"
    assert translate("TGGTAA".replace("TAA", "TAC")) == "WY"


def test_translate_rejects_internal_stop():
    with pytest.raises(SequenceError):
        translate("ATGTAAGCT")


def test_translate_rejects_bad_length():
    with pytest.raises(SequenceError):
        translate("ATGG")


def test_format_fasta_roundtrip():
    rec = ProteinRecord("p", "desc", "MKT" * 30)
    text = format_fasta([rec])
    back = parse_fasta(text)[0]
    assert back.sequence == rec.sequence
    assert back.name == "p"
