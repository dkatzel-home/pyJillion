import pytest
from pyjillion.Sam.cigar import CigarOperation, CigarElement, Cigar
@pytest.mark.parametrize(
    "char, is_clip",
    [
        ("M", False),
         ("I", False),
          ("D", False),
           ("=", False),
            ("X", False),
             ("N", False),
             ("P", False),
             ("S", True),
             ("H", True),
    ]
)
def test_op_is_clip(char, is_clip):
    assert CigarOperation(char).is_clip() == is_clip

def test_cigar_element_length():
    sut = CigarElement(CigarOperation("M"), 32)

    assert 32 == len(sut)
    assert sut
def test_cigar_element_neg_length_invalid():
    with pytest.raises(ValueError):
        CigarElement(CigarOperation("M"), -1)

def test_cigar_element_zero_length_ok():
    sut = CigarElement(CigarOperation("M"), 0)
    assert 0 == len(sut)
    assert not sut

def test_eq():
    a = CigarElement(CigarOperation("M"), 32)
    b = CigarElement(CigarOperation("M"), 32)

    assert a ==b
    assert b== a

def test_not_eq_diff_length():
    a = CigarElement(CigarOperation("M"), 32)
    b = CigarElement(CigarOperation("M"), 36)

    assert a !=b
    assert b != a

def test_not_eq_diff_op():
    a = CigarElement(CigarOperation("M"), 32)
    b = CigarElement(CigarOperation("H"), 32)

    assert a !=b
    assert b != a

def test_parse():
    cigar = Cigar.parse("8M2I43M")
    assert cigar is not None
    assert 53 == len(cigar)

    assert [CigarElement(CigarOperation.ALIGNMENT_MATCH, 8),
            CigarElement(CigarOperation.INSERTION, 2),
            CigarElement(CigarOperation.ALIGNMENT_MATCH, 43),
            ] == [e for e in cigar]

@pytest.mark.parametrize(
    "initial, expected",
    [
        ("15M15M", "30M"),
        ("20H3S50M75H", "20H3S50M75H")
    ]
)
def test_merge(initial, expected):
    cigar = Cigar.parse(initial)
    assert cigar is not None
    assert Cigar.parse(expected) == cigar.to_builder().merge().build()