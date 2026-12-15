import pytest
import math
from pyjillion.qual import PhredQuality, QualitySequence, QualitySequenceBuilder
from pyjillion.region import Region

@pytest.mark.parametrize(
    "q, err",
    [
        (10, .1),
        (20, .01),
        (30, .001),
        (40, .0001),
        (50, .00001),

        (15, 0.031622777),
        (18, 0.015848932),
        (7, 0.199526231),
        (27, 0.001995262),
        (32, 0.000630957),
        (43, 0.000050119),
    ]
)
def test_error_probability(q, err):
    assert math.isclose(PhredQuality.value_of(q).compute_error_propability(), err, abs_tol=1e-9)

@pytest.mark.parametrize(
    "q1, q2",
    [
        (20, 30),
        (25, 35)
    ]
)
def test_less_than(q1, q2):
    phd1 = PhredQuality.value_of(q1)
    phd2 = PhredQuality.value_of(q2)
    assert phd1< phd2
    assert phd2 > phd1
    assert phd1 != phd2

def test_eq():
    assert PhredQuality(42) == PhredQuality(42)
    assert PhredQuality(42) != PhredQuality(37)

def test_cache():
    assert PhredQuality.value_of(42) is PhredQuality.value_of(42) 

def test_qualitySequence():
    quals = QualitySequence(bytes([30, 35, 40, 45, 60]))

    assert 5 == len(quals)
    assert [30, 35, 40, 45, 60] == [q.value for q in quals]

def test_qualitySequenceBuilder():
    quals = QualitySequenceBuilder.of(bytes([30, 35, 40, 45, 60]))

    assert 5 == len(quals)
    assert [30, 35, 40, 45, 60] == [q.value for q in quals]

    assert quals.build() == QualitySequence.of(bytes([30, 35, 40, 45, 60]))

def test_qualitySequenceBuilder_reverse():
    quals = QualitySequenceBuilder.of(bytes([30, 35, 40, 45, 60]))

    quals.reverse()
    assert 5 == len(quals)
    assert [60,45,40,35,30] == [q.value for q in quals]

def test_qualitySequence_reverse():
    quals = QualitySequence.of(bytes([30, 35, 40, 45, 60]))

    quals2 = quals.reverse()
    assert 5 == len(quals)
    assert [60,45,40,35,30] == [q.value for q in quals2]
    assert [30, 35, 40, 45, 60] == [q.value for q in quals]

def test_append_int():
    quals = QualitySequenceBuilder.of(bytes([30, 35, 40, 45, 60]))

    quals.append(5)
    assert 6 == len(quals)
    assert [30, 35, 40, 45, 60, 5] == [q.value for q in quals]
def test_append_qual():
    quals = QualitySequenceBuilder.of(bytes([30, 35, 40, 45, 60]))

    quals.append(PhredQuality.value_of(5))
    assert 6 == len(quals)
    assert [30, 35, 40, 45, 60, 5] == [q.value for q in quals]

def test_prepend_int():
    quals = QualitySequenceBuilder.of(bytes([30, 35, 40, 45, 60]))

    quals.prepend(5)
    assert 6 == len(quals)
    assert [5, 30, 35, 40, 45, 60] == [q.value for q in quals]
def test_prepend_qual():
    quals = QualitySequenceBuilder.of(bytes([30, 35, 40, 45, 60]))

    quals.prepend(PhredQuality.value_of(5))
    assert 6 == len(quals)
    assert [5, 30, 35, 40, 45, 60] == [q.value for q in quals]

def test_insert_int():
    quals = QualitySequenceBuilder.of(bytes([30, 35, 40, 45, 60]))

    quals.insert(3, 5)
    assert 6 == len(quals)
    assert [ 30, 35, 40, 5, 45,  60] == [q.value for q in quals]

def test_insert_qual():
    quals = QualitySequenceBuilder.of(bytes([30, 35, 40, 45, 60]))

    quals.insert(3, PhredQuality.value_of(5))
    assert 6 == len(quals)
    assert [30, 35, 40, 5, 45, 60] == [q.value for q in quals]

def test_insert_qual_beyond():
    quals = QualitySequenceBuilder.of(bytes([30, 35, 40, 45, 60]))
    with pytest.raises( ValueError):
        quals.insert(7, 10)
def test_insert_qual_neg():
    quals = QualitySequenceBuilder.of(bytes([30, 35, 40, 45, 60]))
    with pytest.raises( ValueError):
        quals.insert(-1, 10)
def test_insert_at_end():
    quals = QualitySequenceBuilder.of(bytes([30, 35, 40, 45, 60]))

    quals.insert(5, 5)
    assert 6 == len(quals)
    assert [ 30, 35, 40,  45,  60,5] == [q.value for q in quals]
@pytest.mark.parametrize(
    "sut, region, expected",
    [
        ([30, 35, 40, 45, 60], Region(1,3), [ 35, 40, 45]),
        ([30, 35, 40, 45, 60], Region(0,3), [ 30, 35, 40, 45]),
        ([30, 35, 40, 45, 60], Region(-5,3), [ 30, 35, 40, 45]), # off the beginning should be OK
        ([30, 35, 40, 45, 60], Region(2,4), [ 40, 45, 60]),
         ([30, 35, 40, 45, 60], Region(2,6), [ 40, 45, 60]) # off the end should be OK
    ]
)
def test_trim(sut, region, expected):
    quals = QualitySequenceBuilder.of(sut)
    quals.trim(region)

    assert expected == [q.value for q in quals]

def test_replace_int():
    quals = QualitySequenceBuilder.of(bytes([30, 35, 40, 45, 60]))

    quals.replace(3, 30)
    assert 5 == len(quals)
    assert [ 30, 35, 40, 30,  60] == [q.value for q in quals]

def test_replace_qual():
    quals = QualitySequenceBuilder.of(bytes([30, 35, 40, 45, 60]))

    quals.replace(3, PhredQuality.value_of(30))
    assert 5 == len(quals)
    assert [ 30, 35, 40, 30,  60] == [q.value for q in quals]