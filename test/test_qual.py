import pytest
import math
from pyjillion.qual import PhredQuality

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