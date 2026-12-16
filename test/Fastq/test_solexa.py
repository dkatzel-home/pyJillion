import pytest
from pyjillion.Fastq import solexa

@pytest.mark.parametrize("quality", range(0, 70))
def test_solexa_quality_conversion(quality):
    solexaValue = solexa.convertPhredToSolexa(quality)
    assert quality == solexa.convertFromSolexaToPhred(solexaValue)

def test_solexa_quality_conversion_special_cases():
    assert solexa.convertFromSolexaToPhred(-5) ==0
    assert solexa.convertPhredToSolexa(0) ==-5

    assert solexa.convertFromSolexaToPhred(-4) ==1
    assert solexa.convertPhredToSolexa(1) ==-4

    assert solexa.convertFromSolexaToPhred(-3) ==2
    assert solexa.convertFromSolexaToPhred(-2) ==2
    assert solexa.convertPhredToSolexa(2) ==-2

    assert solexa.convertFromSolexaToPhred(-1) ==3
    assert solexa.convertPhredToSolexa(3) ==-1

