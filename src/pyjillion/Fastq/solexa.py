from math import log, pow
from functools import lru_cache

SOLEXA_2_PHRED = {-5 : 0, -4:1, -3:2, -2:2, -1:3 }
PHRED_2_SOLEXA = {0:-5, 1:-4, 2:-2, 3:-1}

@lru_cache(maxsize=128)
def convertFromSolexaToPhred(q:int) -> int:
    """
    Convert a solexa quality value into the more common Phred Quality equivalent.  
    Since Solexa values do not use the same scale as Phred qualities, multiple 
    low solexa values map to the same Phred value.  
    
    Therefore, it is not possible to always convert a solexa value into a
    quality value and then back into the original solexa value.
    """
    mapped = SOLEXA_2_PHRED.get(q)
    if mapped is None:
        return round(10 * log(1 + pow(10, q/10))/log(10));
    return mapped

@lru_cache(maxsize=128)
def convertPhredToSolexa(q:int) -> int:
    """
    Convert a solexa quality value into the more common Phred Quality equivalent.  
    Since Solexa values do not use the same scale as Phred qualities, multiple 
    low solexa values map to the same Phred value.  
    
    Therefore, it is not possible to always convert a solexa value into a
    quality value and then back into the original solexa value.
    """
    mapped = PHRED_2_SOLEXA.get(q)
    if mapped is None:
        return round(10 * log(pow(10, q/10) -1)/log(10));
    return mapped
        

