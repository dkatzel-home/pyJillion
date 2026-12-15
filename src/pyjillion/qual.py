
import math
from functools import lru_cache

class PhredQuality:
    value:int
    def __init__(self, value:int):
        if(value<0 or value >100):
            raise ValueError(f"Invalid PhredQuality value {value}")
        self.value=value
    def compute_error_propability(self):
        """Get the error probability that a basecall of this phred value is incorrectly called. 
        
        Returns `10^(-value/10)}`"""
        return math.pow(10, -self.value/10)
    def __eq__(self, other:object):
        if not isinstance(other, PhredQuality):
            return NotImplemented
        return self.value == other.value
    def __lt__(self, other):
        if not isinstance(other, PhredQuality):
            return NotImplemented
        return self.value < other.value
    @classmethod
    @lru_cache(maxsize=128)
    def value_of(cls, quality: int):
        return PhredQuality(quality)

class QualitySequenceBuilder:
    def __init__(self, quals:bytearray):
        self.quals = bytearray
    
