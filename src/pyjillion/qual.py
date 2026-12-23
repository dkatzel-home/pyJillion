
import math
from functools import lru_cache
from typing import Iterable
from pyjillion.region import Region
from pyjillion.utils import is_iterable_instance
from typing import Protocol

class QualityTrimmer(Protocol):
    def compute_good_quality_region(self, quals:QualitySequence)->Region:
        ...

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
        if isinstance(other, PhredQuality):
            return self.value < other.value
        if isinstance(other, int):
            return self.value < other
        return NotImplemented
    def __le__(self, other):
        if isinstance(other, PhredQuality):
            return self.value <= other.value
        if isinstance(other, int):
            return self.value <= other 
        return NotImplemented
    def __gt__(self, other):
        if isinstance(other, PhredQuality):
            return self.value > other.value
        if isinstance(other, int):
            return self.value > other
        return NotImplemented
    def __ge__(self, other):
        if isinstance(other, PhredQuality):
            return self.value >= other.value
        if isinstance(other, int):
            return self.value >= other
        return NotImplemented 
    @classmethod
    @lru_cache(maxsize=128)
    def value_of(cls, quality: int):
        return PhredQuality(quality)

class QualitySequence:
    def __init__(self, quals:Iterable[int]):
        self.quals = bytes(quals)

    def to_builder(self) -> QualitySequenceBuilder:
        return QualitySequenceBuilder(bytearray(self.quals))
    
    def reverse(self)-> QualitySequence:
        """Create a new QualitySequence with the values in this sequence reversed."""
        return self.to_builder().reverse().build()
    def __eq__(self, other:object):
        if not isinstance(other, QualitySequence):
            return NotImplemented
        return self.quals == other.quals
    def __len__(self) -> int:
        return len(self.quals)

    def trim(self, region:Region)->QualitySequence:
        return self.to_builder().trim(region).build()
    def __str__(self):
        return str(list(self.quals))
    def __repr__(self):
            return str(list(self.quals))
    def __reversed__(self):
        offset =len(self.quals)-1
        while offset >=0:
            yield PhredQuality.value_of(self.quals[offset])
            offset -= 1
    def iter_raw_reversed(self):
        """
        Iterate over the qualities in reverse order
        as their raw int values not as PhredQualities
        """
        offset =len(self.quals)-1
        while offset >=0:
            yield self.quals[offset]
            offset -= 1
    @classmethod
    def of(cls, qualities:Iterable[int]) ->QualitySequence:
        if isinstance(qualities, QualitySequence):
            return qualities
        if is_iterable_instance(qualities):
            return QualitySequence(qualities)
        raise ValueError(f"unknown input type {type(qualities)}")
    
    def __getitem__(self, index: int) -> PhredQuality:
        return PhredQuality.value_of(self.quals[index])

    def __iter__(self):
        offset =0
        while offset < len(self.quals):
            yield PhredQuality.value_of(self.quals[offset])
            offset += 1
    def iter_raw(self):
        """
        Iterate over the qualities
        as their raw int values not as PhredQualities
        """
        offset =0
        while offset < len(self.quals):
            yield PhredQuality.value_of(self.quals[offset])
            offset += 1


class QualitySequenceBuilder:
    def __init__(self, quals:Iterable[int]):
        self.quals = bytearray(quals)

    def reverse(self)-> QualitySequenceBuilder:
        self.quals.reverse()
        return self
    def __eq__(self, other:object):
        if not isinstance(other, QualitySequenceBuilder):
            return NotImplemented
        return self.quals == other.quals
    def __len__(self) -> int:
        return len(self.quals)
    def build(self)->QualitySequence:
        return QualitySequence(bytes(self.quals))
    
    def append(self, q: int|PhredQuality)->QualitySequenceBuilder:
        
        if isinstance (q,PhredQuality):
             self.quals.append(q.value)
        else:
            self.quals.append(q)
        return self
    def prepend(self, q: int|PhredQuality)->QualitySequenceBuilder:
            
        return self.insert(0, q)
    def insert(self, offset:int, q: int|PhredQuality)->QualitySequenceBuilder:
        length = len(self)
        if(offset <0 or offset > length):
            raise ValueError(f"Offset {offset} out of bounds of seq with length {length}")
        if isinstance (q,PhredQuality):
                self.quals.insert(offset,q.value)
        else:
            self.quals.insert(offset, q)
        return self
    def trim(self, region:Region) ->QualitySequenceBuilder:
        before = Region(0, max(-1,region.begin-1))
        after = Region(min(len(self), region.end+1), len(self)-1)
        if after.is_not_empty():
            del self.quals[after.begin: after.end+1]
        if before.is_not_empty():
            del self.quals[before.begin:before.end+1]
        return self
    def replace(self, offset:int, q: int|PhredQuality)->QualitySequenceBuilder:
        length = len(self)
        if(offset <0 or offset >= length):
            raise ValueError(f"Offset {offset} out of bounds of seq with length {length}")
        if isinstance (q,PhredQuality):
                self.quals[offset]=q.value
        else:
            self.quals[offset] = q
        return self
    
    @classmethod
    def of(cls, qualities: Iterable[int]) ->QualitySequenceBuilder:
        
        return QualitySequenceBuilder(bytearray(qualities))
    
    def __getitem__(self, index: int) -> PhredQuality:
        return PhredQuality.value_of(self.quals[index])

    def __iter__(self):
        offset =0
        while offset < len(self.quals):
            yield PhredQuality.value_of(self.quals[offset])
            offset += 1
