
from enum import Enum, auto
import re
from collections.abc import Iterable
from functools import lru_cache
from .utils import is_iterable_instance
from typing import ClassVar

class CoordinateSystem(Enum):
    ZERO_BASED = auto()
    RESIDUE_BASED = auto()
    SPACED_BASED = auto()

    def get_begin(self, local: int) -> int:
        if self == CoordinateSystem.ZERO_BASED:
            return local
        elif self == CoordinateSystem.RESIDUE_BASED:
            return local - 1
        elif self == CoordinateSystem.SPACED_BASED:
            return local
        else:
            raise ValueError("Unknown coordinate system")
    def get_local_begin(self, zero_based: int) -> int:
        if self == CoordinateSystem.ZERO_BASED:
            return zero_based
        elif self == CoordinateSystem.RESIDUE_BASED:
            return zero_based + 1
        elif self == CoordinateSystem.SPACED_BASED:
            return zero_based
        else:
            raise ValueError("Unknown coordinate system")

    def get_end(self, local: int) -> int:
        if self == CoordinateSystem.ZERO_BASED:
            return local
        elif self == CoordinateSystem.RESIDUE_BASED:
            return local - 1
        elif self == CoordinateSystem.SPACED_BASED:
            return local -1
        else:
            raise ValueError("Unknown coordinate system")

    def get_local_end(self, zero_based: int) -> int:
        if self == CoordinateSystem.ZERO_BASED:
            return zero_based
        elif self == CoordinateSystem.RESIDUE_BASED:
            return zero_based + 1
        elif self == CoordinateSystem.SPACED_BASED:
            return zero_based + 1
        else:
            raise ValueError("Unknown coordinate system")

class RegionBuilder:
    def __init__(self, begin, end,coordinate_system: CoordinateSystem = CoordinateSystem.ZERO_BASED):
        self.begin = coordinate_system.get_begin(begin)
        self.end = coordinate_system.get_end(end)
        if(end < begin-1):
            raise ValueError(f"End position {end} cannot make a negative length from begin position {begin}")
        
    def expand_begin(self, units:int):
        self.begin -=units
        return self
    def expand_end(self, units:int):
        self.end +=units
        return self
    def contract_begin(self, units:int):
        self.begin +=units
        return self
    def contract_end(self, units:int):
        self.end -=units
        return self
    def shift(self, units:int):
        self.begin+=units
        self.end +=units
        return self
    def build(self):
        return Region.of(self.begin,self.end)
    def __repr__(self):
        return f"RegionBuilder(begin={self.begin}, end={self.end})"
    def __len__(self) -> int:
        return self.end - self.begin + 1
    def is_empty(self) -> bool:
        return len(self) <= 0
    def is_not_empty(self)->bool:
        return not self.is_empty()
    def as_range(self) -> range:
        # remember python range end is exclusive
        return range(self.begin, self.end+1)
    @classmethod
    def of_length(cls, length:int) -> RegionBuilder:
        """Create new Builder with begin value of 0 and given initial length """
        if length <0:
            raise ValueError("length can not be negative")
        return cls(0, length-1)


class Region:

    EMPTY: ClassVar["Region"]

    def __init__(self, begin, end, coordinate_system: CoordinateSystem = CoordinateSystem.ZERO_BASED):
        self.begin = coordinate_system.get_begin(begin)
        self.end = coordinate_system.get_end(end)
        if(end < begin-1):
            raise ValueError(f"End position {end} cannot make a negative length from begin position {begin}")

    

    @classmethod
    def create_empty_of(cls, begin:int) -> Region:
        return cls(begin, begin-1)
    @classmethod
    def of_length(cls, length:int, begin=0) -> Region:
        return cls(begin, length+begin-1)
    @classmethod
    @lru_cache(maxsize=1024)
    def of(cls, begin, end, coordinate_system: CoordinateSystem = CoordinateSystem.ZERO_BASED) -> Region:
        """Return Cached Region Objects instead of creating new ones. """
        return cls(begin, end,coordinate_system)

    def to_builder(self):
        return RegionBuilder(self.begin,self.end)
    def __hash__(self) -> int:
        return hash((self.begin, self.end))
    def as_range(self) -> range:
        # remember python range end is exclusive
        return range(self.begin, self.end+1)
    def intersects(self, other: 'Region') -> bool:
        return not (self.end < other.begin or self.begin > other.end)
    def __repr__(self):
        return f"Region(begin={self.begin}, end={self.end})"
    def __len__(self) -> int:
        return self.end - self.begin + 1
    def is_empty(self) -> bool:
        return len(self) <= 0
    def is_not_empty(self)->bool:
        return not self.is_empty()
    def __bool__(self):
        """
        A Region is Falsey if it is empty
        """
        return self.is_not_empty()
    def __eq__(self, other: object) -> bool:
        if not isinstance(other, Region):
            return NotImplemented
        return self.begin == other.begin and self.end == other.end
    def __iter__(self):
        return iter(self.as_range())
    
    def __contains__(self, offset: int) -> bool:
        return offset >= self.begin and offset <= self.end
    
    def starts_before(self, other: Region | int) -> bool:
        if isinstance(other, Region):
            return self.begin < other.begin
        else:
            return self.begin < other
        
    def ends_after(self, other: Region | int) -> bool:
        if isinstance(other, Region):
            return self.end > other.end
        else:
            return self.end > other
    def intersection(self, other:Region)-> Region:
        if self.is_empty():
            return self
        if other.is_empty():
            return other
        intersection_begin = max(self.begin, other.begin)
        intersection_end = min(self.end, other.end)
        length = intersection_end - intersection_begin +1
        if length <= -1 :
            return Region(0,-1)
        return Region(intersection_begin, intersection_end)
    def __format__(self, format_spec: str) -> str:
        if format_spec =="bz":
            return f"{self.begin}"
        if format_spec =="ez":
            return f"{self.end}"
        if format_spec =="br":
            return "%d" % CoordinateSystem.RESIDUE_BASED.get_local_begin(self.begin)
        if format_spec =="er":
            return "%d" % CoordinateSystem.RESIDUE_BASED.get_local_end(self.end)
        if format_spec =="bs":
            return "%d" % CoordinateSystem.SPACED_BASED.get_local_begin(self.begin)
        if format_spec =="es":
            return "%d" % CoordinateSystem.SPACED_BASED.get_local_end(self.end)
        return f"{self.begin +1}..{self.end +1}"

    def is_sub_region_of(self, other:Region) -> bool:
        return self.begin >= other.begin and self.end <= other.end
    def shift(self, amount:int) -> Region:
        return Region(self.begin+amount, self.end+amount)
    def complement(self, other:Region)-> list[Region]:
        """Get the List of Regions that represents `this - other`
            This is similar to the 
            Set of all coordinates that don't intersect"""
        intersection = self.intersection(other)
        if intersection.is_empty():
            return [self]
        complemented_regions = []
        before_other = Region(self.begin, intersection.begin-1)
        if before_other.is_not_empty():
            complemented_regions.append(before_other)
        after_other = Region(intersection.end+1, self.end)
        if after_other.is_not_empty():
            complemented_regions.append(after_other)
        return merge_regions(complemented_regions)
    
def parse_region(text:str, coordinate_system=CoordinateSystem.ZERO_BASED)-> Region:
     match1 = re.match(r"(-?\d+)\s*\.\.\s*(-?\d+)", text)
     if match1:
         return Region(int(match1.group(1)), int(match1.group(2)), coordinate_system=coordinate_system)
     match1 = re.match(r"(-?\d+)\s*-\s*(-?\d+)", text)
     if match1:
        return Region(int(match1.group(1)), int(match1.group(2)), coordinate_system=coordinate_system)
     match1 = re.match(r"(-?\d+)\s*,\s*(-?\d+)", text)
     if match1:
        return Region(int(match1.group(1)), int(match1.group(2)), coordinate_system=coordinate_system)
     raise ValueError(f"could not parse region from {text}")
     
def merge_regions(regions: list[Region]) -> list[Region]:
    if not regions:
        return []

    # Sort regions by begin position
    sorted_regions = sorted(regions, key=lambda r: (r.begin, len(r)))
    merged = [sorted_regions[0]]

    for current in sorted_regions[1:]:
        last = merged[-1]
        if last.intersects(current) or last.end + 1 == current.begin:
            # Merge the two regions
            merged[-1] = Region(begin=last.begin, end=max(last.end, current.end))
        else:
            merged.append(current)
    return merged

Region.EMPTY = Region(0,-1)

def create_inclusive_region(regions: Iterable[Region]) -> Region:
    it = iter(regions)

    begin = None
    end = None
    try:
       first = next(it)
       begin = first.begin
       end = first.end
    except StopIteration:
       # no elements
       return Region(0,0)
    for r in it:
        if r.begin < begin:
            begin = r.begin
        if r.end > end:
            end = r.end
    return Region(begin, end)
    
       