
from enum import Enum, auto
import re
from collections.abc import Iterable
from functools import lru_cache
from .utils import is_iterable_instance

class CoordinateSystem(Enum):
    ZERO_BASED = auto()
    RESIDUE_BASED = auto()
    SPACED_BASED = auto()

    def get_start(self, local: int) -> int:
        if self == CoordinateSystem.ZERO_BASED:
            return local
        elif self == CoordinateSystem.RESIDUE_BASED:
            return local - 1
        elif self == CoordinateSystem.SPACED_BASED:
            return local
        else:
            raise ValueError("Unknown coordinate system")
    def get_local_start(self, zero_based: int) -> int:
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

class Region:
    def __init__(self, start, end, coordinate_system: CoordinateSystem = CoordinateSystem.ZERO_BASED):
        self.start = coordinate_system.get_start(start)
        self.end = coordinate_system.get_end(end)
        if(end < start-1):
            raise ValueError(f"End position {end} cannot make a negative length from start position {start}")

    @classmethod
    @lru_cache(maxsize=1024)
    def of(cls, start, end, coordinate_system: CoordinateSystem = CoordinateSystem.ZERO_BASED) -> Region:
        """Return Cached Region Objects instead of creating new ones. """
        return cls(start, end,coordinate_system)

    def __hash__(self) -> int:
        return hash((self.start, self.end))
    def as_range(self) -> range:
        # remember python range end is exclusive
        return range(self.start, self.end+1)
    def intersects(self, other: 'Region') -> bool:
        return not (self.end < other.start or self.start > other.end)
    def __repr__(self):
        return f"Region(start={self.start}, end={self.end})"
    def __len__(self) -> int:
        return self.end - self.start + 1
    def is_empty(self) -> bool:
        return len(self) <= 0
    def is_not_empty(self)->bool:
        return not self.is_empty()
    
    def __eq__(self, other: object) -> bool:
        if not isinstance(other, Region):
            return NotImplemented
        return self.start == other.start and self.end == other.end
    def __iter__(self):
        return iter(self.as_range())
    
    def __contains__(self, offset: int) -> bool:
        return offset >= self.start and offset <= self.end
    
    def starts_before(self, other: Region | int) -> bool:
        if isinstance(other, Region):
            return self.start < other.start
        else:
            return self.start < other
        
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
        intersection_start = max(self.start, other.start)
        intersection_end = min(self.end, other.end)
        length = intersection_end - intersection_start +1
        if length <= -1 :
            return Region(0,-1)
        return Region(intersection_start, intersection_end)
    def __format__(self, format_spec: str) -> str:
        if format_spec =="bz":
            return f"{self.start}"
        if format_spec =="ez":
            return f"{self.end}"
        if format_spec =="br":
            return "%d" % CoordinateSystem.RESIDUE_BASED.get_local_start(self.start)
        if format_spec =="er":
            return "%d" % CoordinateSystem.RESIDUE_BASED.get_local_end(self.end)
        if format_spec =="bs":
            return "%d" % CoordinateSystem.SPACED_BASED.get_local_start(self.start)
        if format_spec =="es":
            return "%d" % CoordinateSystem.SPACED_BASED.get_local_end(self.end)
        return f"{self.start +1}..{self.end +1}"

    def is_sub_region_of(self, other:Region) -> bool:
        return self.start >= other.start and self.end <= other.end
    def shift(self, amount:int) -> Region:
        return Region(self.start+amount, self.end+amount)
    def complement(self, other:Region)-> list[Region]:
        """Get the List of Regions that represents `this - other`
            This is similar to the 
            Set of all coordinates that don't intersect"""
        intersection = self.intersection(other)
        if intersection.is_empty():
            return [self]
        complemented_regions = []
        before_other = Region(self.start, intersection.start-1)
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

    # Sort regions by start position
    sorted_regions = sorted(regions, key=lambda r: (r.start, len(r)))
    merged = [sorted_regions[0]]

    for current in sorted_regions[1:]:
        last = merged[-1]
        if last.intersects(current) or last.end + 1 == current.start:
            # Merge the two regions
            merged[-1] = Region(start=last.start, end=max(last.end, current.end))
        else:
            merged.append(current)
    return merged

def create_inclusive_region(regions: Iterable[Region]) -> Region:
    it = iter(regions)

    begin = None
    end = None
    try:
       first = next(it)
       begin = first.start
       end = first.end
    except StopIteration:
       # no elements
       return Region(0,0)
    for r in it:
        if r.start < begin:
            begin = r.start
        if r.end > end:
            end = r.end
    return Region(begin, end)
    
       