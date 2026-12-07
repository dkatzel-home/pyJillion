
from enum import Enum, auto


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

    def get_end(self, local: int) -> int:
            if self == CoordinateSystem.ZERO_BASED:
                return local
            elif self == CoordinateSystem.RESIDUE_BASED:
                return local - 1
            elif self == CoordinateSystem.SPACED_BASED:
                return local -1
            else:
                raise ValueError("Unknown coordinate system")
    def as_range(self, start: int, end: int) -> range:
        return range(self.get_start(start), self.get_end(end) + 1)
class Region:
    def __init__(self, start, end, coordinate_system: CoordinateSystem = CoordinateSystem.ZERO_BASED):
        self.start = start
        self.end = end
        self.coordinate_system = coordinate_system
        if(end < start-1):
            raise ValueError(f"End position {end} cannot make a negative length from start position {start}")

    def as_range(self) -> range:
        return self.coordinate_system.as_range(self.start, self.end)
    def intersects(self, other: 'Region') -> bool:
        return not (self.end < other.start or self.start > other.end)
    def __repr__(self):
        return f"Region(start={self.start}, end={self.end}, coordinate_system={self.coordinate_system})"
    def __len__(self) -> int:
        return self.end - self.start + 1
    def is_empty(self) -> bool:
        return len(self) <= 0
    def __eq__(self, other: object) -> bool:
        if not isinstance(other, Region):
            return NotImplemented
        return self.start == other.start and self.end == other.end and self.coordinate_system == other.coordinate_system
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
            merged[-1] = Region(start=last.start, end=max(last.end, current.end), coordinate_system=last.coordinate_system)
        else:
            merged.append(current)
    return merged