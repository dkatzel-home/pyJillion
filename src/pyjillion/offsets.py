
import array
from pyjillion.region import Region
from bisect import bisect_left, bisect_right, insort_left
from more_itertools import peekable
import copy

class Offsets:
    def __init__(self, values:list[int]):

        self.offsets = array.array('I', values)

    def __eq__(self, other:object):
        if not isinstance(other, Offsets):
            return False
        return self.offsets==other.offsets
    def __repr__(self):
        return f"{self.offsets}"
    def __len__(self):
        return len(self.offsets)
    def __iter__(self):
        return iter(self.offsets)
    def __getitem__(self, i:int):
        return self.offsets[i]
    def copy(self) ->Offsets:
        return Offsets([i for i in self.offsets])
    def clear(self):
        self.offsets.clear()
    def contains(self, o:int):
        return self._binary_search(o) >=0
    def _binary_search(self, o:int, after=False):
        """Search the sorted offsets for the given value, if found return the index,
        else, return `-index -1`.  Note that this will guarentee that all indexes found will be `>=0`"""
        
        idx = bisect_left(self.offsets, o)
        if idx < len(self.offsets) and self.offsets[idx] == o:
            if after:
                return idx+1
            return idx
        return -idx -1
    def append(self, v:int):
        """Adds the given SORTED value to the end of these offsets.  
        WARNING: This function should only be used when data to KNOWN to be sorted so we
        can safely append to the list.  Should only be used in specific circumstances 
        when performance is critical and we know the data is sorted correctly."""
        self.offsets.append(v)
    def add(self, v:int):
        """Adds the given value to the set of Offsets and puts it in the correct
        sorted position WITHOUT SHIFTING DOWNSTREAM VALUES"""
        insort_left(self.offsets,v)
    def add_and_shift(self, v:int):
        left = self._binary_search(v)
        if left <0:
            left = -left -1
        self.offsets.insert(left, v)
        for i, val in enumerate(self.offsets[left+1:]):
            self.offsets[i+left+1] = val +1
    def reverse_coordinates(self, length:int):
        """Reverse all the positions in this Offsets using the given sequence length.
        This is used to flip the positions of a sequence when reverse complementing"""
        
        for i, v in enumerate(self.offsets):
            self.offsets[i] = length-v-1
        self.offsets.reverse()
    def shift(self, amount:int):
        """Shift all values by the given amount"""
        if(amount ==0):
            return
        for i, val in enumerate(self.offsets):
            self.offsets[i] = val +amount

    def remove(self, v:int):
        """Remove an offset if it exists, all other offset values are unchanged"""
        left = self._binary_search(v)
        if(left >=0):
            self.offsets.remove(v)
    def remove_and_shift(self, v:int):
            """Remove an offset if it exists, all adjust all downstream offsets by 1 eitherway"""
            left = self._binary_search(v)
            if(left >=0):
                self.offsets.remove(v)
            else:
                left=-left -1

            for i, val in enumerate(self.offsets[left:]):
                self.offsets[i+left] = val -1

    def compute_insertion_point(self, offset:int, after=False)->int:
        left = self._binary_search(offset, after)
        if left <0:
            left = -left -1
        return left
    def intersection(self, region:Region) -> Offsets:
        """Create a New Offsets object that only contains the offset values that 
        intersect with the Region values.  The Region coordinates are NOT offsets into
        this internal array but genome positions"""
        left = self._binary_search(region.begin)
        right = self._binary_search(region.end)

        if left <0:
            left = -left -1
        if right <0:
            right = -right -2
        right = min(right, len(self.offsets))
        return Offsets(self.offsets[left:right+1].tolist())
    def to_list(self):
        return self.offsets.tolist()
    def ungap(self, gaps:Offsets):
        num_gaps = len(gaps)
        if num_gaps ==0:
            return
        shift_size=0
        i=0
        it = peekable(gaps)
        length = len(self)
        while i < length:
            current_offset = self.offsets[i]
             #offsets shouldn't ever be negative
            while (next_gap := it.peek(-1)) != -1 :
                
                if next_gap < current_offset:
                    shift_size+=1
                    next(it)

                else:
                    break
            self.offsets[i]-=shift_size
            i+=1

    @classmethod
    def from_sorted(cls, values:list[int]):
        return Offsets(values)
    @classmethod
    def from_unsorted(cls, values:list[int]):
        return Offsets(sorted(values))