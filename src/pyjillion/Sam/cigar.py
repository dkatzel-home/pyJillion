from enum import Enum, auto
from typing import Self
from pyjillion.region import Region
from more_itertools import peekable


class ClipType(Enum):
    RAW= auto()
    SOFT = auto()
    HARD = auto()

class CigarOperation(Enum):
    ALIGNMENT_MATCH = "M"
    INSERTION = "I"
    DELETION ="D"
    SKIPPED ="N"
    SOFT_CLIP = "S"
    HARD_CLIP ="H"
    PADDING= "P"
    SEQUENCE_MATCH ="="
    SEQUENCE_MISMATCH= "X"

    def is_clip(self):
        return self.value=="S" or self.value =="H"

class CigarElement:
    length:int
    op:CigarOperation

    def __init__(self, op:CigarOperation, length:int):
        if length <0:
            raise ValueError(f"element length can not be negative")
        self.length = length
        self.op = op

    def __len__(self):
        return self.length
    def __eq__(self, other):
        if not isinstance(other, CigarElement):
            return NotImplemented
        return self.length == other.length and self.op == other.op
    def __hash__(self):
        return hash((self.op, self.length))
    def __str__(self):
        return f"{self.length}{self.op.value}"
    def __repr__(self):
        return str(self)
        

class Cigar:
    elements:list[CigarElement]

    def __init__(self, elements:list[CigarElement]):
        self.elements = elements

    def __eq__(self, other):
        if not isinstance(other, Cigar):
            return NotImplemented
        return self.elements == other.elements
    def __len__(self):
        length=0
        for e in self.elements:
            length +=len(e)
        return length

    def __getitem__(self, key):
        if isinstance(key, slice):
            return Cigar(self.elements[key])
        return self.elements[key]

    def __iter__(self):
        return iter(self.elements)

    def to_builder(self) ->CigarBuilder:
        return CigarBuilder(self.elements.copy())

    def __str__(self):
        return "".join([ str(e) for e in self.elements])

    @classmethod
    def parse(cls, cigar_string:str)->Cigar|None:
        has_whitespace = any(c.isspace() for c in cigar_string) 
        
        if has_whitespace:
            s = "".join(cigar_string.split())
        else:
            s = cigar_string
        if not s:
            raise ValueError(f"Cigar can not be empty")
        if s == "*":
            return None
        builder = CigarBuilder([])
        it = peekable(iter(s))

        while it.peek(None) is not None:
            length=0
            while True:
                n = next(it)
                if n.isdigit():
                    length = length*10 + int(n)
                else:
                    if not length:
                        raise ValueError(f"invalid cigar string {cigar_string}")
                    builder.add(CigarElement(CigarOperation(n), length))
                    break
        return builder.build()



def _merge(l:list[CigarElement]) ->list[CigarElement]:
    current_length=0
    current_op=None
    merged = []
    for e in l:
        if e.op == current_op:
            current_length+=e.length
        else:
            if current_op is not None and current_length >0:
                merged.append(CigarElement(current_op, current_length))
            current_op = e.op
            current_length = e.length

    if current_op is not None and current_length >0:
        merged.append(CigarElement(current_op, current_length))
    return merged

class CigarBuilder:
    elements:list[CigarElement]

    def __init__(self, elements:list[CigarElement]):
        self.elements = elements

    def __getitem__(self, key):
        if isinstance(key, slice):
            return CigarBuilder(self.elements[key])
        return self.elements[key] 
    
    def add(self, element:CigarElement)->Self:
        self.elements.append(element)
        return self

    def build(self)->Cigar:
        return Cigar(self.elements.copy())

    def merge(self) -> Self:
        """ Merge consecutive operations together for example 15M15M -> 30M"""
        self.elements = _merge(self.elements)
        return self
    
    def trim(self, validRange:Region)->Self:
        """
         Update this Cigar to soft clip beyond the given valid range.  Any Hard Clips, if present will remain in place beyond the soft clips.
        """
        new_elements = []
        valid_length = len(validRange)
        deletion_or_padding = {CigarOperation.DELETION, CigarOperation.PADDING}
        if(len(validRange) ==0):
            # trim everything!
            for e in self.elements:
                if e.op.is_clip() or e.op == CigarOperation.SKIPPED:
                    new_elements.append(e)
                elif e.op != CigarOperation.PADDING and e.op != CigarOperation.DELETION:
                    new_elements.append(CigarElement(CigarOperation.SOFT_CLIP, e.length))
            self.elements = _merge(new_elements)
            return self
        else:
            left_remaining = validRange.begin
            it = peekable(iter(self.elements))
            split_element_in_first_valid_range=False
            while left_remaining >0 and it.peek(default=None) is not None:
                e = next(it)
                if e.op.is_clip():
                    new_elements.append(e)
                    left_remaining-= len(e)
                elif e.op not in deletion_or_padding:
                    # deletions and padding with respect to the reference
                    # or other reads should be ignored

                    if left_remaining < len(e):
                        # the amount left ends here - split it!
                        split_element_in_first_valid_range = True
                        new_elements.append(CigarElement(CigarOperation.SOFT_CLIP, left_remaining))
                        remainder = len(e) - left_remaining
                        if remainder <= valid_length:
                            new_elements.append(CigarElement(e.op, remainder))
                            valid_length-= remainder
                        else:
                            new_elements.append(CigarElement(e.op, valid_length))
                            new_elements.append(CigarElement(CigarOperation.SOFT_CLIP, remainder - valid_length))
                            valid_length =0
                        left_remaining = 0
                    else:
                        # trim off this element by replacing it with soft clipping
                        new_elements.append(CigarElement(CigarOperation.SOFT_CLIP, e.length))
                        left_remaining -= e.length
            # here we are done trimming off the left side
            # Bug fix in Jillion 2023-02-03
            # need to check if next element is a deletion

            while not split_element_in_first_valid_range and it.peek(default=None)is not None and it.peek().op in deletion_or_padding:
                next(it)

            # we are now in valid range

            while it.peek(default=None) is not None and valid_length >0:
                e = next(it)
                if e.op in deletion_or_padding:
                    # we are in the valid range so we should keep them
                    # but don't count these towards valid length
                     new_elements.append(e)
                     continue
                if valid_length <= len(e):
                    # last valid cigar element
                    new_elements.append(CigarElement(e.op, valid_length))
                    trim_length = len(e) - valid_length
                    if trim_length>0:
                        new_elements.append(CigarElement(CigarOperation.SOFT_CLIP, trim_length))
                    valid_length =0
                else:
                    new_elements.append(e)
                    valid_length -= len(e)
            # trim the rest
            for e in it:
                if e.op in deletion_or_padding:
                    # deletion and padding should be ignored when outside valid range
                    # when trimming
                    continue
                if e.op.is_clip():
                    # keep clips as is
                    new_elements.append(e)
                else:
                    new_elements.append(CigarElement(CigarOperation.SOFT_CLIP, len(e)))

            self.elements = _merge(new_elements)
            return self