from enum import Enum
from typing import Iterator, Protocol, runtime_checkable

from pyjillion.region import Region
from pyjillion.offsets import Offsets

class Nucleotide(Enum):
    A = "A"
    C = "C"
    G = "G"
    T = "T"
    N = "N"
    GAP = "-"
    R = "R"
    Y = "Y"
    S = "S"
    W = "W"
    K = "K"
    M = "M"
    B = "B"
    D = "D"
    H = "H"
    V = "V"



    
    @classmethod
    def from_string(cls, label: str)-> Nucleotide|None:
        return _CHAR_TO_NUC.get(label.upper())


    @classmethod
    def parse_string(cls, seq:str, default_value:None|Nucleotide=None)-> list[Nucleotide]:
        l = []
        for n in [c for c in seq if  not c.isspace()]:
            
            parsed = Nucleotide.from_string(n)
            if parsed == None and default_value is not None:
                parsed = default_value
            if parsed:
                l.append(parsed)
        return l
    # Dunder method for custom string formatting
    def __str__(self) -> str:
        return self.value

    def is_gap(self) -> bool:
        return self == Nucleotide.GAP
    def is_ambiguity(self) -> bool:
        return self not in {Nucleotide.A, Nucleotide.C, Nucleotide.G, Nucleotide.T, Nucleotide.GAP}
    
    def complement(self) -> Nucleotide:
        
        return _REVERSE_COMPLEMENT_MAPPING[self]
    def matches(self, other:Nucleotide) -> bool:
        bases = _AMBIGUITY_TO_CONSTIUENT.get(self, {})
        return other in bases


_CHAR_TO_NUC ={
    "A" : Nucleotide.A,
    "C": Nucleotide.C,
    "G": Nucleotide.G,
    "T": Nucleotide.T,
    "N": Nucleotide.N,
    "-": Nucleotide.GAP,
    "R": Nucleotide.R,
    "Y": Nucleotide.Y,
    "S": Nucleotide.S,
    "W": Nucleotide.W,
    "K": Nucleotide.K,
    "M": Nucleotide.M,
    "B": Nucleotide.B,
    "D": Nucleotide.D,
    "H": Nucleotide.H,
    "V": Nucleotide.V,

    #consed gap
    "*": Nucleotide.GAP,

    # treat X as N
    "X": Nucleotide.N
}

_REVERSE_COMPLEMENT_MAPPING = {
                Nucleotide.T:  Nucleotide.A,
                Nucleotide.A:  Nucleotide.T,
                Nucleotide.C: Nucleotide.G,
                Nucleotide.G: Nucleotide.C,
                Nucleotide.N: Nucleotide.N,
                Nucleotide.GAP: Nucleotide.GAP,
                Nucleotide.R: Nucleotide.Y,
                Nucleotide.Y: Nucleotide.R,
                Nucleotide.S: Nucleotide.S,
                Nucleotide.W: Nucleotide.W,
                Nucleotide.K: Nucleotide.M,
                Nucleotide.M: Nucleotide.K,
                Nucleotide.B: Nucleotide.V,
                Nucleotide.D: Nucleotide.H,
                Nucleotide.H: Nucleotide.D,
                Nucleotide.V: Nucleotide.B,
            }

_AMBIGUITY_TO_CONSTIUENT = {
    Nucleotide.W : {Nucleotide.A, Nucleotide.T},
    Nucleotide.M :{Nucleotide.A, Nucleotide.C},

    Nucleotide.R : {Nucleotide.A, Nucleotide.G},
    Nucleotide.S : {Nucleotide.C, Nucleotide.G},

    Nucleotide.Y :{Nucleotide.C, Nucleotide.T},
    Nucleotide.K :{Nucleotide.G, Nucleotide.T},

    Nucleotide.V :{Nucleotide.A, Nucleotide.C, Nucleotide.G},
    Nucleotide.H :{Nucleotide.A, Nucleotide.C, Nucleotide.T},
    Nucleotide.D :{Nucleotide.A, Nucleotide.G, Nucleotide.T},
    Nucleotide.B :{Nucleotide.C, Nucleotide.G, Nucleotide.T},

    Nucleotide.A: {Nucleotide.A},
    Nucleotide.C: {Nucleotide.C},
    Nucleotide.G: {Nucleotide.G},
    Nucleotide.T: {Nucleotide.T},

    Nucleotide.GAP: {Nucleotide.GAP},

    Nucleotide.N : {n for n in Nucleotide if n != Nucleotide.GAP}
}

@runtime_checkable
class NucleotideSequence(Protocol):
    def __len__(self) -> int:
        ...
    def ungapped_length(self)-> int:
        ...
    def __getitem__(self, index: int) -> Nucleotide:
        ...

    def __iter__(self) -> Iterator[Nucleotide]:
        ...
    def reverse_complement(self) -> NucleotideSequence:
        ...
    def num_gaps(self) -> int:
        ...
    def has_gaps(self) -> bool:
        ...
    def gap_offsets(self)-> Offsets:
        ...
    def has_ns(self) -> bool:
        ...
    def num_ns(self) -> int:
        ...
    def get_ungapped_offset(self, offset:int) -> int:
        ...
    def trim(self, region: Region) -> NucleotideSequence:
        return NucleotideSequenceBuilder([self[i] for i in region.as_range()]).build()
    def ungap(self) -> NucleotideSequence:
        ...    
    def __eq__(self, other: object) -> bool:
        if not isinstance(other, NucleotideSequence):
            return NotImplemented
        return str(self) == str(other)
    def to_builder(self) -> NucleotideSequenceBuilder:
        ...
    def __repr__(self)->str:
        return str(self)
    @classmethod
    def of(cls, seq):
        if isinstance(seq, NucleotideSequence):
            return seq
        return NucleotideSequenceBuilder(Nucleotide.parse_string(seq)).build()
    @classmethod
    def from_list(cls, seq: list[Nucleotide]):
        return NucleotideSequenceBuilder(seq).build()
    


class DefaultNucleotideSequence(NucleotideSequence):
    def __init__(self, sequence: list[Nucleotide], gaps:Offsets, ns:Offsets, ambiguities:Offsets):
        self._sequence = sequence
        self.gaps =gaps
        self.ns = ns
        self.ambiguities=ambiguities

    def __len__(self) -> int:
        return len(self._sequence)

    
    def __getitem__(self, index: int) -> Nucleotide:
        return self._sequence[index]

    def __iter__(self):
        offset =0
        while offset < len(self._sequence):
            yield self._sequence[offset]
            offset += 1
    def reverse_complement(self) -> NucleotideSequence:
        length = len(self)
        rev_gaps = self.gaps.copy()
        rev_gaps.reverse_coordinates(length)

        rev_ns = self.ns.copy()
        rev_ns.reverse_coordinates(length)

        rev_ambs = self.ambiguities.copy()
        rev_ambs.reverse_coordinates(length)

        return DefaultNucleotideSequence([n.complement() for n in reversed(self._sequence)], rev_gaps, rev_ns, rev_ambs)

    def ungap(self) -> NucleotideSequence:
        if not self.has_gaps():
            return self
        return _NoGapsNucleotideSequence([n for n in self if n != Nucleotide.GAP])
      
    def num_gaps(self) -> int:
        return len(self.gaps)

    def has_gaps(self) -> bool:
        return len(self.gaps) >0
    def gap_offsets(self) ->Offsets:
        return self.gaps.copy()
    def has_ns(self) -> bool:
        return len(self.ns) >0

    def num_ns(self) -> int:
        return len(self.ns)

    def ungapped_length(self) -> int:
        return len(self) - self.num_gaps()
    def __str__(self) -> str:
        return "".join(str(n) for n in self._sequence)
    def to_builder(self) -> NucleotideSequenceBuilder:
        return NucleotideSequenceBuilder(self._sequence.copy())
    def get_ungapped_offset(self, offset:int) -> int:
        num_gaps_before = self.gaps.compute_insertion_point(offset, after=True)
        return min(len(self._sequence)-1, offset - num_gaps_before)
    
    

class _NoGapsNucleotideSequence(DefaultNucleotideSequence):
    def __init__(self, sequence: list[Nucleotide]):
        self._sequence = sequence
    def get_ungapped_offset(self, offset:int) -> int:
        return max(0, min(offset, len(self)-1))
    def gap_offsets(self) ->Offsets:
        return Offsets([])
    def num_gaps(self) -> int:
        return 0
    def has_gaps(self) -> bool:
        return False
    def ungapped_length(self) -> int:
        return self.__len__()
    def reverse_complement(self) -> NucleotideSequence:
        return _NoGapsNucleotideSequence([n.complement() for n in reversed(self._sequence)])
    
class _ACGTOnlyNucleotideSequence(DefaultNucleotideSequence):
    def __init__(self, sequence: list[Nucleotide]):
        self._sequence = sequence
    def get_ungapped_offset(self, offset:int) -> int:
         return max(0, min(offset, len(self)-1))
    def gap_offsets(self) ->Offsets:
        return Offsets([])     
    def num_gaps(self) -> int:
        return 0
    def has_gaps(self) -> bool:
        return False
    def ungapped_length(self) -> int:
        return self.__len__()
    def has_ns(self) -> bool:
        return False
    def num_ns(self) -> int:
        return 0
    def reverse_complement(self) -> NucleotideSequence:

        return _NoGapsNucleotideSequence([n.complement() for n in reversed(self._sequence)])

class NucleotideSequenceBuilder:
    def __init__(self, sequence: list[Nucleotide]|None = None):
        if sequence:
            self.sequence = sequence
        else:
            self.sequence = []
        self.gaps=Offsets([])
        self.amb =Offsets([])
        self.ns =Offsets([])
        self._updateStats(self.sequence)

    
    @classmethod
    def of(cls, seq) ->NucleotideSequenceBuilder:
        return NucleotideSequenceBuilder(Nucleotide.parse_string(seq))
    @classmethod
    def from_list(cls, seq: list[Nucleotide]) ->NucleotideSequenceBuilder:
        return NucleotideSequenceBuilder(seq)
    def __len__(self)->int :
        return len(self.sequence)
    def __repr__(self)->str:
        return str(self)
    
    def __getitem__(self, index: int) -> Nucleotide:
        return self.sequence[index]

    def __iter__(self):
        offset =0
        while offset < len(self.sequence):
            yield self.sequence[offset]
            offset += 1
    def trim(self, region:Region)->NucleotideSequenceBuilder:
        if(region.is_empty()):
            #no change?
            return self
        
        # delete the downstream
        self.gaps = self.gaps.intersection(region)
        self.gaps.shift(-region.begin)

        self.amb = self.amb.intersection(region)
        self.amb.shift(-region.begin)

        self.ns = self.ns.intersection(region)
        self.ns.shift(-region.begin)

        del self.sequence[region.end+1:]
        del self.sequence[:region.begin]
        return self

    def append(self,base:Nucleotide|str|list[Nucleotide])->NucleotideSequenceBuilder:
        if isinstance(base, Nucleotide):
            return self._appendNuc(base)
        if isinstance(base, list):
            return self._appendList(base)
        if isinstance(base, str):
            return self._appendStr(base)
        raise ValueError(f"unknown type to append {base}")
    
    def _appendStr(self,base:str) -> NucleotideSequenceBuilder:
        return self._appendList(Nucleotide.parse_string(base))
    def _appendNuc(self,base:Nucleotide) -> NucleotideSequenceBuilder:
        self._updateStats([base], shift=len(self.sequence))
        self.sequence.append(base)
        return self
    
    def _appendList(self,base:list[Nucleotide]) -> NucleotideSequenceBuilder:
        self._updateStats(base, shift=len(self.sequence))
        
        self.sequence.extend(base)
        return self
    
    def insert(self,offset:int, base:Nucleotide|str|list[Nucleotide])->NucleotideSequenceBuilder:
        length = len(self.sequence)
        if offset > length:
            raise ValueError(f"insertion offset {offset} is beyond seq length {length}")
        if offset < 0:
             raise ValueError(f"insertion offset {offset} can not be negative")
        if offset ==0:
            return self.prepend(base)
        if offset == length:
            return self.append(base)
        
        if isinstance(base, Nucleotide):
            return self._insertNuc(offset,base)
        if isinstance(base, list):
            return self._insertList(offset,base)
        if isinstance(base, str):
            return self._insertStr(offset, base)
        raise ValueError(f"unknown type to insert {base}")
    def prepend(self,base:Nucleotide|str|list[Nucleotide])->NucleotideSequenceBuilder:
        if isinstance(base, Nucleotide):
            return self._prependNuc(base)
        if isinstance(base, list):
            return self._prependList(base)
        if isinstance(base, str):
            return self._prependStr(base)
        raise ValueError(f"unknown type to prepend {base}")

    def _insertStr(self,offset:int, base:str) -> NucleotideSequenceBuilder:
        return self._insertList(offset,Nucleotide.parse_string(base))
    
    def _prependStr(self,base:str) -> NucleotideSequenceBuilder:
        return self._prependList(Nucleotide.parse_string(base))
    def _prependNuc(self,base:Nucleotide) -> NucleotideSequenceBuilder:
        self._updateStats([base], shift=len(self.sequence))
        self.sequence.insert(0, base)
        return self
    def _insertNuc(self,offset:int, base:Nucleotide) -> NucleotideSequenceBuilder:
        return self._insertList(offset, [base])

    def reverse_complement(self) ->NucleotideSequenceBuilder:
        """Reverse and Complement the Nucleotides in this sequence"""
        self.sequence = [n.complement() for n in reversed(self.sequence)]
        length = len(self.sequence)
        self.gaps.reverse_coordinates(length)
        self.ns.reverse_coordinates(length)
        self.amb.reverse_coordinates(length)
        return self
    def reverse(self) ->NucleotideSequenceBuilder:
        """Reverse the Nucleotides BUT DO NOT COMPLEMENT THEM"""
        self.sequence.reverse()
        length = len(self.sequence)
        self.gaps.reverse_coordinates(length)
        self.ns.reverse_coordinates(length)
        self.amb.reverse_coordinates(length)
        return self

    def _remove_from_stats(self, offset:int):
        self.gaps.remove(offset)
        self.amb.remove(offset)
        self.ns.remove(offset)
    def replace(self, offset:int, base:Nucleotide|str)->NucleotideSequenceBuilder:
        length = len(self)
        if offset <0 or offset > length :
            raise ValueError(f"Offset {offset} out of bounds of seq with length {length}")
        if isinstance(base, str):
            if len(base) ==1:
                parsed = Nucleotide.parse_string(base)
                if len(parsed) !=1:
                    raise ValueError(f"Must be valid base for '{base}")
                return self._replace_single(offset,parsed[0])
            raise NotImplementedError
        return self._replace_single(offset, base)
    def _replace_single(self, offset: int, base: Nucleotide) -> NucleotideSequenceBuilder:    
        self._remove_from_stats(offset)

        self.sequence[offset] = base
        if base.is_gap():
            self.gaps.add(offset)
        elif base == Nucleotide.N:
            self.ns.add(offset)
        elif base.is_ambiguity():
            self.amb.add(offset)
        return self
    
    def _insertList(self,offset:int, base:list[Nucleotide]) -> NucleotideSequenceBuilder:
        
        for i, n in enumerate(base):
            if n.is_gap():
                self.gaps.add_and_shift(i+offset)
            elif n == Nucleotide.N:
                self.ns.add_and_shift(i+offset)
            elif n.is_ambiguity():
                self.amb.add_and_shift(i+ offset)
        
        self.sequence[offset:offset]=base
        return self
    def _prependList(self,base:list[Nucleotide]) -> NucleotideSequenceBuilder:
        shift_amount = len(base)
        self.gaps.shift(shift_amount)
        self.ns.shift(shift_amount)
        self.amb.shift(shift_amount)

        for i, n in enumerate(base):
            if n.is_gap():
                self.gaps.add(i)
            elif n == Nucleotide.N:
                self.ns.add(i)
            elif n.is_ambiguity():
                self.amb.add(i)
        
        self.sequence[:0]=base
        return self
    
    def __str__(self) -> str:
        return "".join(str(n) for n in self.sequence)
    def _updateStats(self, s:list[Nucleotide], shift=0, shift_downstream=False):
        gaps=[]
        ns=[]
        amb =[]
        for i, n in enumerate(s):
            if n.is_gap():
                gaps.append(i+shift)
            elif n == Nucleotide.N:
                ns.append(i+shift)
            elif n.is_ambiguity():
                amb.append(i+shift)
        if shift_downstream:
            for g in gaps:
                self.gaps.add_and_shift(g)
            for n in ns:
                self.ns.add_and_shift(n)
            for a in amb:
                self.amb.add_and_shift(a)
        else:
            for g in gaps:
                self.gaps.append(g)
            for n in ns:
                self.ns.append(n)
            for a in amb:
                self.amb.add(a)

    def build(self) -> NucleotideSequence:
        if len(self.gaps) == 0:
            if len(self.amb) ==0 and len(self.ns) ==0:
                return _ACGTOnlyNucleotideSequence(self.sequence)
            return _NoGapsNucleotideSequence(self.sequence)
        
        return DefaultNucleotideSequence(self.sequence, self.gaps.copy(), self.ns.copy(), self.amb.copy())
