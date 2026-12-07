from enum import Enum
from typing import Iterator, Protocol, runtime_checkable

from pyjillion.region import Region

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
    X = "X"

    
    @classmethod
    def from_string(cls, label: str):
        try:
            return Nucleotide(label.upper())
        except ValueError:
            return None


    # Dunder method for custom string formatting
    def __str__(self) -> str:
        return self.value

    def is_gap(self) -> bool:
        return self == Nucleotide.GAP
    def is_ambiguity(self) -> bool:
        return self not in {Nucleotide.A, Nucleotide.C, Nucleotide.G, Nucleotide.T, Nucleotide.GAP}
    
    def complement(self) -> Nucleotide:
        
        return _REVERSE_COMPLEMENT_MAPPING[self]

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
                Nucleotide.X: Nucleotide.X,
            }

@runtime_checkable
class NucleotideSequence(Protocol):
    def __len__(self) -> int:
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
    def has_ns(self) -> bool:
        ...
    def num_ns(self) -> int:
        ...
    def trim(self, region: Region) -> NucleotideSequence:
        return DefaultNucleotideSequence([self[i] for i in region.as_range()])
    def ungap(self) -> NucleotideSequence:
        ...    
    def __eq__(self, other: object) -> bool:
        if not isinstance(other, NucleotideSequence):
            return NotImplemented
        return str(self) == str(other)

class DefaultNucleotideSequence(NucleotideSequence):
    def __init__(self, sequence: list[Nucleotide]):
        self._sequence = sequence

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
        return DefaultNucleotideSequence([n.complement() for n in reversed(self._sequence)])

    def ungap(self) -> NucleotideSequence:
        if not self.has_gaps():
            return self
        return DefaultNucleotideSequence([n for n in self if n != Nucleotide.GAP])
      
    def num_gaps(self) -> int:
        return sum(1 for n in self._sequence if n == Nucleotide.GAP)

    def has_gaps(self) -> bool:
        return any(n == Nucleotide.GAP for n in self._sequence)
    def has_ns(self) -> bool:
        return any(n == Nucleotide.N for n in self._sequence)

    def num_ns(self) -> int:
        return sum(1 for n in self._sequence if n == Nucleotide.N)

    def ungapped_length(self) -> int:
        return len(self) - self.num_gaps()
    def __str__(self) -> str:
        return "".join(str(n) for n in self._sequence)
    @classmethod
    def of(cls, seq):
        list = [Nucleotide.from_string(c) for c in seq]
        list = [n for n in list if n is not None]
        return cls(list)
    
