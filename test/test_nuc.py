import pytest

from pyjillion.nuc import Nucleotide, NucleotideSequenceBuilder, NucleotideSequence
from pyjillion.region import CoordinateSystem, Region
from pyjillion.offsets import Offsets

def test_nucleotide_from_string():
    assert Nucleotide.from_string("A") == Nucleotide.A
    assert Nucleotide.from_string("c") == Nucleotide.C
    assert Nucleotide.from_string("G") == Nucleotide.G
    assert Nucleotide.from_string("t") == Nucleotide.T
    assert Nucleotide.from_string("N") == Nucleotide.N
    assert Nucleotide.from_string("-") == Nucleotide.GAP
    assert Nucleotide.from_string("R") == Nucleotide.R
    assert Nucleotide.from_string("Y") == Nucleotide.Y
    assert Nucleotide.from_string("S") == Nucleotide.S
    assert Nucleotide.from_string("W") == Nucleotide.W
    assert Nucleotide.from_string("K") == Nucleotide.K
    assert Nucleotide.from_string("M") == Nucleotide.M
    assert Nucleotide.from_string("B") == Nucleotide.B
    assert Nucleotide.from_string("D") == Nucleotide.D
    assert Nucleotide.from_string("H") == Nucleotide.H
    assert Nucleotide.from_string("V") == Nucleotide.V

def test_unknown_nucleotide():
    assert Nucleotide.from_string("Z") is None
    assert Nucleotide.from_string("z") is None
    assert Nucleotide.from_string("") is None
    assert Nucleotide.from_string(" ") is None
    assert Nucleotide.from_string("1") is None
    assert Nucleotide.from_string("2") is None
    assert Nucleotide.from_string("3") is None
    assert Nucleotide.from_string("4") is None
    assert Nucleotide.from_string("5") is None
    assert Nucleotide.from_string("6") is None
    assert Nucleotide.from_string("7") is None
    assert Nucleotide.from_string("8") is None
    assert Nucleotide.from_string("9") is None
    assert Nucleotide.from_string("0") is None

@pytest.mark.parametrize(
    "n, expected",
    [
        (Nucleotide.A, False),
        (Nucleotide.GAP, True),
        (Nucleotide.C, False),
    ],
)
def test_isGap(n, expected):
    assert n.is_gap() == expected

@pytest.mark.parametrize(
    "n, expected",
    [
        (Nucleotide.A, False),
        (Nucleotide.GAP, False),
        (Nucleotide.C, False),
        (Nucleotide.G, False),
        (Nucleotide.T, False),
        (Nucleotide.R, True),
        (Nucleotide.Y, True),
        (Nucleotide.S, True),
        (Nucleotide.W, True),
        (Nucleotide.K, True),
        (Nucleotide.M, True),
        (Nucleotide.B, True),
        (Nucleotide.D, True),
        (Nucleotide.H, True),
        (Nucleotide.V, True),
    ],
)
def test_isAmbiguity(n, expected):
    assert n.is_ambiguity() == expected

@pytest.mark.parametrize(
    "n, expected",
    [
        (Nucleotide.A, Nucleotide.T),
        (Nucleotide.C, Nucleotide.G),
        (Nucleotide.G, Nucleotide.C),
        (Nucleotide.T, Nucleotide.A),
        (Nucleotide.N, Nucleotide.N),
        (Nucleotide.GAP, Nucleotide.GAP),
        (Nucleotide.R, Nucleotide.Y),
        (Nucleotide.Y, Nucleotide.R),
        (Nucleotide.S, Nucleotide.S),
        (Nucleotide.W, Nucleotide.W),
        (Nucleotide.K, Nucleotide.M),
        (Nucleotide.M, Nucleotide.K),
        (Nucleotide.B, Nucleotide.V),
        (Nucleotide.D, Nucleotide.H),
        (Nucleotide.H, Nucleotide.D),
        (Nucleotide.V, Nucleotide.B),
    ],
)
def test_complement(n, expected):
    assert n.complement() == expected


def test_seq_to_string():
    seq = NucleotideSequence.from_list([Nucleotide.A, Nucleotide.C, Nucleotide.G, Nucleotide.T])
    assert str(seq) == "ACGT"

def test_seq_to_string_with_gaps():
    seq = NucleotideSequence.from_list([Nucleotide.A, Nucleotide.GAP, Nucleotide.C, Nucleotide.G, Nucleotide.T])
    assert str(seq) == "A-CGT"

def test_seq_to_string_with_ns():
    seq = NucleotideSequence.from_list([Nucleotide.A, Nucleotide.N, Nucleotide.C, Nucleotide.G, Nucleotide.T])
    assert str(seq) == "ANCGT"
    
@pytest.mark.parametrize(
    "seq, expected",
    [
        ("ANCGT", "ANCGT"),
        ("ACGT", "ACGT"),
        ("A-CGT", "A-CGT"),
        ("A-C GT", "A-CGT"),
        ("A-C\nGT", "A-CGT"),
        ("A-CGT ", "A-CGT"),
        (" A-CGT", "A-CGT"),
        ("A-CGT\r\n", "A-CGT"),
        ("A -CG T", "A-CGT"),
    ],
)
def test_seq_from_string(seq, expected):
    seq = NucleotideSequence.of(seq)
    assert str(seq) == expected
@pytest.mark.parametrize(
    "seq, expected",
    [
        ("ANCGT", 5),
        ("ACGT", 4),
        ("A-CGT", 4),
        ("A-CG--T", 4),
    
    ],
)
def test_ungapped_length(seq, expected):
    assert NucleotideSequence.of(seq).ungapped_length() == expected
@pytest.mark.parametrize(
    "seq, expected",
    [
        ("ANCGT", 5),
        ("ACGT", 4),
        ("A-CGT", 5),
        ("A-CG--T", 7),
    
    ],
)
def test_length(seq, expected):
    assert len(NucleotideSequence.of(seq)) == expected


@pytest.mark.parametrize(
    "seq",
    [
        "ANCGT",
        "A-CGT",
        "A-CG--T",
    
    ]
)
def test_equality(seq):
    assert NucleotideSequence.of(seq) == NucleotideSequence.of(seq)

@pytest.mark.parametrize(
    "seq, expected",
    [
        ("ANCGT", "ACGNT"),
        ("ACGT", "ACGT"),
        ("A-CGT", "ACG-T"),
        ("A-CG--T", "A--CG-T"),
    
    ],
)
def test_reverseComplement(seq, expected):
    assert str(NucleotideSequence.of(seq).reverse_complement()) == expected

def test_iterator():
    seq = NucleotideSequence.of("ACGT")
    assert [str(n) for n in seq] == ["A", "C", "G", "T"]

def test_ungap():
    seq = NucleotideSequence.of("A-CGT")
    assert str(seq.ungap()) == "ACGT"
    seq = NucleotideSequence.of("ACGT")
    assert str(seq.ungap()) == "ACGT"
    seq = NucleotideSequence.of("A--CGT")
    assert str(seq.ungap()) == "ACGT"
    seq = NucleotideSequence.of("A--C--GT")
    assert str(seq.ungap()) == "ACGT"
    seq = NucleotideSequence.of("A--C--G--T")
    assert str(seq.ungap()) == "ACGT"

def test_trim_default_is_zero_based():
    seq = NucleotideSequence.of("ACGT")
    region = Region(1, 3)
    assert str(seq.trim(region)) == "CGT"
    region = Region(0, 3)
    assert str(seq.trim(region)) == "ACGT"
    region = Region(2, 3)
    assert str(seq.trim(region)) == "GT"
    region = Region(0, 1)
    assert str(seq.trim(region)) == "AC"
    region = Region(0, 0)
    assert str(seq.trim(region)) == "A"
    region = Region(1,1)
    assert str(seq.trim(region)) == "C"

def test_trim_zero_based():
    seq = NucleotideSequence.of("ACGT")
    region = Region(1, 3, coordinate_system=CoordinateSystem.ZERO_BASED)
    assert str(seq.trim(region)) == "CGT"
    region = Region(0, 3, coordinate_system=CoordinateSystem.ZERO_BASED)
    assert str(seq.trim(region)) == "ACGT"
    region = Region(2, 3, coordinate_system=CoordinateSystem.ZERO_BASED)
    assert str(seq.trim(region)) == "GT"
    region = Region(0, 1, coordinate_system=CoordinateSystem.ZERO_BASED)
    assert str(seq.trim(region)) == "AC"
    region = Region(0, 0, coordinate_system=CoordinateSystem.ZERO_BASED)
    assert str(seq.trim(region)) == "A"
    region = Region(1,1, coordinate_system=CoordinateSystem.ZERO_BASED)
    assert str(seq.trim(region)) == "C"

def test_trim_Residue_Based():
    seq = NucleotideSequence.of("ACGT")
    region = Region(1, 3, coordinate_system=CoordinateSystem.RESIDUE_BASED)
    assert str(seq.trim(region)) == "ACG"
    region = Region(1, 4, coordinate_system=CoordinateSystem.RESIDUE_BASED)
    assert str(seq.trim(region)) == "ACGT"
    region = Region(2, 3, coordinate_system=CoordinateSystem.RESIDUE_BASED)
    assert str(seq.trim(region)) == "CG"
    region = Region(1, 2, coordinate_system=CoordinateSystem.RESIDUE_BASED)
    assert str(seq.trim(region)) == "AC"
    region = Region(1, 1, coordinate_system=CoordinateSystem.RESIDUE_BASED)
    assert str(seq.trim(region)) == "A"

def test_trim_Space_Based():
    seq = NucleotideSequence.of("ACGT")
    region = Region(1, 3, coordinate_system=CoordinateSystem.SPACED_BASED)
    assert str(seq.trim(region)) == "CG"
    region = Region(1, 4, coordinate_system=CoordinateSystem.SPACED_BASED)
    assert str(seq.trim(region)) == "CGT"
    region = Region(2, 3, coordinate_system=CoordinateSystem.SPACED_BASED)
    assert str(seq.trim(region)) == "G"
    region = Region(1, 2, coordinate_system=CoordinateSystem.SPACED_BASED)
    assert str(seq.trim(region)) == "C"
    region = Region(1, 1, coordinate_system=CoordinateSystem.SPACED_BASED)
    assert str(seq.trim(region)) == ""
@pytest.mark.parametrize(
    "seq, expected",
    [
    ("ACGT", "ACGT"),
    ("acgt", "ACGT"),
    ("ACGT T", "ACGTT"),
    ("ACGT\tT", "ACGTT"),
    ("ACGT\nT", "ACGTT"),
    ("ACGTXT", "ACGTNT"),
    ("ACGTJT", "ACGTT"),
    ]
)

def test_parse(seq, expected):
    l = Nucleotide.parse_string(seq)
    s = []
    for n in l:
        s.append(str(n))
    assert "".join(s) == expected

@pytest.mark.parametrize(
    "seq, expected",
    [
    ("ACGT", "ACGT"),
    ("acgt", "ACGT"),
    ("ACGT T", "ACGTT"),
    ("ACGT\tT", "ACGTT"),
    ("ACGT\nT", "ACGTT"),
    ("ACGTXT", "ACGTNT"),
    ]
)

def test_parse_convert_unparseable_to_N(seq, expected):
    l = Nucleotide.parse_string(seq, default_value=Nucleotide.N)
    s = []
    for n in l:
        s.append(str(n))
    assert "".join(s) == expected

def test_to_builder():
    seq = NucleotideSequence.of("ACGT")

    builder = seq.to_builder()
    builder.append(Nucleotide.C)

    seq2= builder.build()

    assert str(seq2) == "ACGTC"

def test_prepend_nuc():
    seq = NucleotideSequence.of("ACGT")

    builder = seq.to_builder()
    builder.prepend(Nucleotide.C)

    seq2= builder.build()

    assert str(seq2) == "CACGT"

def test_prepend_str():
    seq = NucleotideSequence.of("ACGT")

    builder = seq.to_builder()
    builder.prepend("CTC")

    seq2= builder.build()

    assert str(seq2) == "CTCACGT"

def test_prepend_list():
    seq = NucleotideSequence.of("ACGT")

    builder = seq.to_builder()
    builder.prepend([Nucleotide.C, Nucleotide.T, Nucleotide.C])

    seq2= builder.build()

    assert str(seq2) == "CTCACGT"
    assert 0 == seq2.num_gaps()
    assert Offsets([]) == seq2.gap_offsets()

def test_prepend_gaps():
    seq = NucleotideSequence.of("ACGT")

    builder = seq.to_builder()

    builder.prepend([Nucleotide.C, Nucleotide.GAP, Nucleotide.C])

    seq2= builder.build()

    assert str(seq2) == "C-CACGT"
    assert 1 == seq2.num_gaps()
    assert Offsets([1]) == seq2.gap_offsets()

@pytest.mark.parametrize(
    "seq, expected",
    [
        ("ACGTT", []),
        ("AC-GTT", [2]),
        ("AC--GTT", [2,3]),
        ("A-C-GT--T", [1,3,6,7]),
    ]
)
def test_gap_offsets(seq, expected):
    sut = NucleotideSequence.of(seq)
    assert Offsets(expected) == sut.gap_offsets()

def test_trimmed_gap_offsets():
    sut = NucleotideSequence.of("A-C-GT--TGT-T")
    seq2 = sut.trim(Region(2,10))
    #C-GT--TGT
    assert Offsets([1,4,5]) == seq2.gap_offsets()

def test_trimmed_gap_offsets_builder():
    sut = NucleotideSequence.of("A-C-GT--TGT-T")
    seq2 = sut.to_builder().trim(Region(2,10)).build()
    #C-GT--TGT
    assert Offsets([1,4,5]) == seq2.gap_offsets()

@pytest.mark.parametrize(
    "seq, offset, value, expected, gaps, ns, amb",
    [
        ("ACGTT", 3, "G", "ACGGT", [], [],[]),
        ("ACGTT", 3, "-", "ACG-T", [3], [],[]),
        ("AC-GTT", 3, "-", "AC--TT", [2,3], [],[]),
        ("ACG-TT", 3, "N", "ACGNTT", [], [3],[]),
         ("ACG-TT", 3, "W", "ACGWTT", [], [],[3]),
    ]
)
def test_replace(seq, offset, value, expected, gaps, ns, amb):
    sut = (NucleotideSequenceBuilder.of(seq)
           .replace(offset, value))
    assert str(sut) == expected
    assert gaps == sut.gaps.to_list()
    assert ns == sut.ns.to_list()
    assert amb == sut.amb.to_list()

@pytest.mark.parametrize(
    "seq, offset, value, expected, gaps, ns, amb",
    [
        ("ACGTT", 3, "G", "ACGGT", [], [],[]),
        ("ACGTT", 3, "-", "ACG-T", [3], [],[]),
        ("AC-GTT", 3, "-", "AC--TT", [2,3], [],[]),
        ("ACG-TT", 3, "N", "ACGNTT", [], [3],[]),
         ("ACG-TT", 3, "W", "ACGWTT", [], [],[3]),
    ]
)
def test_replace_obj(seq, offset, value, expected, gaps, ns, amb):
    sut = (NucleotideSequenceBuilder.of(seq)
           .replace(offset, Nucleotide.parse_string(value)[0]))
    assert str(sut) == expected
    assert gaps == sut.gaps.to_list()
    assert ns == sut.ns.to_list()
    assert amb == sut.amb.to_list()

@pytest.mark.parametrize(
    "seq, offset, expected",
    [
        ("AC-T", 0, 0),
        ("AC-T", 1, 1),
        ("AC-T", 2, 1),
        ("AC-T", 3, 2),
        ("AC-T-", 3, 2),
        ("AC--T", 4, 2),
        ("AC--T", 1, 1),
        ("AC--T", 2, 1),
        ("", 0, 0),
        ("", 5, 0),
        ("", -1, 0),
        ("ACGT", 3, 3),
        ("ACGT", -1, 0),
        ("ACGT", 5, 3),
        ("ACNT", 5, 3),
        ("ACNT", -1, 0),
        ("ACNT", 2, 2),
    ]
)
def test_getUngapped_offset(seq, offset, expected):
    assert expected == NucleotideSequence.of(seq).get_ungapped_offset(offset)
@pytest.mark.parametrize(
    "a, b, expected",
    [
        ("A", "A", True),
        ("C", "C", True),
        ("G", "G", True),
        ("T", "T", True),

       
        ("A", "C", False),
        ("A", "G", False),
        ("A", "T", False),

        ("C", "A", False),
        ("C", "G", False),
        ("C", "T", False),

        ("G", "A", False),
        ("G", "T", False),
        ("G", "C", False),

        ("T", "A", False),
        ("T", "G", False),
        ("T", "C", False),

        ("N", "A", True),
        ("N", "C", True),
        ("N", "G", True),
        ("N", "T", True),

        ("N", "W", True),
        ("N", "S", True),
        ("N", "R", True),
        ("N", "H", True),
        ("N", "B", True),
        ("N", "V", True),
        ("N", "D", True),
        ("N", "Y", True),
        ("N", "K", True),
        ("N", "M", True),

        
        ("W", "A", True),
        ("W", "T", True),
        ("W", "C", False),
        ("W", "G", False),

        ("M", "A", True),
        ("M", "C", True),
        ("M", "T", False),
        ("M", "G", False),

        ("R", "A", True),
        ("R", "G", True),
        ("R", "T", False),
        ("R", "C", False),

        ("S", "C", True),
        ("S", "G", True),
        ("S", "A", False),
        ("S", "T", False),

        ("Y", "C", True),
        ("Y", "T", True),
        ("Y", "A", False),
        ("Y", "G", False),

        ("K", "G", True),
        ("K", "T", True),
        ("K", "A", False),
        ("K", "C", False),

        ("V", "G", True),
        ("V", "C", True),
        ("V", "A", True),
        ("V", "T", False),

        ("H", "T", True),
        ("H", "C", True),
        ("H", "A", True),
        ("H", "G", False),

        ("D", "T", True),
        ("D", "G", True),
        ("D", "A", True),
        ("D", "C", False),

        ("B", "T", True),
        ("B", "G", True),
        ("B", "C", True),
        ("B", "A", False),
    ]
)
def test_matches(a, b, expected):
    assert expected == Nucleotide.parse_string(a)[0].matches(Nucleotide.parse_string(b)[0])
