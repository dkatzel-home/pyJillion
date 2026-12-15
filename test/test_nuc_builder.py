import pytest

from pyjillion.nuc import Nucleotide, NucleotideSequenceBuilder, NucleotideSequence
from pyjillion.region import CoordinateSystem, Region
from pyjillion.offsets import Offsets

def test_of_string():
    builder = NucleotideSequenceBuilder.of("ACGT")
    assert str(builder) == "ACGT"
    assert [] == builder.gaps.to_list()

def test_gap_offsets():
    builder = NucleotideSequenceBuilder.of("AC-GT")
    assert [2] == builder.gaps.to_list()
def test_gap_offsets_insert():
    builder = NucleotideSequenceBuilder.of("ACGT")
    builder.insert(2, "-")
    assert [2] == builder.gaps.to_list()
    assert str(builder) == "AC-GT"
    assert [] == builder.amb.to_list()
    assert [] == builder.ns.to_list()

def test_gap_insert_multiple():
    builder = NucleotideSequenceBuilder.of("ACGT")
    builder.insert(2, "-NGA-")
    assert [2,6] == builder.gaps.to_list()
    assert str(builder) == "AC-NGA-GT"
    assert [] == builder.amb.to_list()
    assert [3] == builder.ns.to_list()

def test_insert_end_of_seq():
    builder = NucleotideSequenceBuilder.of("ACGT")
    builder.insert(4, "-")
    assert [4] == builder.gaps.to_list()
    assert str(builder) == "ACGT-"
    assert [] == builder.amb.to_list()
    assert [] == builder.ns.to_list()
def test_insert_0():
    builder = NucleotideSequenceBuilder.of("ACGT")
    builder.insert(0, "-")
    assert [0] == builder.gaps.to_list()
    assert str(builder) == "-ACGT"
    assert [] == builder.amb.to_list()
    assert [] == builder.ns.to_list()

def test_insert_beyond_end_of_seq():
    builder = NucleotideSequenceBuilder.of("ACGT")
    with pytest.raises(ValueError):
        builder.insert(5, "-")

def test_insert_neg_offset():
    builder = NucleotideSequenceBuilder.of("ACGT")
    with pytest.raises(ValueError):
        builder.insert(-5, "-")
def test_insert_neg_1_offset():
    builder = NucleotideSequenceBuilder.of("ACGT")
    with pytest.raises(ValueError):
        builder.insert(-1, "-")

def test_reverse_complement():
    builder = NucleotideSequenceBuilder.of("ACGT")
    builder.insert(2, "-NGTA-")
    builder.reverse_complement()

    assert [2,7] == builder.gaps.to_list()
    assert str(builder) == "AC-TACN-GT"
    assert [] == builder.amb.to_list()
    assert [6] == builder.ns.to_list()

def test_trim():
    seq = (NucleotideSequenceBuilder.of("ACGT")
               .insert(2, "-NGTA-")
               .trim(Region(1,7))
               .build())
    assert "C-NGTA-" == str(seq)
    assert [1,6] == seq.gap_offsets().to_list()
    
   
