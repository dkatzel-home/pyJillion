import pytest
from pyjillion.region import Region
from pyjillion.Align.align import smith_waterman, Alignment
from pyjillion.nuc import NucleotideSequence
import math

def test_smith_waterman_finds_local_alignment():
    assert smith_waterman("CCACGTGG", "TTACGTCC") == Alignment(8, NucleotideSequence.of("ACGT"),Region(2,5),NucleotideSequence.of("ACGT"), Region(2,5))


def test_smith_waterman_returns_gap_in_alignment():
    assert smith_waterman("AGT", "AT", match_score=2, mismatch_score=-3, gap_score=0) == Alignment(
       4,
        NucleotideSequence.of("AGT"),
        Region.of_length(3),
        NucleotideSequence.of("A-T"),
        Region(0,1),
    )


def test_smith_waterman_returns_empty_alignment_without_positive_score():
    assert smith_waterman("ACG", "TTT") == Alignment(0, NucleotideSequence.of(""),Region(0,-1) ,NucleotideSequence.of(""), Region(0,-1))


def test_smith_waterman_validates_scoring():
    with pytest.raises(ValueError, match="match_score"):
        smith_waterman("A", "A", match_score=0)
    with pytest.raises(ValueError, match="mismatch_score"):
        smith_waterman("A", "A", mismatch_score=1)
    with pytest.raises(ValueError, match="gap_score"):
        smith_waterman("A", "A", gap_score=1)

@pytest.mark.parametrize(
    "q, r, aq, ar",
    [
        ("ACGTACGT","ACGTACGTNNN","ACGTACGT","ACGTACGT"), # pick shorter len
        ("ACGTACGT","ACGACGT", "ACGTACGT","ACG-ACGT"), # one indel
        ("ACGTACGTAA", "ACGACGAA", "ACGTACGTAA","ACG-ACG-AA" ), # two seperate indels
        ("ACGTACGT", "GTACGT", "GTACGT","GTACGT"), # exact subseq match
        ("ACGTACGT","ACACGT", "ACGTACGT","AC--ACGT"), # one larger indel
        ("ACGTACGT","TTTACGTACGT", "ACGTACGT","ACGTACGT"), # perfect subsequence on 3'
        ("ACGTACGT","ACGTACGTAAAA", "ACGTACGT","ACGTACGT"), # perfect subsequence on 5'
    ]
)
def test_aligner(q,r, aq, ar):
    alignment = smith_waterman(q, r, match_score=2, mismatch_score=-3, gap_score=0)
    assert str(alignment.get_gapped_query())==aq
    assert str(alignment.get_gapped_reference()) == ar

@pytest.mark.parametrize(
    "q, r, expected",
    [
        ("ACGT", "ACGT", 1),
        ("ACGT", "ACTT", .75),
        ("ACGT", "AC-T", .75),
        ("ACGT", "ACNT", 1)
    ]
)
def test_percent_ident(q,r,expected):
    query = NucleotideSequence.of(q)
    ref = NucleotideSequence.of(r)
    sut = Alignment(len(q), query, Region.of_length(query.ungapped_length()), 
                    ref, Region.of_length(ref.ungapped_length()))

    assert math.isclose(expected, sut.get_percent_identity())