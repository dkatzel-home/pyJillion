import pytest

from pyjillion.Align.align import smith_waterman
from pyjillion.nuc import NucleotideSequence

def test_smith_waterman_finds_local_alignment():
    assert smith_waterman("CCACGTGG", "TTACGTCC") == (NucleotideSequence.of("ACGT"), NucleotideSequence.of("ACGT"), 8)


def test_smith_waterman_returns_gap_in_alignment():
    assert smith_waterman("AGT", "AT", match_score=2, mismatch_score=-3, gap_score=0) == (
        NucleotideSequence.of("AGT"),
        NucleotideSequence.of("A-T"),
        4,
    )


def test_smith_waterman_returns_empty_alignment_without_positive_score():
    assert smith_waterman("ACG", "TTT") == (NucleotideSequence.of(""), NucleotideSequence.of(""), 0)


def test_smith_waterman_validates_scoring():
    with pytest.raises(ValueError, match="match_score"):
        smith_waterman("A", "A", match_score=0)
    with pytest.raises(ValueError, match="mismatch_score"):
        smith_waterman("A", "A", mismatch_score=1)
    with pytest.raises(ValueError, match="gap_score"):
        smith_waterman("A", "A", gap_score=1)
