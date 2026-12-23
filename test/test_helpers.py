from test.helpers import generate_random_sequence, generate_random_qualities
from collections import defaultdict

def test_generate_random_seq():
    seq = generate_random_sequence(length=10)
    assert len(seq)==10
    for n in seq:
        assert n.value in {"A", "C", "G", "T"}

def test_generate_random_seq_default_length():
    seq = generate_random_sequence()
    assert len(seq)==100
    for n in seq:
        assert n.value in {"A", "C", "G", "T"}

def test_generate_random_seq_with_gaps():
    seq = generate_random_sequence(include_gaps=True)
    assert len(seq)==100
    counts = defaultdict(int)
    for n in seq:
        counts[n.value] +=1

    assert counts['-'] > 0

def test_generate_random_seq_with_ambiguities():
    seq = generate_random_sequence(length=1000, include_ambiguities=True)
    assert len(seq)==1000
    counts = defaultdict(int)
    for n in seq:
        counts[n.value] +=1

    assert counts['N'] > 0
    assert counts["R"] > 0
    assert counts["Y"] > 0
    assert counts["S"] > 0
    assert counts["W"] > 0
    assert counts["K"] > 0
    assert counts["M"] > 0
    assert counts["B"] > 0
    assert counts["D"] > 0
    assert counts["H"] > 0
    assert counts["V"] > 0

def test_generate_quals_default():
    seq = generate_random_qualities()
    assert 100 == len(seq)
    for q in seq:
        assert q >= 20
        assert q <= 60

def test_generate_quals_length():
    seq = generate_random_qualities(length=50)
    assert 50 == len(seq)

def test_generate_quals_boundst():
    seq = generate_random_qualities(lower=1, upper=40)
    assert 100 == len(seq)
    for q in seq:
        assert q >= 1
        assert q <= 40