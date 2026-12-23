
import random
from pyjillion.nuc import Nucleotide, NucleotideSequence
from pyjillion.qual import QualitySequence

def generate_random_sequence(length=100, include_ambiguities=False, include_gaps=False)-> NucleotideSequence:
    choices = []
    for n in Nucleotide:
        should_include=False
        if n.is_ambiguity():
            should_include = include_ambiguities
            
        elif n.is_gap():
            should_include = include_gaps
        else:
            should_include=True

        if should_include:
            choices.append(n)
    seq = [None] * length
    for i in range(0, length):
        seq[i]=(random.choices(choices)[0])

    return NucleotideSequence.from_list(seq)

def generate_random_qualities(length=100, lower:int=20, upper:int=60)->QualitySequence:
    quals = [0] * length
    for i in range(0,length):
        quals[i] = random.randint(lower,upper)
    return QualitySequence.of(quals)

