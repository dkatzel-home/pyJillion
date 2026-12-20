from pyjillion.nuc import NucleotideSequence,NucleotideSequenceBuilder, Nucleotide
from enum import Enum
from pyjillion.region import Region, RegionBuilder

class TracebackDirection(Enum):
    TERMINAL = 0
    DIAGONAL=1
    VERTICAL = 2
    HORIZONTAL=3
   
class Alignment:
    def __init__(self, score:int, query: NucleotideSequence, query_region:Region, reference: NucleotideSequence, reference_region:Region):
        self.query = query
        self.reference = reference
        self.query_region = query_region
        self.reference_region = reference_region
        self.score = score

    def get_score(self):
        return self.score
    def __len__(self):
        return len(self.query)
    def get_gapped_query(self):
        return self.query
    def get_gapped_reference(self):
        return self.reference
    def get_query_region(self):
        return self.query_region
    def get_reference_region(self):
        return self.reference_region
    def get_percent_identity(self):
        """ Computes the Percent Identity of the aligned sequences.  
        
        Note: This includes ambiguity matching so and ambiguous base
        is considered a match if it aligns to one of its consituent bases.
        """
        matches=0
        for (q,r) in zip(self.query, self.reference):
            if q.matches (r )or r.matches(q):
                matches+=1
        return matches/len(self.query)
    def __repr__(self):
        return f"query: {self.query} from {self.query_region:br}..{self.query_region:er} ref: {self.reference} {self.reference_region:br}..{self.reference_region:er} score = {self.score} "
    def __eq__(self, other):
        if not isinstance(other, Alignment):
            return NotImplemented
        return self.score == other.score and self.query == other.query and self.reference == other.reference\
        and self.reference_region == other.reference_region and self.query_region == other.query_region
    

def smith_waterman(
    query: str|NucleotideSequence,
    subject: str| NucleotideSequence,
    match_score: int = 2,
    mismatch_score: int = -1,
    gap_score: int = -2,
) -> Alignment:
    """Align the highest-scoring local region of two sequences.

    The returned tuple contains the aligned first sequence, aligned second
    sequence, and their alignment score. Gaps are represented by ``"-"``.
    """
    if match_score <= 0:
        raise ValueError("match_score must be positive")
    if mismatch_score > 0:
        raise ValueError("mismatch_score must not be positive")
    if gap_score > 0:
        raise ValueError("gap_score must not be positive")
    sequence_query = NucleotideSequence.of(query).ungap()
    sequence_subject = NucleotideSequence.of(subject).ungap()

    rows = len(sequence_query) + 1
    columns = len(sequence_subject) + 1
    scores = [[0] * columns for _ in range(rows)]
    directions = [[0] * columns for _ in range(rows)]

    best_score = 0
    best_row = 0
    best_column = 0

    for row in range(1, rows):
        for column in range(1, columns):
            diagonal = scores[row - 1][column - 1]
            if sequence_query[row - 1] == sequence_subject[column - 1]:
                diagonal += match_score
            else:
                diagonal += mismatch_score

            up = scores[row - 1][column] + gap_score
            left = scores[row][column - 1] + gap_score
            score = max(0, diagonal, up, left)
            scores[row][column] = score

            if score == 0:
                directions[row][column] = TracebackDirection.TERMINAL
            elif score == diagonal:
                directions[row][column] = TracebackDirection.DIAGONAL
            elif score == up:
                directions[row][column] = TracebackDirection.VERTICAL
            else:
                directions[row][column] = TracebackDirection.HORIZONTAL

            if score > best_score:
                best_score = score
                best_row = row
                best_column = column

    aligned_a = NucleotideSequenceBuilder()
    aligned_b = NucleotideSequenceBuilder()
    row = best_row
    column = best_column

    while scores[row][column] >0:
        direction = directions[row][column]
        if direction == TracebackDirection.DIAGONAL:
            aligned_a.append(sequence_query[row - 1])
            aligned_b.append(sequence_subject[column - 1])
            row -= 1
            column -= 1
        elif direction == TracebackDirection.VERTICAL:
            aligned_a.append(sequence_query[row - 1])
            aligned_b.append(Nucleotide.GAP)
            row -= 1
        elif direction == TracebackDirection.HORIZONTAL:
            aligned_a.append(Nucleotide.GAP)
            aligned_b.append(sequence_subject[column - 1])
            column -= 1
        else:
            break

    gapped_a = aligned_a.reverse().build()
    gapped_b = aligned_b.reverse().build()
    a_region = RegionBuilder.of_length(gapped_a.ungapped_length()).shift(row).build()
    b_region = RegionBuilder.of_length(gapped_b.ungapped_length()).shift(column).build()
    return Alignment(
        best_score,
        gapped_a,
        a_region,
        gapped_b,
        b_region
    )