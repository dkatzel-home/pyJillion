from pyjillion.nuc import NucleotideSequence,NucleotideSequenceBuilder, Nucleotide
from enum import Enum

class TracebackDirection(Enum):
    TERMINAL = 0
    DIAGONAL=1
    VERTICAL = 2
    HORIZONTAL=3
   

def smith_waterman(
    query: str|NucleotideSequence,
    subject: str| NucleotideSequence,
    match_score: int = 2,
    mismatch_score: int = -1,
    gap_score: int = -2,
) -> tuple[NucleotideSequence, NucleotideSequence, int]:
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

    return (
        aligned_a.reverse().build(),
        aligned_b.reverse().build(),
        best_score,
    )