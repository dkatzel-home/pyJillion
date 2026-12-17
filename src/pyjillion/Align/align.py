from pyjillion.nuc import NucleotideSequence,NucleotideSequenceBuilder, Nucleotide

def smith_waterman(
    a: str|NucleotideSequence,
    b: str| NucleotideSequence,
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
    sequence_a = NucleotideSequence.of(a).ungap()
    sequence_b = NucleotideSequence.of(b).ungap()

    rows = len(sequence_a) + 1
    columns = len(sequence_b) + 1
    scores = [[0] * columns for _ in range(rows)]
    directions = [[0] * columns for _ in range(rows)]

    best_score = 0
    best_row = 0
    best_column = 0

    for row in range(1, rows):
        for column in range(1, columns):
            diagonal = scores[row - 1][column - 1]
            if sequence_a[row - 1] == sequence_b[column - 1]:
                diagonal += match_score
            else:
                diagonal += mismatch_score

            up = scores[row - 1][column] + gap_score
            left = scores[row][column - 1] + gap_score
            score = max(0, diagonal, up, left)
            scores[row][column] = score

            if score == 0:
                directions[row][column] = 0
            elif score == diagonal:
                directions[row][column] = 1
            elif score == up:
                directions[row][column] = 2
            else:
                directions[row][column] = 3

            if score >= best_score:
                best_score = score
                best_row = row
                best_column = column

    aligned_a = NucleotideSequenceBuilder()
    aligned_b = NucleotideSequenceBuilder()
    row = best_row
    column = best_column

    while scores[row][column] > 0:
        direction = directions[row][column]
        if direction == 1:
            aligned_a.append(sequence_a[row - 1])
            aligned_b.append(sequence_b[column - 1])
            row -= 1
            column -= 1
        elif direction == 2:
            aligned_a.append(sequence_a[row - 1])
            aligned_b.append(Nucleotide.GAP)
            row -= 1
        else:
            aligned_a.append(Nucleotide.GAP)
            aligned_b.append(sequence_b[column - 1])
            column -= 1

    return (
        aligned_a.reverse().build(),
        aligned_b.reverse().build(),
        best_score,
    )