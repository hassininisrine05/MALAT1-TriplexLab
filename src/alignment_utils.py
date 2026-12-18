def global_alignment(seq1, seq2):

    match = 1
    mismatch = -1
    gap = -1

    rows = len(seq1) + 1
    cols = len(seq2) + 1

    matrix = [[0] * cols for _ in range(rows)]

    for i in range(1, rows):
        matrix[i][0] = i * gap

    for j in range(1, cols):
        matrix[0][j] = j * gap

    for i in range(1, rows):

        for j in range(1, cols):

            diagonal = matrix[i-1][j-1] + (
                match if seq1[i-1] == seq2[j-1] else mismatch
            )

            up = matrix[i-1][j] + gap
            left = matrix[i][j-1] + gap

            matrix[i][j] = max(diagonal, up, left)

    # Traceback
    aligned1 = ""
    aligned2 = ""

    i = len(seq1)
    j = len(seq2)

    while i > 0 or j > 0:

        if i > 0 and j > 0:

            score = match if seq1[i-1] == seq2[j-1] else mismatch

            if matrix[i][j] == matrix[i-1][j-1] + score:

                aligned1 += seq1[i-1]
                aligned2 += seq2[j-1]

                i -= 1
                j -= 1

                continue

        if i > 0 and matrix[i][j] == matrix[i-1][j] + gap:

            aligned1 += seq1[i-1]
            aligned2 += "-"

            i -= 1

        else:

            aligned1 += "-"
            aligned2 += seq2[j-1]

            j -= 1

    return aligned1[::-1], aligned2[::-1]
