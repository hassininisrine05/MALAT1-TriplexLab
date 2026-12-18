from pathlib import Path

# 1. Load FASTA sequences
def load_fasta(file_path):
    with open(file_path, "r", encoding="utf-8") as file:
        lines = file.readlines()

    sequence = "".join(
        line.strip()
        for line in lines
        if not line.startswith(">")
    )

    return sequence.upper()


# 2. Load the reference sequences
malat1 = load_fasta(Path("data/raw/MALAT1_reference.fasta"))
triplex = load_fasta(Path("data/raw/4PLX_reference.fasta"))

# 3. Define alignment parameters
match_score = 2
mismatch_score = -1
gap_penalty = -2

# 4. Initialize the scoring matrix
rows = len(triplex) + 1
cols = len(malat1) + 1

matrix = [[0] * cols for _ in range(rows)]
traceback = [[0] * cols for _ in range(rows)]

best_score = 0
best_position = (0, 0)

# 5. Fill the Smith-Waterman matrix
for i in range(1, rows):
    for j in range(1, cols):

        if triplex[i - 1] == malat1[j - 1]:
            diagonal = matrix[i - 1][j - 1] + match_score
        else:
            diagonal = matrix[i - 1][j - 1] + mismatch_score

        up = matrix[i - 1][j] + gap_penalty
        left = matrix[i][j - 1] + gap_penalty

        score = max(0, diagonal, up, left)
        matrix[i][j] = score

        if score == 0:
            traceback[i][j] = 0
        elif score == diagonal:
            traceback[i][j] = 1
        elif score == up:
            traceback[i][j] = 2
        else:
            traceback[i][j] = 3

        if score > best_score:
            best_score = score
            best_position = (i, j)

# 6. Trace back the optimal local alignment
i, j = best_position

aligned_triplex = []
aligned_malat1 = []

end_position = j

while i > 0 and j > 0 and matrix[i][j] > 0:

    direction = traceback[i][j]

    if direction == 1:
        aligned_triplex.append(triplex[i - 1])
        aligned_malat1.append(malat1[j - 1])
        i -= 1
        j -= 1

    elif direction == 2:
        aligned_triplex.append(triplex[i - 1])
        aligned_malat1.append("-")
        i -= 1

    elif direction == 3:
        aligned_triplex.append("-")
        aligned_malat1.append(malat1[j - 1])
        j -= 1

    else:
        break

aligned_triplex.reverse()
aligned_malat1.reverse()

# 7. Calculate alignment statistics
aligned_triplex = "".join(aligned_triplex)
aligned_malat1 = "".join(aligned_malat1)

alignment_length = len(aligned_triplex)

matches = sum(
    a == b and a != "-"
    for a, b in zip(aligned_triplex, aligned_malat1)
)

identity = (matches / alignment_length) * 100

query_coverage = (
    sum(base != "-" for base in aligned_triplex)
    / len(triplex)
) * 100

start_position = j + 1

# 8. Display the results
print("\n--- Smith-Waterman Local Alignment ---")
print("Best alignment score:", best_score)
print("MALAT1 start position:", start_position)
print("MALAT1 end position:", end_position)
print("Alignment length:", alignment_length)
print("Identical nucleotides:", matches)
print(f"Sequence identity: {identity:.2f}%")
print(f"4PLX query coverage: {query_coverage:.2f}%")

print("\n4PLX:")
print(aligned_triplex)

print("\nMALAT1:")
print(aligned_malat1)
