from pathlib import Path
import csv

# Define project directories
BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data" / "raw"
RESULTS_DIR = BASE_DIR / "results"

# Read a FASTA file
def read_fasta(file_path):
    sequence = ""

    with open(file_path, "r") as file:
        for line in file:
            line = line.strip()

            if not line.startswith(">"):
                sequence += line

    return sequence.upper()


# Load MALAT1 and 4PLX sequences
malat1 = read_fasta(DATA_DIR / "MALAT1_reference.fasta")
triplex = read_fasta(DATA_DIR / "4PLX_reference.fasta")

print("MALAT1 length:", len(malat1))
print("4PLX length:", len(triplex))
# Smith-Waterman scoring parameters
MATCH = 2
MISMATCH = -1
GAP = -2

# Get sequence lengths
m = len(triplex)
n = len(malat1)

# Initialize scoring matrix
score_matrix = [
    [0] * (n + 1)
    for _ in range(m + 1)
]

# Initialize traceback matrix
traceback_matrix = [
    [0] * (n + 1)
    for _ in range(m + 1)
]

# Store the highest score and its position
max_score = 0
max_position = (0, 0)

# Fill the matrices
for i in range(1, m + 1):
    for j in range(1, n + 1):

        if triplex[i - 1] == malat1[j - 1]:
            diagonal_score = score_matrix[i - 1][j - 1] + MATCH
        else:
            diagonal_score = score_matrix[i - 1][j - 1] + MISMATCH

        up_score = score_matrix[i - 1][j] + GAP
        left_score = score_matrix[i][j - 1] + GAP

        best_score = max(0, diagonal_score, up_score, left_score)

        score_matrix[i][j] = best_score

        if best_score == 0:
            traceback_matrix[i][j] = 0
        elif best_score == diagonal_score:
            traceback_matrix[i][j] = 1
        elif best_score == up_score:
            traceback_matrix[i][j] = 2
        else:
            traceback_matrix[i][j] = 3

        if best_score > max_score:
            max_score = best_score
            max_position = (i, j)

print("\n--- Smith-Waterman Matrix ---")
print("Best alignment score:", max_score)
print("Matrix dimensions:", m + 1, "x", n + 1)
print("Best alignment position:", max_position)
# Start traceback from the highest-scoring position
i, j = max_position

aligned_triplex = []
aligned_malat1 = []

# Follow the traceback path
while i > 0 and j > 0 and traceback_matrix[i][j] != 0:

    direction = traceback_matrix[i][j]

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

# Save starting positions (0-based indices)
triplex_start_index = i
malat1_start_index = j

# Reverse alignments to restore their original orientation
aligned_triplex.reverse()
aligned_malat1.reverse()

# Convert starting indices to biological coordinates
triplex_start_position = triplex_start_index + 1
malat1_start_position = malat1_start_index + 1

print("\n--- Reconstructed Alignment ---")
print("MALAT1 start position:", malat1_start_position)
print("4PLX start position:", triplex_start_position)
print("Alignment length:", len(aligned_malat1))

print("\n4PLX:")
print("".join(aligned_triplex))

print("\nMALAT1:")
print("".join(aligned_malat1))
# Initialize counters
matches = 0
mismatches = 0
gaps = 0

# Classify each alignment column
for base_4plx, base_malat1 in zip(aligned_triplex, aligned_malat1):

    if base_4plx == "-" or base_malat1 == "-":
        gaps += 1

    elif base_4plx == base_malat1:
        matches += 1

    else:
        mismatches += 1

# Calculate sequence identity
sequence_identity = (matches / len(aligned_triplex)) * 100

print("\n--- Alignment Classification ---")
print("Matches:", matches)
print("Mismatches:", mismatches)
print("Gap columns:", gaps)
print(f"Sequence identity: {sequence_identity:.2f}%")
# Prepare the annotation table
annotation = []

# Initialize biological coordinates
triplex_position = triplex_start_position
malat1_position = malat1_start_position

# Annotate each alignment column
for column, (base_4plx, base_malat1) in enumerate(
    zip(aligned_triplex, aligned_malat1), start=1
):

    if base_4plx == "-":
        status = "GAP_IN_4PLX"
        position_4plx = None
        position_malat1 = malat1_position
        malat1_position += 1

    elif base_malat1 == "-":
        status = "GAP_IN_MALAT1"
        position_4plx = triplex_position
        position_malat1 = None
        triplex_position += 1

    else:
        position_4plx = triplex_position
        position_malat1 = malat1_position

        if base_4plx == base_malat1:
            status = "MATCH"
        else:
            status = "MISMATCH"

        triplex_position += 1
        malat1_position += 1

    annotation.append({
        "alignment_column": column,
        "4PLX_position": position_4plx,
        "4PLX_nucleotide": base_4plx,
        "MALAT1_position": position_malat1,
        "MALAT1_nucleotide": base_malat1,
        "status": status
    })

print("\n--- Alignment Annotation ---")
print("Annotated columns:", len(annotation))
# Create results directory if it does not exist
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

# Define output file
output_file = RESULTS_DIR / "4PLX_MALAT1_alignment_annotation.csv"

# Save annotation as CSV
fieldnames = [
    "alignment_column",
    "4PLX_position",
    "4PLX_nucleotide",
    "MALAT1_position",
    "MALAT1_nucleotide",
    "status"
]

with open(output_file, "w", newline="", encoding="utf-8") as csvfile:

    writer = csv.DictWriter(csvfile, fieldnames=fieldnames)

    writer.writeheader()
    writer.writerows(annotation)

print("\n--- CSV Export ---")
print("Annotation saved to:", output_file)
print("Total annotated columns:", len(annotation))
# Verify annotation results
print("\n--- Annotation Validation ---")

print("First 5 annotated columns:")
for row in annotation[:5]:
    print(row)

print("\nLast 5 annotated columns:")
for row in annotation[-5:]:
    print(row)

print("\nStatus distribution:")
for status in ["MATCH", "MISMATCH", "GAP_IN_MALAT1", "GAP_IN_4PLX"]:
    count = sum(1 for row in annotation if row["status"] == status)
    print(f"{status}: {count}")
# Identify mismatches
print("\n--- Mismatches ---")

for row in annotation:
    if row["status"] == "MISMATCH":
        print(
            f"4PLX position {row['4PLX_position']}: "
            f"{row['4PLX_nucleotide']} | "
            f"MALAT1 position {row['MALAT1_position']}: "
            f"{row['MALAT1_nucleotide']}"
        )


# Identify gaps
print("\n--- Gaps in 4PLX ---")

for row in annotation:
    if row["status"] == "GAP_IN_4PLX":
        print(
            f"MALAT1 position {row['MALAT1_position']}: "
            f"{row['MALAT1_nucleotide']} "
            f"(no aligned nucleotide in 4PLX)"
        )


# Locate the A-rich tract in the alignment
print("\n--- MALAT1 A-rich tract (7054-7066) ---")

for row in annotation:
    position = row["MALAT1_position"]

    if position is not None and 7054 <= position <= 7066:
        print(
            f"MALAT1: {position} ({row['MALAT1_nucleotide']}) | "
            f"4PLX: {row['4PLX_position']} "
            f"({row['4PLX_nucleotide']}) | "
            f"Status: {row['status']}"
        )