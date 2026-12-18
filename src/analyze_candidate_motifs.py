from pathlib import Path

# 1. Load the candidate region
input_file = Path("data/raw/MALAT1_candidate_region.fasta")

with open(input_file, "r", encoding="utf-8") as file:
    lines = file.readlines()

sequence = "".join(
    line.strip()
    for line in lines
    if not line.startswith(">")
).upper()

# 2. Define the genomic starting position
region_start = 6880

# 3. Find consecutive nucleotide runs
def find_runs(sequence, nucleotide, min_length=4):
    regions = []
    start = None

    for i, base in enumerate(sequence):
        if base == nucleotide:
            if start is None:
                start = i
        else:
            if start is not None:
                length = i - start

                if length >= min_length:
                    regions.append((start, i - 1, length))

                start = None

    if start is not None:
        length = len(sequence) - start

        if length >= min_length:
            regions.append((start, len(sequence) - 1, length))

    return regions


# 4. Analyze A-rich regions
a_regions = find_runs(sequence, "A", min_length=4)

# 5. Analyze U-rich regions
u_regions = find_runs(sequence, "U", min_length=4)

# 6. Display genomic coordinates
print("\n--- A-rich regions ---")

for start, end, length in a_regions:
    print(
        f"Positions {region_start + start} - "
        f"{region_start + end} | Length: {length}"
    )

print("\n--- U-rich regions ---")

for start, end, length in u_regions:
    print(
        f"Positions {region_start + start} - "
        f"{region_start + end} | Length: {length}"
    )
