from pathlib import Path

# 1. Define the input FASTA file
input_file = Path("data/raw/MALAT1_reference.fasta")

# 2. Read the FASTA file
with open(input_file, "r", encoding="utf-8") as file:
    lines = file.readlines()

# 3. Extract the RNA sequence
sequence_lines = [
    line.strip()
    for line in lines
    if not line.startswith(">")
]

rna_sequence = "".join(sequence_lines)

# 4. Display basic information
print("MALAT1 sequence loaded successfully!")
print("Sequence length:", len(rna_sequence))
print("First 50 nucleotides:", rna_sequence[:50])

# 5. Count each nucleotide
A_count = rna_sequence.count("A")
U_count = rna_sequence.count("U")
G_count = rna_sequence.count("G")
C_count = rna_sequence.count("C")

# 6. Calculate GC and AU percentages
total = len(rna_sequence)

GC_percent = ((G_count + C_count) / total) * 100
AU_percent = ((A_count + U_count) / total) * 100

# 7. Display nucleotide composition
print("\n--- Nucleotide composition ---")
print("A:", A_count)
print("U:", U_count)
print("G:", G_count)
print("C:", C_count)

print("\n--- Base composition ---")
print(f"GC content: {GC_percent:.2f}%")
print(f"AU content: {AU_percent:.2f}%")
# 8. Identify consecutive nucleotide-rich regions

def find_runs(sequence, nucleotide, min_length=5):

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
                    regions.append((start + 1, i, length))

                start = None

    # Check if the sequence ends with the nucleotide
    if start is not None:
        length = len(sequence) - start

        if length >= min_length:
            regions.append((start + 1, len(sequence), length))

    return regions


# 9. Search for U-rich and A-rich regions

u_regions = find_runs(rna_sequence, "U", min_length=5)
a_regions = find_runs(rna_sequence, "A", min_length=5)


# 10. Display the results

print("\n--- U-rich regions ---")

for start, end, length in u_regions:
    print(f"Position {start}-{end}: {length} U nucleotides")

print("\n--- A-rich regions ---")

for start, end, length in a_regions:
    print(f"Position {start}-{end}: {length} A nucleotides")

print("\nTotal U-rich regions:", len(u_regions))
print("Total A-rich regions:", len(a_regions))
# 11. Extract the last 150 nucleotides of MALAT1

region_length = 150

end_region = rna_sequence[-region_length:]

# Calculate the starting position in the full sequence
start_position = len(rna_sequence) - region_length + 1

print("\n--- MALAT1 3' terminal region ---")
print("Start position:", start_position)
print("End position:", len(rna_sequence))
print("Region length:", len(end_region))
print("Sequence:")
print(end_region)
# 12. Save the 3' terminal region

output_file = Path("data/raw/MALAT1_3prime_region.fasta")

with open(output_file, "w", encoding="utf-8") as file:
    file.write(">MALAT1_3prime_region_positions_7323_7472\n")
    file.write(end_region + "\n")

print("\n3' region saved successfully!")
print("File:", output_file)

from pathlib import Path

# 1. Load the 4PLX reference sequence
input_file = Path("data/raw/4PLX_reference.fasta")

with open(input_file, "r", encoding="utf-8") as file:
    lines = file.readlines()

# 2. Extract the nucleotide sequence
sequence_lines = [
    line.strip()
    for line in lines
    if not line.startswith(">")
]

triplex_sequence = "".join(sequence_lines).upper()

# 3. Validate the nucleotide alphabet
valid_bases = set("ACGU")

if not set(triplex_sequence).issubset(valid_bases):
    raise ValueError("Invalid nucleotide found in 4PLX sequence.")

# 4. Calculate sequence length
sequence_length = len(triplex_sequence)

# 5. Calculate nucleotide composition
A_count = triplex_sequence.count("A")
C_count = triplex_sequence.count("C")
G_count = triplex_sequence.count("G")
U_count = triplex_sequence.count("U")

GC_percent = ((G_count + C_count) / sequence_length) * 100
AU_percent = ((A_count + U_count) / sequence_length) * 100

# 6. Display the results
print("\n--- 4PLX Sequence Validation ---")
print("Sequence length:", sequence_length)
print("Valid RNA alphabet:", True)

print("\n--- Nucleotide Composition ---")
print("A:", A_count)
print("C:", C_count)
print("G:", G_count)
print("U:", U_count)

print("\n--- Base Composition ---")
print(f"GC content: {GC_percent:.2f}%")
print(f"AU content: {AU_percent:.2f}%")


