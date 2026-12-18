from pathlib import Path

# 1. Define the input files
malat1_file = Path("data/raw/MALAT1_reference.fasta")
triplex_file = Path("data/raw/4PLX_reference.fasta")

# 2. Load a FASTA sequence
def load_fasta(file_path):
    with open(file_path, "r", encoding="utf-8") as file:
        lines = file.readlines()

    sequence = "".join(
        line.strip()
        for line in lines
        if not line.startswith(">")
    )

    return sequence.upper()


# 3. Load both sequences
malat1_sequence = load_fasta(malat1_file)
triplex_sequence = load_fasta(triplex_file)

# 4. Extract the last 150 nucleotides of MALAT1
malat1_3prime = malat1_sequence[-150:]

print("MALAT1 length:", len(malat1_sequence))
print("MALAT1 3' region length:", len(malat1_3prime))
print("4PLX length:", len(triplex_sequence))

# 5. Search for the exact 4PLX sequence
position = malat1_3prime.find(triplex_sequence)

print("\n--- Exact Sequence Search ---")

if position != -1:
    start = 7323 + position
    end = start + len(triplex_sequence) - 1

    print("Exact match found!")
    print("Start position:", start)
    print("End position:", end)

else:
    print("No exact match found in the last 150 nucleotides.")

# 6. Also search in the complete MALAT1 transcript
full_position = malat1_sequence.find(triplex_sequence)

if full_position != -1:
    print("\nExact match found in the full MALAT1 transcript.")
    print("Start position:", full_position + 1)
    print("End position:", full_position + len(triplex_sequence))
else:
    print("\nNo exact match found in the complete MALAT1 transcript.")

