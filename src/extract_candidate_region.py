from pathlib import Path

# 1. Load the complete MALAT1 sequence
input_file = Path("data/raw/MALAT1_reference.fasta")

with open(input_file, "r", encoding="utf-8") as file:
    lines = file.readlines()

malat1_sequence = "".join(
    line.strip()
    for line in lines
    if not line.startswith(">")
).upper()

# 2. Define the candidate region coordinates
start_position = 6880
end_position = 7172

# 3. Extract the candidate region
candidate_region = malat1_sequence[
    start_position - 1:end_position
]

# 4. Validate the extracted region
if not set(candidate_region).issubset(set("ACGU")):
    raise ValueError("Invalid RNA nucleotide detected.")

# 5. Save the candidate region
output_file = Path("data/raw/MALAT1_candidate_region.fasta")

with open(output_file, "w", encoding="utf-8") as file:
    file.write(
        f">MALAT1_candidate_region_positions_{start_position}_{end_position}\n"
    )
    file.write(candidate_region + "\n")

# 6. Display the results
print("--- Candidate Region Extraction ---")
print("Start position:", start_position)
print("End position:", end_position)
print("Region length:", len(candidate_region))
print("4PLX alignment region: 6980-7072")
print("\nCandidate sequence:")
print(candidate_region)

print("\nFile saved to:", output_file)
