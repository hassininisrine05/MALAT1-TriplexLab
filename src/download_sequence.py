from Bio import Entrez
from pathlib import Path

# 1. Configure NCBI
Entrez.email = "TON_EMAIL@example.com"

# 2. Define the MALAT1 reference accession
accession = "NR_002819.5"

# 3. Download the FASTA sequence from NCBI
handle = Entrez.efetch(
    db="nuccore",
    id=accession,
    rettype="fasta",
    retmode="text"
)

fasta_data = handle.read()
handle.close()

# 4. Extract the sequence from the FASTA text
lines = fasta_data.strip().splitlines()

sequence_lines = [
    line.strip()
    for line in lines
    if not line.startswith(">")
]

dna_sequence = "".join(sequence_lines).upper()

# 5. Convert the sequence representation to RNA
rna_sequence = dna_sequence.replace("T", "U")

# 6. Validate the sequence alphabet
valid_bases = set("ACGUN")

if not set(rna_sequence).issubset(valid_bases):
    raise ValueError("Unexpected characters found in the sequence.")

# 7. Create the output directory
output_dir = Path("data/raw")
output_dir.mkdir(parents=True, exist_ok=True)

# 8. Save the reference sequence
output_file = output_dir / "MALAT1_reference.fasta"

with open(output_file, "w", encoding="utf-8") as file:
    file.write(f">{accession} MALAT1 human RNA\n")
    file.write(rna_sequence + "\n")

# 9. Display information
print("Download completed!")
print("Accession:", accession)
print("Sequence length:", len(rna_sequence))
print("Saved to:", output_file)
