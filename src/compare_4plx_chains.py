
from pathlib import Path
from alignment_utils import global_alignment

# 1. Define project directories
BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data" / "raw"

fasta_file = DATA_DIR / "4PLX_chains.fasta"

# 2. Read the FASTA file
sequences = {}
current_name = None

with open(fasta_file, "r") as file:

    for line in file:

        line = line.strip()

        if line.startswith(">"):
            current_name = line[1:]

            sequences[current_name] = ""

        elif current_name is not None:
            sequences[current_name] += line

# 4. Compare the three chains
print("\n--- 4PLX Chain Comparison ---")

chain_names = list(sequences.keys())

for i in range(len(chain_names)):

    for j in range(i + 1, len(chain_names)):

        name1 = chain_names[i]
        name2 = chain_names[j]

        aligned1, aligned2 = global_alignment(
            sequences[name1],
            sequences[name2]
        )

        identical = sum(
            a == b and a != "-"
            for a, b in zip(aligned1, aligned2)
        )

        differences = sum(
            a != b
            for a, b in zip(aligned1, aligned2)
        )

        identity = identical / len(aligned1) * 100

        print(f"\n{name1} vs {name2}")
        print("Alignment length:", len(aligned1))
        print("Identical nucleotides:", identical)
        print("Different columns:", differences)
        print(f"Sequence identity: {identity:.2f}%")

        print(aligned1)
        print(aligned2)
