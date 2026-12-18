
from pathlib import Path

# 1. Define project directories
BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data" / "raw"

pdb_file = DATA_DIR / "4PLX_structure.pdb"
output_file = DATA_DIR / "4PLX_chains.fasta"

# 2. Standard RNA nucleotide names
rna_residues = {
    "A": "A",
    "C": "C",
    "G": "G",
    "U": "U"
}

# 3. Store nucleotide sequences by chain
chains = {}

# 4. Read the PDB structure
with open(pdb_file, "r") as file:

    for line in file:

        if not line.startswith(("ATOM  ", "HETATM")):
            continue

        residue_name = line[17:20].strip()
        chain_id = line[21].strip()
        residue_number = line[22:26].strip()
        insertion_code = line[26].strip()

        # Keep only standard RNA nucleotides
        if residue_name not in rna_residues:
            continue

        if chain_id not in chains:
            chains[chain_id] = {}

        residue_key = (residue_number, insertion_code)

        chains[chain_id][residue_key] = rna_residues[residue_name]

# 5. Export the sequences in FASTA format
with open(output_file, "w") as output:

    for chain_id, residues in sorted(chains.items()):

        sequence = "".join(residues.values())

        output.write(f">4PLX_chain_{chain_id}\n")
        output.write(sequence + "\n")

        print(f"\nChain {chain_id}")
        print("Sequence length:", len(sequence))
        print("Sequence:", sequence)

print("\nFASTA file saved to:", output_file)
