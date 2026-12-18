from pathlib import Path
from collections import defaultdict

# Define project directories
BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data" / "raw"

pdb_file = DATA_DIR / "4PLX_structure.pdb"

# Store structural information
chains = defaultdict(lambda: {
    "atoms": 0,
    "residues": {}
})

# Read PDB file
with open(pdb_file, "r") as file:

    for line in file:

        if line.startswith(("ATOM  ", "HETATM")):

            atom_name = line[12:16].strip()
            residue_name = line[17:20].strip()
            chain_id = line[21].strip()
            residue_number = line[22:26].strip()

            chains[chain_id]["atoms"] += 1

            residue_key = (residue_number, residue_name)

            chains[chain_id]["residues"][residue_key] = True


# Display results
print("\n--- 4PLX Chain Analysis ---")

for chain_id, information in sorted(chains.items()):

    print(f"\nChain: {chain_id}")
    print("Number of atoms:", information["atoms"])
    print("Number of residues:", len(information["residues"]))

    print("Nucleotide sequence:")

    for residue_number, residue_name in information["residues"]:
        print(residue_number, residue_name)