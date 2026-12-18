
from pathlib import Path

# 1. Define project directories

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data" / "raw"

pdb_file = DATA_DIR / "4PLX_structure.pdb"


# 2. Store atomic coordinates

atoms = []


# 3. Read the PDB file

with open(pdb_file, "r") as file:

    for line in file:

        if line.startswith(("ATOM  ", "HETATM")):

            atom_name = line[12:16].strip()
            residue_name = line[17:20].strip()
            chain_id = line[21].strip()
            residue_number = line[22:26].strip()

            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])

            if residue_name in ["A", "C", "G", "U"]:

                atom = {
                    "atom_name": atom_name,
                    "residue_name": residue_name,
                    "chain": chain_id,
                    "residue_number": residue_number,
                    "x": x,
                    "y": y,
                    "z": z
                }

                atoms.append(atom)


# 4. Display extracted information

print("\n--- Atomic Coordinate Extraction ---")

print("Total RNA atoms:", len(atoms))

print("\nFirst 5 atoms:")

for atom in atoms[:5]:

    print(atom)

from pathlib import Path
from itertools import combinations
from math import sqrt
from collections import Counter

# 1. Define project directories

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data" / "raw"

pdb_file = DATA_DIR / "4PLX_structure.pdb"


# 2. Extract atomic coordinates

atoms = []

with open(pdb_file, "r") as file:

    for line in file:

        if line.startswith(("ATOM  ", "HETATM")):

            atom_name = line[12:16].strip()
            residue_name = line[17:20].strip()
            chain_id = line[21].strip()
            residue_number = line[22:26].strip()

            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])

            if residue_name in ["A", "C", "G", "U"]:

                atoms.append({
                    "atom_name": atom_name,
                    "residue_name": residue_name,
                    "chain": chain_id,
                    "residue_number": residue_number,
                    "x": x,
                    "y": y,
                    "z": z
                })


# 3. Define the distance threshold

distance_threshold = 4.0

contacts = []


# 4. Calculate inter-chain distances

for atom1, atom2 in combinations(atoms, 2):

    if atom1["chain"] == atom2["chain"]:
        continue

    if (
        atom1["chain"] == atom2["chain"]
        and atom1["residue_number"] == atom2["residue_number"]
    ):
        continue

    dx = atom2["x"] - atom1["x"]
    dy = atom2["y"] - atom1["y"]
    dz = atom2["z"] - atom1["z"]

    distance = sqrt(dx**2 + dy**2 + dz**2)

    if distance <= distance_threshold:

        contacts.append({
            "chain_1": atom1["chain"],
            "residue_1": atom1["residue_number"],
            "nucleotide_1": atom1["residue_name"],
            "atom_1": atom1["atom_name"],

            "chain_2": atom2["chain"],
            "residue_2": atom2["residue_number"],
            "nucleotide_2": atom2["residue_name"],
            "atom_2": atom2["atom_name"],

            "distance": round(distance, 3)
        })


# 5. Summarize the results

print("\n--- Inter-chain Contact Analysis ---")

print("Total RNA atoms:", len(atoms))
print("Distance threshold:", distance_threshold, "Å")
print("Total inter-chain contacts:", len(contacts))


# 6. Count contacts by chain pair

chain_pair_counts = Counter()

for contact in contacts:

    pair = tuple(sorted([
        contact["chain_1"],
        contact["chain_2"]
    ]))

    chain_pair_counts[pair] += 1


print("\n--- Contacts by Chain Pair ---")

for pair, count in sorted(chain_pair_counts.items()):

    print(f"Chains {pair[0]}-{pair[1]}: {count} contacts")


# 7. Display the first 10 contacts

print("\n--- First 10 Contacts ---")

for contact in contacts[:10]:

    print(contact)
