
from pathlib import Path
from itertools import combinations
from math import sqrt
from collections import Counter

# 1. Project directories

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data" / "raw"

pdb_file = DATA_DIR / "4PLX_structure.pdb"


# 2. Define atoms belonging to RNA bases

base_atoms = {
    "A": {"N1", "C2", "N3", "C4", "C5", "C6", "N6", "N7", "C8", "N9"},
    "G": {"N1", "C2", "N2", "N3", "C4", "C5", "C6", "O6", "N7", "C8", "N9"},
    "C": {"N1", "C2", "O2", "N3", "C4", "C5", "C6", "N4"},
    "U": {"N1", "C2", "O2", "N3", "C4", "O4", "C5", "C6"}
}


# 3. Extract base atom coordinates

atoms = []

with open(pdb_file, "r") as file:

    for line in file:

        if line.startswith(("ATOM  ", "HETATM")):

            atom_name = line[12:16].strip()
            residue_name = line[17:20].strip()
            chain_id = line[21].strip()
            residue_number = line[22:26].strip()

            if (
                residue_name in base_atoms
                and atom_name in base_atoms[residue_name]
            ):

                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])

                atoms.append({
                    "atom_name": atom_name,
                    "residue_name": residue_name,
                    "chain": chain_id,
                    "residue_number": residue_number,
                    "x": x,
                    "y": y,
                    "z": z
                })


# 4. Calculate inter-chain base contacts

distance_threshold = 4.0

base_contacts = []

for atom1, atom2 in combinations(atoms, 2):

    if atom1["chain"] == atom2["chain"]:
        continue

    distance = sqrt(
        (atom2["x"] - atom1["x"]) ** 2
        + (atom2["y"] - atom1["y"]) ** 2
        + (atom2["z"] - atom1["z"]) ** 2
    )

    if distance <= distance_threshold:

        base_contacts.append({
            "chain_1": atom1["chain"],
            "residue_1": atom1["residue_number"],
            "base_1": atom1["residue_name"],
            "atom_1": atom1["atom_name"],

            "chain_2": atom2["chain"],
            "residue_2": atom2["residue_number"],
            "base_2": atom2["residue_name"],
            "atom_2": atom2["atom_name"],

            "distance": round(distance, 3)
        })


# 5. Summarize results

print("\n--- RNA Base Contact Analysis ---")

print("Total base atoms:", len(atoms))
print("Distance threshold:", distance_threshold, "Å")
print("Total base contacts:", len(base_contacts))


# 6. Count contacts by chain pair

pair_counts = Counter()

for contact in base_contacts:

    pair = tuple(sorted([
        contact["chain_1"],
        contact["chain_2"]
    ]))

    pair_counts[pair] += 1


print("\n--- Base Contacts by Chain Pair ---")

for pair, count in sorted(pair_counts.items()):

    print(f"{pair[0]}-{pair[1]}: {count}")


# 7. Display first 15 contacts

print("\n--- First 15 Base Contacts ---")

for contact in base_contacts[:15]:

    print(contact)
