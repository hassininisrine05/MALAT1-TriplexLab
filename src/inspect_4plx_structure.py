from pathlib import Path

# Define project directories
BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data" / "raw"

# Locate the PDB file
pdb_file = DATA_DIR / "4PLX_structure.pdb"

# Read the first 40 lines
with open(pdb_file, "r") as file:
    for line_number, line in enumerate(file, start=1):
        if line_number > 40:
            break

        print(line.rstrip())