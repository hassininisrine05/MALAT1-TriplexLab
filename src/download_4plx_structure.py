import ssl
import certifi

from urllib.request import urlopen
from pathlib import Path

# Define project directories
BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data" / "raw"

# RCSB PDB download URL
url = "https://files.rcsb.org/download/4PLX.pdb"

# Configure secure SSL verification
ssl_context = ssl.create_default_context(
    cafile=certifi.where()
)

# Download the structure
with urlopen(url, context=ssl_context) as response:
    pdb_data = response.read().decode("utf-8")

# Save the PDB file
output_file = DATA_DIR / "4PLX_structure.pdb"

output_file.write_text(pdb_data, encoding="utf-8")

print("--- 4PLX Structure Download ---")
print("File saved to:", output_file)
print("File size:", output_file.stat().st_size, "bytes")