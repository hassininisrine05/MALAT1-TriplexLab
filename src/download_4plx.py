import certifi
import ssl
from urllib.request import urlopen
from pathlib import Path

# 1. Define the RCSB FASTA URL
url = "https://www.rcsb.org/fasta/entry/4PLX/display"

# 2. Configure SSL certificate verification
ssl_context = ssl.create_default_context(
    cafile=certifi.where()
)

# 3. Download the reference sequence securely
with urlopen(url, context=ssl_context, timeout=30) as response:
    fasta_data = response.read().decode("utf-8")

# 4. Check that the server returned FASTA data
if not fasta_data.strip().startswith(">"):
    raise ValueError("The downloaded content is not a valid FASTA file.")

# 5. Create the output directory
output_dir = Path("data/raw")
output_dir.mkdir(parents=True, exist_ok=True)

# 6. Save the FASTA file
output_file = output_dir / "4PLX_reference.fasta"

with open(output_file, "w", encoding="utf-8") as file:
    file.write(fasta_data)

# 7. Display the result
print("4PLX reference downloaded successfully!")
print("Saved to:", output_file)
print("\nFASTA content:")
print(fasta_data)
