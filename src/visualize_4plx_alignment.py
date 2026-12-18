
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm

from alignment_utils import global_alignment


# ==================================================
# 1. DEFINE PROJECT DIRECTORIES
# ==================================================

BASE_DIR = Path(__file__).resolve().parent.parent

DATA_DIR = BASE_DIR / "data" / "raw"
RESULTS_DIR = BASE_DIR / "results"

fasta_file = DATA_DIR / "4PLX_chains.fasta"

RESULTS_DIR.mkdir(exist_ok=True)


# ==================================================
# 2. READ THE FASTA FILE
# ==================================================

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


print("\n--- Loaded 4PLX Chains ---")

for name, sequence in sequences.items():

    print(name)
    print("Length:", len(sequence))


# ==================================================
# 3. SELECT CHAIN A AS REFERENCE
# ==================================================

reference_name = "4PLX_chain_A"

if reference_name not in sequences:
    raise ValueError("Reference chain A was not found in the FASTA file.")

reference_sequence = sequences[reference_name]


# ==================================================
# 4. PERFORM INDEPENDENT PAIRWISE ALIGNMENTS
# ==================================================

pairwise_alignments = {}

for chain_name, sequence in sequences.items():

    if chain_name == reference_name:
        continue

    aligned_reference, aligned_sequence = global_alignment(
        reference_sequence,
        sequence
    )

    pairwise_alignments[chain_name] = (
        aligned_reference,
        aligned_sequence
    )


print("\n--- Pairwise Alignments ---")

for chain_name, (aligned_reference, aligned_sequence) in pairwise_alignments.items():

    print(f"\nChain A vs {chain_name}")
    print("Reference:", aligned_reference)
    print("Comparison:", aligned_sequence)
    print("Alignment length:", len(aligned_reference))


# ==================================================
# 5. DEFINE NUCLEOTIDE COLORS
# ==================================================

nucleotide_colors = {
    "A": "#2A9D8F",
    "C": "#457B9D",
    "G": "#E9C46A",
    "U": "#F4A261",
    "-": "#D3D3D3"
}

nucleotide_values = {
    "A": 0,
    "C": 1,
    "G": 2,
    "U": 3,
    "-": 4
}

cmap = ListedColormap([
    nucleotide_colors["A"],
    nucleotide_colors["C"],
    nucleotide_colors["G"],
    nucleotide_colors["U"],
    nucleotide_colors["-"]
])

norm = BoundaryNorm(
    boundaries=[-0.5, 0.5, 1.5, 2.5, 3.5, 4.5],
    ncolors=5
)


# ==================================================
# 6. CREATE TWO INDEPENDENT VISUALIZATION PANELS
# ==================================================

fig, axes = plt.subplots(
    nrows=2,
    ncols=1,
    figsize=(18, 7)
)

for ax, (chain_name, alignment) in zip(
    axes,
    pairwise_alignments.items()
):

    aligned_reference, aligned_sequence = alignment

    alignment_matrix = [
        [nucleotide_values[nucleotide] for nucleotide in aligned_reference],
        [nucleotide_values[nucleotide] for nucleotide in aligned_sequence]
    ]

    ax.imshow(
        alignment_matrix,
        cmap=cmap,
        norm=norm,
        aspect="auto",
        interpolation="nearest"
    )

    # Display nucleotide letters
    for row_index, sequence in enumerate(alignment):

        for column_index, nucleotide in enumerate(sequence):

            ax.text(
                column_index,
                row_index,
                nucleotide,
                ha="center",
                va="center",
                fontsize=7,
                color="black"
            )

    ax.set_yticks([0, 1])

    ax.set_yticklabels([
        "Chain A",
        chain_name
    ])

    ax.set_title(
        f"Pairwise alignment: Chain A vs {chain_name}"
    )

    ax.set_xlabel("Alignment position")

    ax.set_xticks(range(0, len(aligned_reference), 5))

    ax.set_xticklabels(
        range(1, len(aligned_reference) + 1, 5)
    )

    ax.set_xlim(-0.5, len(aligned_reference) - 0.5)


# ==================================================
# 7. ADD FIGURE TITLE AND LEGEND
# ==================================================

legend_handles = []

for nucleotide, color in nucleotide_colors.items():

    legend_handles.append(
        plt.Rectangle(
            (0, 0),
            1,
            1,
            color=color,
            label=nucleotide
        )
    )

fig.legend(
    handles=legend_handles,
    title="Nucleotide",
    loc="upper right"
)

fig.suptitle(
    "Pairwise Sequence Alignment of 4PLX RNA Chains",
    fontsize=14
)

plt.tight_layout(rect=[0, 0, 0.92, 0.94])


# ==================================================
# 8. SAVE THE FIGURE
# ==================================================

output_file = RESULTS_DIR / "4PLX_chain_alignment.png"

plt.savefig(
    output_file,
    dpi=300,
    bbox_inches="tight"
)

print("\n--- Visualization Export ---")
print("Figure saved to:", output_file)

plt.show()

