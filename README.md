
# MALAT1-TriplexLab

### Computational Analysis of the MALAT1 3′-End Triple-Helix Stability Element

## Overview

MALAT1 is a long non-coding RNA whose mature 3′ end contains a highly conserved triple-helical structure. This structure contributes to RNA stability and represents an interesting system for studying RNA structural organization and rational RNA design.

MALAT1-TriplexLab is an exploratory bioinformatics project developed in Python to investigate the sequence and structural features of the MALAT1 triple-helix stability element.

The project uses the human MALAT1 reference sequence and the experimentally determined 4PLX RNA structure as a structural reference.

## Objectives

- Retrieve and analyze the human MALAT1 reference sequence.
- Investigate nucleotide composition and A-rich/U-rich regions.
- Compare the MALAT1 sequence with the experimental 4PLX construct.
- Identify and annotate the corresponding candidate region.
- Explore the structural organization of the 4PLX RNA chains.
- Perform preliminary analysis of inter-chain atomic contacts.

## Data Sources

| Dataset | Description |
|---|---|
| NCBI RefSeq NR_002819.5 | Human MALAT1 reference sequence |
| RCSB PDB 4PLX | Experimental structure of the MALAT1 triple-helix stability element |

The 4PLX structure was determined by X-ray crystallography and contains an engineered synthetic RNA construct.

## Methods

### 1. Sequence retrieval and preprocessing

The MALAT1 reference sequence was retrieved from NCBI and processed using Python.

Nucleotide composition, GC content and homopolymer regions were analyzed.

### 2. Local sequence alignment

The 4PLX reference sequence was compared with the complete MALAT1 transcript using a custom Smith–Waterman implementation.

Alignment parameters:

- Match: +2
- Mismatch: -1
- Gap: -2

### 3. Candidate region identification

The local alignment identified a corresponding MALAT1 region.

The aligned region was further examined for A-rich and U-rich sequence patterns.

### 4. Structural data analysis

The 4PLX PDB structure was downloaded from RCSB PDB.

Python scripts were developed to:

- Inspect RNA chains and residues.
- Extract nucleotide sequences from structural coordinates.
- Compare the observed chain sequences.
- Extract atomic coordinates.
- Explore inter-chain contacts using a distance threshold of 4 Å.

### 5. Visualization

Sequence alignments and structural analysis results were organized into figures and tabular outputs.

## Preliminary Results

| Analysis | Result |
|---|---:|
| MALAT1 reference length | 7,472 nt |
| 4PLX reference sequence | 76 nt |
| MALAT1 GC content | 38.58% |
| 4PLX GC content | 34.21% |
| Local alignment score | 108 |
| Sequence identity | 78.49% |
| 4PLX query coverage | 98.68% |
| Candidate alignment region | MALAT1 positions 6980–7072 |
| A-rich region | 13 consecutive adenines |
| Inter-chain atomic contacts | 156 |

The sequence comparison revealed a substantial correspondence between the 4PLX construct and a region of MALAT1.

The structural contact analysis provided an initial overview of the spatial proximity between atoms belonging to different RNA chains.

## Project Structure

```text
MALAT1-TriplexLab/
│
├── data/
│   └── raw/
│
├── notebooks/
│
├── results/
│   ├── 4PLX_MALAT1_alignment_annotation.csv
│   ├── 4PLX_chain_alignment.png
│   └── project_summary.csv
│
├── src/
│
├── README.md
└── requirements.txt
```

## Technologies

- Python
- Biopython
- Pandas
- Matplotlib
- Seaborn
- NCBI Entrez
- RCSB Protein Data Bank

## Limitations

This project represents an exploratory computational analysis.

The local sequence alignment does not establish structural equivalence or prove that the identified MALAT1 region adopts the same three-dimensional conformation as the 4PLX construct.

Atomic contacts within 4 Å are proximity measurements and should not be interpreted directly as confirmed hydrogen bonds.

The analysis of triple-helix stability requires more specific structural and thermodynamic approaches.

## Future Perspectives

- Improve the structural characterization of RNA base triples.
- Investigate sequence variations within the MALAT1 triple-helix element.
- Explore RNA secondary-structure prediction.
- Develop computational strategies for rational RNA sequence design.
- Compare candidate sequences using appropriate structural and thermodynamic approaches.

## Author

Developed as an independent bioinformatics portfolio project.

**Research interests:** RNA bioinformatics, computational genomics, RNA structure and rational RNA design.
```

