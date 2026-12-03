
from Bio import AlignIO
from itertools import combinations
from pathlib import Path
import pandas as pd

# Input and output paths
alignment_file = Path(
    "results/alignments/cytochrome_c_5species.aln"
)

output_dir = Path("results/tables")
output_dir.mkdir(parents=True, exist_ok=True)

# Read the Clustal alignment
alignment = AlignIO.read(alignment_file, "clustal")

sequences = {
    record.id: str(record.seq)
    for record in alignment
}

alignment_length = alignment.get_alignment_length()

print("=" * 60)
print("MULTIPLE SEQUENCE ALIGNMENT ANALYSIS")
print("=" * 60)

print("Number of sequences:", len(sequences))
print("Alignment length:", alignment_length)

# Calculate conservation by position
conservation_rows = []

for position in range(alignment_length):

    residues = [
        sequence[position]
        for sequence in sequences.values()
    ]

    non_gap = [
        residue for residue in residues
        if residue != "-"
    ]

    counts = {}

    for residue in non_gap:
        counts[residue] = counts.get(residue, 0) + 1

    most_common = (
        max(counts, key=counts.get)
        if counts else "-"
    )

    conservation_rows.append({
        "position": position + 1,
        "amino_acids": "".join(residues),
        "most_common_residue": most_common,
        "conserved": len(set(residues)) == 1,
        "contains_gap": "-" in residues,
        "number_of_unique_residues": len(set(non_gap))
    })

# Convert to DataFrame
conservation_df = pd.DataFrame(conservation_rows)

fully_conserved = conservation_df["conserved"].sum()
variable_positions = alignment_length - fully_conserved
gap_positions = conservation_df["contains_gap"].sum()

print("\nCONSERVATION SUMMARY")
print("Fully conserved positions:", fully_conserved)
print("Variable positions:", variable_positions)
print("Gap-containing positions:", gap_positions)

print(
    "Fully conserved percentage:",
    round(fully_conserved / alignment_length * 100, 2),
    "%"
)

# Calculate pairwise sequence identity
print("\nPAIRWISE SEQUENCE IDENTITY")

identity_rows = []

for (name_a, seq_a), (name_b, seq_b) in combinations(
    sequences.items(), 2
):

    compared = 0
    identical = 0

    for aa_a, aa_b in zip(seq_a, seq_b):

        if aa_a == "-" or aa_b == "-":
            continue

        compared += 1

        if aa_a == aa_b:
            identical += 1

    identity = identical / compared * 100

    identity_rows.append({
        "species_1": name_a,
        "species_2": name_b,
        "identical_positions": identical,
        "compared_positions": compared,
        "percent_identity": round(identity, 2)
    })

    print(
        f"{name_a} vs {name_b}: "
        f"{identity:.2f}%"
    )

# Save results
conservation_df.to_csv(
    output_dir / "alignment_conservation.csv",
    index=False
)

identity_df = pd.DataFrame(identity_rows)

identity_df.to_csv(
    output_dir / "pairwise_identity.csv",
    index=False
)

print("\nRESULT FILES CREATED")
print("alignment_conservation.csv")
print("pairwise_identity.csv")

print("\nAlignment analysis completed.")
