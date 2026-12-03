
from Bio import SeqIO
from pathlib import Path
import csv

# Selected records and reasons for selection
selected = [
    {
        "file": "human.gb",
        "species": "Homo sapiens",
        "accession": "NP_061820.1",
        "label": "Human",
        "reason": "Reference human CYCS protein"
    },
    {
        "file": "chimpanzee_refseq.gb",
        "species": "Pan troglodytes",
        "accession": "NP_001065289.1",
        "label": "Chimpanzee",
        "reason": "CYCS RefSeq candidate; preferred over predicted alternative"
    },
    {
        "file": "mouse.gb",
        "species": "Mus musculus",
        "accession": "NP_031834.1",
        "label": "Mouse",
        "reason": "Validated somatic Cycs protein"
    },
    {
        "file": "chicken_1.gb",
        "species": "Gallus gallus",
        "accession": "NP_001072946.1",
        "label": "Chicken",
        "reason": "Validated CYCS record; identical sequence to two other chicken records"
    },
    {
        "file": "zebrafish.gb",
        "species": "Danio rerio",
        "accession": "NP_001002068.1",
        "label": "Zebrafish",
        "reason": "Cycsb protein annotated as orthologous to human CYCS"
    }
]

input_dir = Path("data/raw/candidate_records/genbank")
output_dir = Path("data/processed")
output_dir.mkdir(parents=True, exist_ok=True)

combined_fasta = output_dir / "cytochrome_c_5species.fasta"
selection_report = output_dir / "sequence_selection.csv"

curated_records = []
selection_rows = []

print("Building curated cytochrome c dataset...\n")

for item in selected:
    file_path = input_dir / item["file"]

    if not file_path.exists():
        raise FileNotFoundError(f"Missing record: {file_path}")

    record = SeqIO.read(file_path, "genbank")

    # Verify the downloaded accession
    if record.id != item["accession"]:
        raise ValueError(
            f"Accession mismatch in {item['file']}: "
            f"expected {item['accession']}, got {record.id}"
        )

    # Verify the organism
    organism = record.annotations.get("organism", "")

    if organism != item["species"]:
        raise ValueError(
            f"Organism mismatch for {record.id}: {organism}"
        )

    # Add a clear species label to the FASTA description
    record.id = item["label"].lower()
    record.name = item["label"].lower()
    record.description = (
        f"{item['label']} | {item['species']} | "
        f"Original accession: {item['accession']}"
    )

    curated_records.append(record)

    selection_rows.append({
        "species": item["species"],
        "label": item["label"],
        "original_accession": item["accession"],
        "length_aa": len(record.seq),
        "selection_reason": item["reason"]
    })

    print(f"Selected: {item['label']}")
    print(f"Accession: {item['accession']}")
    print(f"Length: {len(record.seq)} amino acids\n")

# Save combined FASTA file
SeqIO.write(curated_records, combined_fasta, "fasta")

# Save selection documentation
with open(
    selection_report,
    "w",
    newline="",
    encoding="utf-8"
) as file:
    writer = csv.DictWriter(
        file,
        fieldnames=selection_rows[0].keys()
    )
    writer.writeheader()
    writer.writerows(selection_rows)

print("=" * 55)
print("CURATED DATASET SUMMARY")
print("=" * 55)
print("Species selected:", len(curated_records))
print("Total sequences:", len(curated_records))
print("Sequence lengths:", [len(r.seq) for r in curated_records])
print("Combined FASTA:", combined_fasta)
print("Selection report:", selection_report)
print("\nDataset construction completed.")
