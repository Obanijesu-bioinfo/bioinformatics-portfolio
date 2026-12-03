
from Bio import SeqIO
from pathlib import Path
from collections import defaultdict
import hashlib
import csv

genbank_dir = Path("data/raw/candidate_records/genbank")
output_dir = Path("results/tables")
output_dir.mkdir(parents=True, exist_ok=True)

records = []
sequence_groups = defaultdict(list)

print("=" * 70)
print("PROTEIN CANDIDATE AUDIT")
print("=" * 70)

for file_path in sorted(genbank_dir.glob("*.gb")):
    record = SeqIO.read(file_path, "genbank")

    sequence = str(record.seq)
    checksum = hashlib.sha256(sequence.encode()).hexdigest()

    # Extract useful annotation fields
    gene_names = []
    products = []
    protein_ids = []
    db_xrefs = []

    for feature in record.features:
        qualifiers = feature.qualifiers

        if "gene" in qualifiers:
            gene_names.extend(qualifiers["gene"])

        if "product" in qualifiers:
            products.extend(qualifiers["product"])

        if "protein_id" in qualifiers:
            protein_ids.extend(qualifiers["protein_id"])

        if "db_xref" in qualifiers:
            db_xrefs.extend(qualifiers["db_xref"])

    item = {
        "file": file_path.name,
        "accession": record.id,
        "organism": record.annotations.get("organism", ""),
        "description": record.description,
        "length_aa": len(sequence),
        "gene_names": "; ".join(sorted(set(gene_names))),
        "products": "; ".join(sorted(set(products))),
        "protein_ids": "; ".join(sorted(set(protein_ids))),
        "db_xrefs": "; ".join(sorted(set(db_xrefs))),
        "sequence_sha256": checksum,
    }

    records.append(item)
    sequence_groups[checksum].append(record.id)

    print(f"\nFile: {file_path.name}")
    print(f"Accession: {record.id}")
    print(f"Organism: {item['organism']}")
    print(f"Length: {len(sequence)} amino acids")
    print(f"Gene annotation: {item['gene_names'] or 'Not found'}")
    print(f"Product annotation: {item['products'] or 'Not found'}")
    print(f"Protein IDs: {item['protein_ids'] or 'Not found'}")
    print(f"Database cross-references: {item['db_xrefs'] or 'Not found'}")
    print(f"Sequence SHA-256: {checksum[:16]}...")

# Save the audit table
report_file = output_dir / "candidate_sequence_audit.csv"

with open(report_file, "w", newline="", encoding="utf-8") as file:
    writer = csv.DictWriter(file, fieldnames=records[0].keys())
    writer.writeheader()
    writer.writerows(records)

print("\n" + "=" * 70)
print("EXACT SEQUENCE COMPARISON")
print("=" * 70)

for checksum, accessions in sequence_groups.items():
    if len(accessions) > 1:
        print("\nIdentical sequence group:")
        for accession in accessions:
            print(" ", accession)

print("\nUnique amino acid sequences:", len(sequence_groups))
print("Total records audited:", len(records))
print("Audit report:", report_file)
print("\nCandidate audit completed.")
