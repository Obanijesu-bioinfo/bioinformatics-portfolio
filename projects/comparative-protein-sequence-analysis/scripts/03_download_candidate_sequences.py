
from Bio import Entrez, SeqIO
from pathlib import Path
import csv
import time
import os

# Identify yourself to NCBI: the contact email is read from the environment
ncbi_email = os.environ.get("NCBI_EMAIL")
if not ncbi_email:
    raise SystemExit(
        "Set the NCBI_EMAIL environment variable to your email address "
        "before running this script (required by NCBI Entrez)."
    )
Entrez.email = ncbi_email

# Candidate protein accessions
candidates = {
    "human": "NP_061820.1",
    "chimpanzee_refseq": "NP_001065289.1",
    "chimpanzee_predicted": "XP_009429932.1",
    "mouse": "NP_031834.1",
    "chicken_1": "NP_001072946.1",
    "chicken_2": "NP_001385227.1",
    "chicken_3": "NP_001385228.1",
    "zebrafish": "NP_001002068.1",
}

# Output directories
raw_dir = Path("data/raw/candidate_records")
fasta_dir = raw_dir / "fasta"
genbank_dir = raw_dir / "genbank"

fasta_dir.mkdir(parents=True, exist_ok=True)
genbank_dir.mkdir(parents=True, exist_ok=True)

manifest_file = raw_dir / "candidate_manifest.csv"
error_file = raw_dir / "download_errors.txt"

manifest = []
errors = []

print("Starting candidate sequence retrieval...\n")

for label, accession in candidates.items():

    print(f"Retrieving {label}: {accession}")

    try:
        with Entrez.efetch(
            db="protein",
            id=accession,
            rettype="gb",
            retmode="text"
        ) as handle:
            record = SeqIO.read(handle, "genbank")

        # Save original GenBank record
        genbank_path = genbank_dir / f"{label}.gb"
        SeqIO.write(record, genbank_path, "genbank")

        # Save protein sequence in FASTA format
        fasta_path = fasta_dir / f"{label}.fasta"
        SeqIO.write(record, fasta_path, "fasta")

        manifest.append({
            "label": label,
            "requested_accession": accession,
            "returned_accession": record.id,
            "description": record.description,
            "organism": record.annotations.get("organism", ""),
            "length_aa": len(record.seq),
            "fasta_file": str(fasta_path),
            "genbank_file": str(genbank_path),
        })

        print(f"  Success: {record.id}")
        print(f"  Organism: {record.annotations.get('organism', 'Unknown')}")
        print(f"  Length: {len(record.seq)} amino acids\n")

    except Exception as error:
        message = f"{accession} ({label}): {error}"
        errors.append(message)
        print(f"  FAILED: {error}\n")

    # Avoid sending requests too quickly
    time.sleep(0.5)

# Save the candidate manifest
with open(manifest_file, "w", newline="", encoding="utf-8") as file:
    writer = csv.DictWriter(file, fieldnames=[
        "label",
        "requested_accession",
        "returned_accession",
        "description",
        "organism",
        "length_aa",
        "fasta_file",
        "genbank_file",
    ])
    writer.writeheader()
    writer.writerows(manifest)

# Save any retrieval errors
with open(error_file, "w", encoding="utf-8") as file:
    if errors:
        file.write("\n".join(errors))
    else:
        file.write("No retrieval errors.")

print("=" * 55)
print("RETRIEVAL SUMMARY")
print("=" * 55)
print(f"Successful records: {len(manifest)}")
print(f"Failed records: {len(errors)}")
print(f"Manifest: {manifest_file}")
print(f"Errors: {error_file}")
print("\nCandidate retrieval completed.")
