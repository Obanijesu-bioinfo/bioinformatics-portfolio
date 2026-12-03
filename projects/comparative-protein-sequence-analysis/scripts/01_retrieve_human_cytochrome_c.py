
from Bio import Entrez, SeqIO
from pathlib import Path
import os

# Identify yourself to NCBI: the contact email is read from the environment
ncbi_email = os.environ.get("NCBI_EMAIL")
if not ncbi_email:
    raise SystemExit(
        "Set the NCBI_EMAIL environment variable to your email address "
        "before running this script (required by NCBI Entrez)."
    )
Entrez.email = ncbi_email

# Human cytochrome c RefSeq accession
accession = "NP_061820.1"

# Create output directory
output_dir = Path("data/raw")
output_dir.mkdir(parents=True, exist_ok=True)

output_file = output_dir / "human_cytochrome_c.fasta"

print("Retrieving human cytochrome c from NCBI...")

with Entrez.efetch(
    db="protein",
    id=accession,
    rettype="fasta",
    retmode="text"
) as handle:
    record = SeqIO.read(handle, "fasta")

# Save sequence
SeqIO.write(record, output_file, "fasta")

print("\nRetrieval successful!")
print("Sequence ID:", record.id)
print("Description:", record.description)
print("Protein length:", len(record.seq), "amino acids")
print("Saved to:", output_file)


