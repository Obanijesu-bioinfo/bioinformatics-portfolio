
from Bio import Entrez, SeqIO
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

species_list = [
    "Pan troglodytes",
    "Mus musculus",
    "Gallus gallus",
    "Danio rerio"
]

for species in species_list:
    print("\n" + "=" * 65)
    print(f"SEARCHING: {species}")
    print("=" * 65)

    search_term = (
        f'"cytochrome c"[Protein Name] '
        f'AND "{species}"[Organism] '
        f'AND srcdb_refseq[PROP]'
    )

    with Entrez.esearch(
        db="protein",
        term=search_term,
        retmax=10
    ) as handle:
        search_results = Entrez.read(handle)

    protein_ids = search_results["IdList"]

    if not protein_ids:
        print("No RefSeq candidates found.")
        time.sleep(0.4)
        continue

    with Entrez.efetch(
        db="protein",
        id=",".join(protein_ids),
        rettype="gb",
        retmode="text"
    ) as handle:
        records = list(SeqIO.parse(handle, "genbank"))

    for record in records:
        print("\nAccession:", record.id)
        print("Description:", record.description)
        print("Length:", len(record.seq), "amino acids")

    time.sleep(0.4)

print("\nCandidate search completed.")
