import requests
import os

def fetch_protein_fasta(transcript_id):
    url = f"https://grch37.rest.ensembl.org/sequence/id/{transcript_id}?type=protein"
    headers = {"Content-Type": "text/x-fasta"}
    response = requests.get(url, headers=headers)
    if response.ok:
        return f">{transcript_id}\n" + "\n".join(response.text.split('\n')[1:]) + "\n"
    else:
        return None

# Step 1: Fetch and write initial reference.fasta
with open("enst_ids.txt") as f:
    ids = [line.strip() for line in f if line.strip()]

with open("reference.fasta", "w") as out:
    for tid in ids:
        fasta = fetch_protein_fasta(tid)
        if fasta:
            out.write(fasta)
        else:
            print(f"[WARNING] Failed to fetch {tid}")

# Step 2: Flatten sequences into reference_flat.fasta
with open("reference.fasta", "r") as infile, open("reference_flat.fasta", "w") as outfile:
    seq = ""
    for line in infile:
        line = line.strip()
        if line.startswith(">"):
            if seq:
                outfile.write(seq + "\n")
                seq = ""
            outfile.write(line + "\n")
        else:
            seq += line
    if seq:
        outfile.write(seq + "\n")

# Step 3: Delete the original multi-line FASTA
os.remove("reference.fasta")

print("reference_flat.fasta is ready for vcf2prot.")
