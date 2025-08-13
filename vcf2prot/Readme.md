# vcf2prot – Generate Personalized Protein FASTA Files

This module converts **annotated VCF files** into **personalized protein FASTA sequences** using the `vcf2prot` tool.
All steps are already provided in `vcf2prot.ipynb` – simply run the notebook cells in order.

## 1. Setup

Before running the main command, the notebook sets up all required variables (paths, environment variables, etc.).
You may need to update the file and directory paths in the notebook to match your local environment.

## 2. Main Command

The key cell in the notebook runs the batch processing loop:

```bash
%%bash
set -euo pipefail
set -x  # echo commands for debugging

# Paths (update to match your system)
IN_DIR="/path/to/annotated_bcf"
OUT_DIR="/path/to/fasta_files"
REF="/path/to/reference_flat.fasta"
VCF2PROT="/path/to/vcf2prot/bins/Linux/vcf2prot"

mkdir -p "$OUT_DIR"
shopt -s nullglob

for f in "$IN_DIR"/*.vcf "$IN_DIR"/*.vcf.gz; do
  [ -e "$f" ] || continue
  stem=$(basename "$f"); stem=${stem%.vcf}; stem=${stem%.vcf.gz}

  echo ">>> Processing: $stem"
  tmpdir=$(mktemp -d)

  "$VCF2PROT" -f "$f" -r "$REF" -v -g st -o "$tmpdir"

  for p in "$tmpdir"/*; do
    [ -e "$p" ] || continue
    mv "$p" "$OUT_DIR/${stem}__$(basename "$p")"
  done
  rmdir "$tmpdir"
done

echo "All done. Results in: $OUT_DIR"
```

## 3. Inputs & Outputs

* **Inputs:** Annotated VCFs (`.vcf` or `.vcf.gz`) from the data pipeline.
* **Reference:** `reference_flat.fasta` generated in the previous pipeline step.
* **Output:** Personalized protein FASTA files in `fasta_files/`.

**Note:** The script automatically processes all files in the input directory and names the outputs with the sample ID as a prefix.