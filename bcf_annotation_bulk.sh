#!/bin/bash

# Usage: ./annotate_all.sh input_dir output_dir

INPUT_DIR="$1"
OUTPUT_DIR="$2"

# Reference files
FASTA="GRCh37.primary_assembly.genome.fa"
GFF="Homo_sapiens.GRCh37.87.chr.gff3"

# Check required arguments
if [ -z "$INPUT_DIR" ] || [ -z "$OUTPUT_DIR" ]; then
  echo "Usage: $0 <input_dir> <output_dir>"
  exit 1
fi

# Create output directory if it doesn't exist
mkdir -p "$OUTPUT_DIR"

# Loop through all .vcf.gz files in input directory
for vcf in "$INPUT_DIR"/*.vcf.gz; do
  base=$(basename "$vcf" .vcf.gz)
  output="$OUTPUT_DIR/${base}_csq.vcf"

  echo "Annotating: $base.vcf.gz → $output"
  bcftools csq -f "$FASTA" -g "$GFF" -p a --ncsq 100 -O v -o "$output" "$vcf"

  if [ $? -eq 0 ]; then
    echo "Done: $output"
  else
    echo "Failed: $vcf"
  fi
done

echo "🎉 All files processed."
