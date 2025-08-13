#!/bin/bash

# Usage check
if [ "$#" -ne 1 ]; then
  echo "Usage: $0 <input_vcf.gz>"
  exit 1
fi

# Start timer
START_TIME=$(date +%s)

# Input and output setup
INPUT_VCF="$1"
BASENAME=$(basename "$INPUT_VCF" .vcf.gz)
OUTPUT_VCF="${BASENAME}_annotated.vcf.gz"
FILTERED_VCF="${BASENAME}_nonsyn.vcf.gz"
SUMMARY_HTML="${BASENAME}_summary.html"
CACHE_DIR="$HOME/.vep"

echo "Starting VEP annotation for: $INPUT_VCF"

# Run VEP (VCF output only)
vep \
  --input_file "$INPUT_VCF" \
  --output_file "$OUTPUT_VCF" \
  --vcf \
  --compress_output bgzip \
  --cache \
  --dir_cache "$CACHE_DIR" \
  --offline \
  --symbol \
  --protein \
  --canonical \
  --terms SO \
  --fields "Uploaded_variation,Location,Allele,Gene,Feature,Consequence,Protein_position,Amino_acids,Codons,SYMBOL,IMPACT" \
  --force_overwrite \
  --exclude_predicted

# Index the VCF output
tabix -p vcf "$OUTPUT_VCF"

# Filter non-synonymous (protein-altering) variants from VCF
bcftools view -i 'INFO/Consequence ~ "missense_variant|stop_gained|frameshift_variant|start_lost|stop_lost|inframe_insertion|inframe_deletion|protein_altering_variant"' \
  "$OUTPUT_VCF" -Oz -o "$FILTERED_VCF"
tabix -p vcf "$FILTERED_VCF"

# End timer
END_TIME=$(date +%s)
DURATION=$((END_TIME - START_TIME))

# Output stats
echo "Annotation complete."
echo "Time taken: $DURATION seconds"
echo "Annotated VCF size: $(du -h "$OUTPUT_VCF" | cut -f1)"
echo "Filtered VCF (non-synonymous) size: $(du -h "$FILTERED_VCF" | cut -f1)"
echo "Output saved to: $OUTPUT_VCF"
echo "Filtered saved to: $FILTERED_VCF"
