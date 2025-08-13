#!/bin/bash

# Usage check
if [ "$#" -ne 2 ]; then
  echo "Usage: $0 <input_folder_with_vcf.gz> <output_folder>"
  exit 1
fi

INPUT_DIR="$1"
OUTPUT_DIR="$2"
CACHE_DIR="$HOME/.vep"
FORK=8  # Adjust based on your CPU cores
TOTAL_START=$(date +%s)

mkdir -p "$OUTPUT_DIR"

echo "Starting bulk annotation..."
echo "Input folder: $INPUT_DIR"
echo "Output folder: $OUTPUT_DIR"
echo "Using --fork $FORK"
echo "-----------------------------------------"

# Loop through each .vcf.gz file
for VCF_FILE in "$INPUT_DIR"/*.vcf.gz; do
  FILENAME=$(basename "$VCF_FILE" .vcf.gz)
  OUT_SUBDIR="${OUTPUT_DIR}/${FILENAME}"
  mkdir -p "$OUT_SUBDIR"

  OUTPUT_VCF="${OUT_SUBDIR}/${FILENAME}_annotated.vcf.gz"
  FILTERED_VCF="${OUT_SUBDIR}/${FILENAME}_nonsyn.vcf.gz"

  echo "Annotating: $FILENAME"
  FILE_START=$(date +%s)

  # Run VEP
  vep \
    --input_file "$VCF_FILE" \
    --output_file "$OUTPUT_VCF" \
    --vcf \
    --compress_output bgzip \
    --fork "$FORK" \
    --cache \
    --dir_cache "$CACHE_DIR" \
    --offline \
    --symbol \
    --protein \
    --canonical \
    --pick \
    --terms SO \
    --fields "Uploaded_variation,Location,Allele,Gene,Feature,Consequence,Protein_position,Amino_acids,Codons,SYMBOL,IMPACT" \
    --exclude_predicted \
    --force_overwrite

  # Index the annotated VCF
  tabix -p vcf "$OUTPUT_VCF"

  # Filter non-synonymous variants
  bcftools view -i 'INFO/CSQ ~ "missense_variant|stop_gained|frameshift_variant|start_lost|stop_lost|inframe_insertion|inframe_deletion|protein_altering_variant"' \
  "$OUTPUT_VCF" -Oz -o "$FILTERED_VCF"


  tabix -p vcf "$FILTERED_VCF"

  FILE_END=$(date +%s)
  FILE_DURATION=$((FILE_END - FILE_START))

  echo "Done: $FILENAME | Time: ${FILE_DURATION}s"
  echo "Annotated: $OUTPUT_VCF"
  echo "Filtered : $FILTERED_VCF"
  echo "-----------------------------------------"
done

TOTAL_END=$(date +%s)
TOTAL_DURATION=$((TOTAL_END - TOTAL_START))

echo "Bulk annotation complete!"
echo "Total time: ${TOTAL_DURATION}s"
