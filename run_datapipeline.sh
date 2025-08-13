#!/usr/bin/env bash
# Usage: ./run_datapipeline.sh <vcf_input_dir> <annot_output_dir> [work_dir]

set -euo pipefail

INPUT_DIR="${1:-}"
ANNOT_DIR="${2:-}"
WORK_DIR="${3:-$PWD}"  # Defaults to current directory if not provided

if [[ -z "$INPUT_DIR" || -z "$ANNOT_DIR" ]]; then
  echo "Usage: $0 <vcf_input_dir> <annot_output_dir> [work_dir]"
  exit 1
fi

mkdir -p "$ANNOT_DIR" "$WORK_DIR"

echo "Input VCF dir:   $INPUT_DIR"
echo "Annotated dir:   $ANNOT_DIR"
echo "Working dir:     $WORK_DIR"

# Example pipeline steps
./bcf_annotation_bulk.sh "$INPUT_DIR" "$ANNOT_DIR"
./extract_enst.sh "$ANNOT_DIR" "$WORK_DIR/enst_ids.txt"

pushd "$WORK_DIR" >/dev/null
python3 build_ref_fasta.py
popd >/dev/null

echo "Done."
