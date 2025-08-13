#!/usr/bin/env bash
# Usage: ./extract_enst.sh <annot_dir> <out_ids_txt>

set -euo pipefail

ANNOT_DIR="$1"
OUT_IDS="$2"

if [ -z "${ANNOT_DIR:-}" ] || [ -z "${OUT_IDS:-}" ]; then
  echo "Usage: $0 <annot_dir> <out_ids_txt>"
  exit 1
fi

tmp_ids="$(mktemp)"
trap 'rm -f "$tmp_ids"' EXIT

shopt -s nullglob
for csq_vcf in "$ANNOT_DIR"/*_csq.vcf; do
  bcftools query -f '%INFO/BCSQ\n' "$csq_vcf" 2>/dev/null \
    | tr ',' '\n' \
    | cut -d'|' -f3 \
    | grep -E '^ENST[0-9]+' >> "$tmp_ids" || true
done
shopt -u nullglob

sort -u "$tmp_ids" > "$OUT_IDS"
echo "Wrote ENST IDs → $OUT_IDS"
