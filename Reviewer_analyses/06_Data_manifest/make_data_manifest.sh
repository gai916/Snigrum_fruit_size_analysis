#!/usr/bin/env bash
# Create checksums and a file manifest for RNA-seq/WGS repository submission.
set -euo pipefail
if [[ $# -lt 2 ]]; then echo "Usage: $0 <raw_data_directory> <output_directory>" >&2; exit 1; fi
RAW=$(realpath "$1"); OUT=$2; mkdir -p "$OUT"
find "$RAW" -type f \( -name '*.fastq.gz' -o -name '*.fq.gz' -o -name '*.fastq' -o -name '*.fq' \) -print0 \
  | sort -z | xargs -0 -r md5sum > "$OUT/raw_reads_md5sum.txt"
find "$RAW" -type f \( -name '*.fastq.gz' -o -name '*.fq.gz' -o -name '*.fastq' -o -name '*.fq' \) -printf '%p\t%s\n' \
  | sort > "$OUT/raw_reads_file_manifest.tsv"
echo "Created: $OUT/raw_reads_md5sum.txt and raw_reads_file_manifest.tsv"
