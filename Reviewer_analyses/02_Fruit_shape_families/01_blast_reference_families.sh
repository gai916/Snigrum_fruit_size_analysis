#!/usr/bin/env bash
set -euo pipefail
if [[ $# -lt 3 ]]; then
  echo "Usage: $0 <Snigrum.pep.fa> <tomato_cucumber_reference_proteins.fa> <outdir>" >&2
  exit 1
fi
PEP=$(realpath "$1")
QUERY=$(realpath "$2")
OUT=$3
mkdir -p "$OUT/db"
command -v makeblastdb >/dev/null || { echo "makeblastdb not found" >&2; exit 1; }
command -v blastp >/dev/null || { echo "blastp not found" >&2; exit 1; }
makeblastdb -in "$PEP" -dbtype prot -parse_seqids -out "$OUT/db/Snigrum_pep" > "$OUT/makeblastdb.log" 2>&1
blastp -query "$QUERY" -db "$OUT/db/Snigrum_pep" \
  -evalue 1e-5 -max_target_seqs 50 -num_threads "${THREADS:-8}" \
  -outfmt '6 qseqid sseqid pident length qlen slen evalue bitscore qcovs' \
  -out "$OUT/blastp_all_hits.tsv"
python3 "$(dirname "$0")/02_summarize_blast_hits.py" \
  "$OUT/blastp_all_hits.tsv" "$OUT/fruit_shape_family_hits.tsv"
echo "BLASTP results: $OUT"
