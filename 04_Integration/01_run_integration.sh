#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/../config.sh"
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
OUT="${OUT_DIR}/04_Integration"
WGS_GENES="${OUT_DIR}/03_SnpEff/genome_sequencing_all_region.txt"
RNA_GENES="${OUT_DIR}/01_RNAseq/DEG_result/core_candidate_earlyNoDiff_lateBothDEG.txt"
CDS="${OUT}/Snigrum.cds.fa"
PEP="${OUT}/Snigrum.pep.fa"
mkdir -p "$OUT"
for f in "$WGS_GENES" "$RNA_GENES" "$GTF" "$GTF_GENOME_FA" "$ANNO_FILE"; do
  [[ -s "$f" ]] || { echo "缺少联合分析输入：$f" >&2; exit 1; }
done
if [[ "${FORCE_REBUILD:-0}" == "1" || ! -s "$CDS" || ! -s "$PEP" ]]; then
  gffread "$GTF" -g "$GTF_GENOME_FA" -x "$CDS" -y "$PEP"
fi
python3 "${SCRIPT_DIR}/build_intersection_tables.py" \
  --wgs "$WGS_GENES" --rna "$RNA_GENES" --gtf "$GTF" \
  --cds "$CDS" --pep "$PEP" --anno "$ANNO_FILE" \
  --exclude-list "${SCRIPT_DIR}/historical_excluded_NLR_geneIDs.txt" \
  --outdir "$OUT" --strict "$STRICT_REPRODUCIBILITY"
