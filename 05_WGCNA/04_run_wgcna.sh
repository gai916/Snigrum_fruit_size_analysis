#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/../config.sh"
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
RNA_OUT="${OUT_DIR}/01_RNAseq"
STR_DIR="${RNA_OUT}/stringtie"
EXPR="${RNA_OUT}/DEG_result/datExpr_allgenes.rds"
CANDIDATE="${OUT_DIR}/04_Integration/candidate_515.list"
TRAITS="$TRAIT_FILE"
MAP="${OUT_DIR}/05_WGCNA/MSTRG_Snigrum_mapping.tsv"
OUT="${OUT_DIR}/05_WGCNA"
COLORS="${OUT}/WGCNA_allgenes_oneblock_moduleColors.rds"
NET="${OUT}/WGCNA_allgenes_oneblock_net.rds"
mkdir -p "$OUT"
for f in "$EXPR" "$CANDIDATE" "$TRAITS" "${STR_DIR}/merged_transcript.gtf" "${SCRIPT_DIR}/expected_candidate37_geneIDs.txt"; do
  [[ -s "$f" ]] || { echo "缺少WGCNA输入：$f" >&2; exit 1; }
done
python3 "${SCRIPT_DIR}/02_build_id_mapping.py" "${STR_DIR}/merged_transcript.gtf" "$MAP"
if [[ "${FORCE_REBUILD:-0}" == "1" || ! -s "$NET" || ! -s "$COLORS" ]]; then
  FORCE_REBUILD="${FORCE_REBUILD:-0}" "$RSCRIPT" "${SCRIPT_DIR}/01_build_network_and_traits.R" \
    "$EXPR" "$TRAITS" "$OUT" "$WGCNA_POWER" "$WGCNA_MAX_BLOCK" \
    "$WGCNA_MIN_MODULE" "$WGCNA_MERGE_CUT" "$THREADS_RNA"
else
  echo "跳过已有WGCNA网络；如需按当前表达矩阵重建，设置FORCE_REBUILD=1"
fi
WGCNA_MM_CUT="$WGCNA_MM_CUT" WGCNA_GS_CUT="$WGCNA_GS_CUT" \
  "$RSCRIPT" "${SCRIPT_DIR}/03_screen_candidates.R" \
  "$CANDIDATE" "$EXPR" "$COLORS" "$TRAITS" "$MAP" \
  "${OUT}/candidate_screen" "${SCRIPT_DIR}/expected_candidate37_geneIDs.txt"
