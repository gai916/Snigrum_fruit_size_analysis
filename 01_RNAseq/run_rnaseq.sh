#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/../config.sh"
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
RNA_OUT="${OUT_DIR}/01_RNAseq"
DEG_OUT="${RNA_OUT}/DEG_result"
COUNT="${RNA_OUT}/stringtie/merged_quant/gene_count_matrix.csv"
EXPR="${DEG_OUT}/datExpr_allgenes.rds"
mkdir -p "$DEG_OUT"
bash "${SCRIPT_DIR}/01_fastp_qc.sh"
bash "${SCRIPT_DIR}/02_hisat2_align.sh"
bash "${SCRIPT_DIR}/03_stringtie_quant.sh"
[[ -s "$COUNT" ]] || { echo "StringTie gene count矩阵未生成：$COUNT" >&2; exit 1; }
"$RSCRIPT" "${SCRIPT_DIR}/04_temporal_DESeq2.R" "$COUNT" "$DEG_OUT" "$EXPR"
echo "RNA-seq模块完成：${DEG_OUT}/core_candidate_earlyNoDiff_lateBothDEG.txt"
echo "全基因VST矩阵（blind=TRUE）：$EXPR"
