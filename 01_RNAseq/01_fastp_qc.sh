#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/../config.sh"
OUT="${OUT_DIR}/01_RNAseq"
CLEAN="${OUT}/clean_fq"
REPORT="${OUT}/fastp_report"
mkdir -p "$CLEAN" "$REPORT"

samples=(
  BIG_0DPA_1 BIG_0DPA_2 BIG_0DPA_3
  BIG_25DPA-C1 BIG_25DPA-C2 BIG_25DPA-C3
  BIG_40DPA-C1 BIG_40DPA-C2 BIG_40DPA-C3
  BIG_55DPA-C1 BIG_55DPA-C2 BIG_55DPA-C3
  SN_14_0DPA_1 SN_14_0DPA_2 SN_14_0DPA_3
  SN_14_25DPA-C1 SN_14_25DPA-C2 SN_14_25DPA-C3
  SN_14_40DPA-C1 SN_14_40DPA-C2 SN_14_40DPA-C3
  SN_14_55DPA-C1 SN_14_55DPA-C2 SN_14_55DPA-C3
)

for sample in "${samples[@]}"; do
  r1="${RNA_RAW_DIR}/${sample}_1.fq.gz"
  r2="${RNA_RAW_DIR}/${sample}_2.fq.gz"
  [[ -s "$r1" && -s "$r2" ]] || { echo "缺少RNA-seq输入：$r1 或 $r2" >&2; exit 1; }
  out1="${CLEAN}/${sample}.1_clean.fq.gz"
  out2="${CLEAN}/${sample}.2_clean.fq.gz"
  if [[ "${FORCE_REBUILD:-0}" != "1" && -s "$out1" && -s "$out2" ]]; then
    echo "跳过已有fastp结果：$sample"; continue
  fi
  "$FASTP" -i "$r1" -I "$r2" -o "$out1" -O "$out2" \
    -w "$THREADS_RNA" -h "${REPORT}/${sample}.html" \
    -j "${REPORT}/${sample}.json" > "${REPORT}/${sample}.log" 2>&1
done
echo "RNA-seq fastp质控完成：$CLEAN"
