#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/../config.sh"
VCF="${OUT_DIR}/02_WGS/joint_call/four_samples.joint.raw.vcf.gz"
OUT="${OUT_DIR}/03_SnpEff"
mkdir -p "$OUT"
[[ -s "$VCF" ]] || { echo "缺少WGS原始联合VCF：$VCF" >&2; exit 1; }
[[ -s "$SNPEFF_JAR" ]] || { echo "SnpEff jar不存在：$SNPEFF_JAR" >&2; exit 1; }
[[ -s "$SNPEFF_CONFIG" ]] || { echo "SnpEff配置文件不存在：$SNPEFF_CONFIG" >&2; exit 1; }
[[ -d "$SNPEFF_DATA_DIR" ]] || { echo "SnpEff data目录不存在：$SNPEFF_DATA_DIR" >&2; exit 1; }
ANN="${OUT}/four_samples.joint.raw.snpeff.vcf"
if [[ "${FORCE_REBUILD:-0}" == "1" || ! -s "$ANN" ]]; then
  java "$SNPEFF_MEM" -jar "$SNPEFF_JAR" -c "$SNPEFF_CONFIG" \
    -dataDir "$SNPEFF_DATA_DIR" -ud 2000 "$SNPEFF_DB" "$VCF" > "$ANN"
fi
python3 "$(dirname "$0")/02_build_genome_sequencing_all_region.py" \
  "$ANN" "${OUT}/genome_sequencing_all_region.txt" \
  --big-sample "$WGS_BIG_SAMPLE" --small-sample "$WGS_SMALL_SAMPLE"
echo "历史规则WGS变异关联基因表：${OUT}/genome_sequencing_all_region.txt"
