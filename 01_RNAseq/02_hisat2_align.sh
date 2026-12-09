#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/../config.sh"
[[ -s "${RNA_INDEX}.1.ht2" || -s "${RNA_INDEX}.1.ht2l" ]] || {
  echo "HISAT2索引不存在：${RNA_INDEX}.1.ht2/ht2l" >&2; exit 1;
}
OUT="${OUT_DIR}/01_RNAseq"
CLEAN="${OUT}/clean_fq"
BAM_DIR="${OUT}/BAM_sam"
mkdir -p "$BAM_DIR"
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
  r1="${CLEAN}/${sample}.1_clean.fq.gz"; r2="${CLEAN}/${sample}.2_clean.fq.gz"
  [[ -s "$r1" && -s "$r2" ]] || { echo "缺少clean FASTQ：$sample" >&2; exit 1; }
  bam="${BAM_DIR}/${sample}.sort.bam"
  if [[ "${FORCE_REBUILD:-0}" != "1" && -s "$bam" && -s "${bam}.bai" ]]; then
    echo "跳过已有HISAT2 BAM：$sample"; continue
  fi
  sam="${BAM_DIR}/${sample}.sam"; tmpbam="${BAM_DIR}/${sample}.bam"
  hisat2 -p "$THREADS_RNA" -x "$RNA_INDEX" -1 "$r1" -2 "$r2" -S "$sam" \
    2> "${BAM_DIR}/${sample}.hisat2.log"
  samtools view -@ "$THREADS_RNA" -bS "$sam" -o "$tmpbam"
  samtools sort -@ "$THREADS_RNA" -o "$bam" "$tmpbam"
  samtools index -@ "$THREADS_RNA" "$bam"
  rm -f "$sam" "$tmpbam"
done
echo "RNA-seq HISAT2比对完成：$BAM_DIR"
