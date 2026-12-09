#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/../config.sh"
OUT="${OUT_DIR}/02_WGS"
CLEAN="${OUT}/clean_fq"
MAP="${OUT}/mapping"
VCF_DIR="${OUT}/joint_call"
mkdir -p "$CLEAN" "$MAP" "$VCF_DIR"

mode="$WGS_MODE"
if [[ "$mode" == "auto" ]]; then
  if [[ -s "$WGS_VCF_INPUT" ]]; then mode="vcf"; else mode="fastq"; fi
fi
raw="${VCF_DIR}/four_samples.joint.raw.vcf.gz"

if [[ "$mode" == "vcf" ]]; then
  [[ -s "$WGS_VCF_INPUT" ]] || { echo "历史原始VCF不存在：$WGS_VCF_INPUT" >&2; exit 1; }
  if [[ "${FORCE_REBUILD:-0}" == "1" || ! -s "$raw" ]]; then
    # 仅压缩/规范化容器格式，不拆分多等位位点；历史筛选会跳过多ALT记录。
    bcftools view -Oz -o "$raw" "$WGS_VCF_INPUT"
    bcftools index -f "$raw"
  fi
  bcftools query -l "$raw" > "${VCF_DIR}/joint_vcf_samples.txt"
  grep -Fxq "$WGS_BIG_SAMPLE" "${VCF_DIR}/joint_vcf_samples.txt" || {
    echo "VCF中找不到BIG样本：$WGS_BIG_SAMPLE" >&2; exit 1;
  }
  grep -Fxq "$WGS_SMALL_SAMPLE" "${VCF_DIR}/joint_vcf_samples.txt" || {
    echo "VCF中找不到SN-14样本：$WGS_SMALL_SAMPLE" >&2; exit 1;
  }
  echo "使用历史四样本合并VCF：$WGS_VCF_INPUT"
  echo "后续变异筛选仅比较 $WGS_BIG_SAMPLE 与 $WGS_SMALL_SAMPLE，以复现历史56,497基因集合。"
  exit 0
fi

if [[ "$mode" != "fastq" ]]; then echo "WGS_MODE只能为auto、vcf或fastq" >&2; exit 1; fi
[[ -s "$WGS_REF" ]] || { echo "WGS参考基因组不存在：$WGS_REF" >&2; exit 1; }
require_samples=(Big_LK SN_14 SN_17 A6n)
for sample in "${require_samples[@]}"; do
  r1="${WGS_RAW_DIR}/${sample}_1.fq.gz"; r2="${WGS_RAW_DIR}/${sample}_2.fq.gz"
  [[ -s "$r1" && -s "$r2" ]] || { echo "缺少WGS FASTQ：$r1 或 $r2" >&2; exit 1; }
  out1="${CLEAN}/${sample}.1_clean.fq.gz"; out2="${CLEAN}/${sample}.2_clean.fq.gz"
  if [[ "${FORCE_REBUILD:-0}" == "1" || ! -s "$out1" || ! -s "$out2" ]]; then
    "$FASTP" -i "$r1" -I "$r2" -o "$out1" -O "$out2" \
      -q 20 -l 50 -w "$THREADS_FASTP_WGS" \
      -h "${OUT}/${sample}_fastp.html" -j "${OUT}/${sample}_fastp.json" \
      > "${OUT}/${sample}_fastp.log" 2>&1
  fi
done

[[ -s "${WGS_REF}.amb" ]] || bwa index "$WGS_REF"
[[ -s "${WGS_REF}.fai" ]] || samtools faidx "$WGS_REF"
dict="${WGS_REF%.*}.dict"
[[ -s "$dict" ]] || gatk CreateSequenceDictionary -R "$WGS_REF"

for sample in "${require_samples[@]}"; do
  bam="${MAP}/${sample}.sort.markdup.bam"
  if [[ "${FORCE_REBUILD:-0}" != "1" && -s "$bam" && -s "${bam}.bai" ]]; then
    echo "跳过已有WGS MarkDuplicates BAM：$sample"; continue
  fi
  r1="${CLEAN}/${sample}.1_clean.fq.gz"; r2="${CLEAN}/${sample}.2_clean.fq.gz"
  sorted="${MAP}/${sample}.sort.bam"
  bwa mem -R "@RG\tID:${sample}\tSM:${sample}\tPL:Illumina" -t "$THREADS_WGS" \
    "$WGS_REF" "$r1" "$r2" \
    | samtools sort -O BAM -@ "$THREADS_WGS" -m 2G -o "$sorted"
  gatk --java-options "-Xmx10G -XX:ParallelGCThreads=${THREADS_WGS}" MarkDuplicates \
    -I "$sorted" -O "$bam" -M "${MAP}/${sample}.markdup.metrics.txt"
  samtools index -@ "$THREADS_WGS" "$bam"
  samtools flagstat "$bam" > "${MAP}/${sample}.flagstat.txt"
  rm -f "$sorted"
done

bams=("${MAP}/Big_LK.sort.markdup.bam" "${MAP}/SN_14.sort.markdup.bam" \
      "${MAP}/SN_17.sort.markdup.bam" "${MAP}/A6n.sort.markdup.bam")
for bam in "${bams[@]}"; do
  [[ -s "$bam" && -s "${bam}.bai" ]] || { echo "缺少联合检测BAM：$bam" >&2; exit 1; }
  samtools quickcheck -v "$bam"
done

if [[ "${FORCE_REBUILD:-0}" == "1" || ! -s "$raw" ]]; then
  # 保留原始多等位记录，历史重建脚本对多ALT记录整体排除。
  bcftools mpileup --threads "$THREADS_WGS" -f "$WGS_REF" \
    -q "$MIN_MAPQ" -Q "$MIN_BASEQ" -a FORMAT/AD,FORMAT/DP -Ou "${bams[@]}" \
  | bcftools call --threads "$THREADS_WGS" -m -v -Oz -o "$raw"
  bcftools index -f "$raw"
  bcftools stats "$raw" > "${VCF_DIR}/four_samples.joint.raw.stats.txt"
fi
bcftools query -l "$raw" > "${VCF_DIR}/joint_vcf_samples.txt"
grep -Fxq "$WGS_BIG_SAMPLE" "${VCF_DIR}/joint_vcf_samples.txt" || { echo "VCF缺少BIG样本" >&2; exit 1; }
grep -Fxq "$WGS_SMALL_SAMPLE" "${VCF_DIR}/joint_vcf_samples.txt" || { echo "VCF缺少SN-14样本" >&2; exit 1; }
echo "四样本联合VCF完成：$raw"
echo "历史候选筛选比较样本：$WGS_BIG_SAMPLE vs $WGS_SMALL_SAMPLE"
