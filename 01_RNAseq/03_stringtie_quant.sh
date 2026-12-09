#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/../config.sh"
[[ -s "$GTF" ]] || { echo "参考GTF不存在：$GTF" >&2; exit 1; }
[[ -s "$PREPDE" ]] || { echo "prepDE.py不存在：$PREPDE" >&2; exit 1; }
OUT="${OUT_DIR}/01_RNAseq"
BAM_DIR="${OUT}/BAM_sam"
STR_DIR="${OUT}/stringtie"
FIRST="${STR_DIR}/first_pass"
MERGED="${STR_DIR}/merged_quant"
mkdir -p "$FIRST" "$MERGED"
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

# 1. 逐样本参考注释引导定量。
for sample in "${samples[@]}"; do
  bam="${BAM_DIR}/${sample}.sort.bam"
  [[ -s "$bam" ]] || { echo "缺少排序BAM：$bam" >&2; exit 1; }
  gtf="${FIRST}/${sample}.gtf"
  if [[ "${FORCE_REBUILD:-0}" != "1" && -s "$gtf" && -s "${FIRST}/${sample}_abundance.tsv" ]]; then
    echo "跳过已有StringTie首轮结果：$sample"; continue
  fi
  stringtie "$bam" -G "$GTF" -e -B -p "$THREADS_RNA" \
    -o "$gtf" -A "${FIRST}/${sample}_abundance.tsv"
done

# 2. 显式合并24个样本的GTF。
first_list="${STR_DIR}/first_pass_gtf_list.txt"
: > "$first_list"
for sample in "${samples[@]}"; do
  [[ -s "${FIRST}/${sample}.gtf" ]] || { echo "缺少首轮GTF：$sample" >&2; exit 1; }
  printf '%s\n' "${FIRST}/${sample}.gtf" >> "$first_list"
done
if [[ "${FORCE_REBUILD:-0}" == "1" || ! -s "${STR_DIR}/merged_transcript.gtf" ]]; then
  stringtie --merge -G "$GTF" -o "${STR_DIR}/merged_transcript.gtf" "$first_list"
fi

# 3. 使用merged GTF对24个样本重新定量。
for sample in "${samples[@]}"; do
  bam="${BAM_DIR}/${sample}.sort.bam"; gtf="${MERGED}/${sample}.gtf"
  if [[ "${FORCE_REBUILD:-0}" != "1" && -s "$gtf" && -s "${MERGED}/${sample}_abundance.tsv" ]]; then
    echo "跳过已有merged GTF定量：$sample"; continue
  fi
  stringtie "$bam" -G "${STR_DIR}/merged_transcript.gtf" -e -B -p "$THREADS_RNA" \
    -o "$gtf" -A "${MERGED}/${sample}_abundance.tsv"
done

# 4. prepDE.py输入为两列：样本名、对应GTF路径。
prepde_list="${MERGED}/gtf_list.txt"
: > "$prepde_list"
for sample in "${samples[@]}"; do
  [[ -s "${MERGED}/${sample}.gtf" ]] || { echo "缺少merged定量GTF：$sample" >&2; exit 1; }
  printf '%s\t%s\n' "$sample" "${MERGED}/${sample}.gtf" >> "$prepde_list"
done
if [[ "${FORCE_REBUILD:-0}" == "1" || ! -s "${MERGED}/gene_count_matrix.csv" || ! -s "${MERGED}/transcript_count_matrix.csv" ]]; then
  python3 "$PREPDE" -i "$prepde_list" -g "${MERGED}/gene_count_matrix.csv" \
    -t "${MERGED}/transcript_count_matrix.csv" -l "$READ_LENGTH"
fi
python3 "$(dirname "$0")/make_gene_tpm_matrix.py" "$MERGED" "${MERGED}/gene_tpm_matrix.tsv" "${samples[@]}"
echo "基因count：${MERGED}/gene_count_matrix.csv"
echo "转录本count：${MERGED}/transcript_count_matrix.csv"
echo "基因TPM：${MERGED}/gene_tpm_matrix.tsv"
