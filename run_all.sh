#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
source "${ROOT}/config.sh"

RUN_RNASEQ="${RUN_RNASEQ:-1}"
RUN_WGS="${RUN_WGS:-1}"
RUN_SNPEFF="${RUN_SNPEFF:-1}"
RUN_INTEGRATION="${RUN_INTEGRATION:-1}"
RUN_WGCNA="${RUN_WGCNA:-1}"

require_file() {
  [[ -s "$1" ]] || { echo "缺少文件：$1" >&2; exit 1; }
}
require_cmd() {
  local x="$1"
  if [[ "$x" == */* ]]; then
    [[ -x "$x" ]] || { echo "程序不可执行：$x" >&2; exit 1; }
  else
    command -v "$x" >/dev/null 2>&1 || { echo "找不到程序：$x" >&2; exit 1; }
  fi
}

# ---------- 运行前检查：避免跑到中途才发现路径或软件缺失 ----------
require_file "$GTF"
require_file "$GTF_GENOME_FA"
require_file "$ANNO_FILE"
require_file "$PREPDE"
require_file "${ROOT}/04_Integration/historical_excluded_NLR_geneIDs.txt"
require_file "${ROOT}/05_WGCNA/expected_candidate37_geneIDs.txt"
require_cmd python3
require_cmd "$RSCRIPT"

if [[ "$RUN_RNASEQ" == "1" ]]; then
  [[ -s "${RNA_INDEX}.1.ht2" || -s "${RNA_INDEX}.1.ht2l" ]] || {
    echo "HISAT2索引不存在：${RNA_INDEX}.1.ht2 或 .1.ht2l" >&2; exit 1;
  }
  require_cmd "$FASTP"
  require_cmd hisat2
  require_cmd samtools
  require_cmd stringtie
  require_cmd gffread
  "$RSCRIPT" -e 'suppressPackageStartupMessages(library(DESeq2))' >/dev/null
  python3 - "$RNA_RAW_DIR" <<'PYRNA'
from pathlib import Path
import sys
root = Path(sys.argv[1])
samples = [
    *(f"BIG_0DPA_{i}" for i in range(1,4)),
    *(f"BIG_25DPA-C{i}" for i in range(1,4)),
    *(f"BIG_40DPA-C{i}" for i in range(1,4)),
    *(f"BIG_55DPA-C{i}" for i in range(1,4)),
    *(f"SN_14_0DPA_{i}" for i in range(1,4)),
    *(f"SN_14_25DPA-C{i}" for i in range(1,4)),
    *(f"SN_14_40DPA-C{i}" for i in range(1,4)),
    *(f"SN_14_55DPA-C{i}" for i in range(1,4)),
]
missing = [str(root / f"{s}_{mate}.fq.gz") for s in samples for mate in (1,2)
           if not (root / f"{s}_{mate}.fq.gz").is_file()]
if missing:
    raise SystemExit("缺少RNA-seq FASTQ，前10个缺失路径：\n" + "\n".join(missing[:10]))
print("RNA-seq原始输入检查通过：24个样本、48个FASTQ")
PYRNA
fi

# WGS_MODE=auto：有历史原始VCF则优先使用；否则从WGS FASTQ开始。
WGS_EFFECTIVE_MODE="$WGS_MODE"
if [[ "$WGS_MODE" == "auto" ]]; then
  if [[ -s "$WGS_VCF_INPUT" ]]; then WGS_EFFECTIVE_MODE="vcf"; else WGS_EFFECTIVE_MODE="fastq"; fi
fi
if [[ "$RUN_WGS" == "1" ]]; then
  require_cmd bcftools
  if [[ "$WGS_EFFECTIVE_MODE" == "vcf" ]]; then
    require_file "$WGS_VCF_INPUT"
  elif [[ "$WGS_EFFECTIVE_MODE" == "fastq" ]]; then
    require_file "$WGS_REF"
    require_cmd "$FASTP"
    require_cmd bwa
    require_cmd samtools
    require_cmd gatk
    python3 - "$WGS_RAW_DIR" <<'PYWGS'
from pathlib import Path
import sys
root = Path(sys.argv[1])
samples = ("Big_LK", "SN_14", "SN_17", "A6n")
missing = [str(root / f"{s}_{mate}.fq.gz") for s in samples for mate in (1,2)
           if not (root / f"{s}_{mate}.fq.gz").is_file()]
if missing:
    raise SystemExit("缺少WGS FASTQ，前8个缺失路径：\n" + "\n".join(missing[:8]))
print("WGS原始输入检查通过：4个材料、8个FASTQ")
PYWGS
  else
    echo "WGS_MODE只能为auto、vcf或fastq：$WGS_MODE" >&2; exit 1
  fi
fi

if [[ "$RUN_INTEGRATION" == "1" ]]; then
  require_cmd gffread
fi

if [[ "$RUN_SNPEFF" == "1" ]]; then
  require_file "$SNPEFF_JAR"
  require_file "$SNPEFF_CONFIG"
  [[ -d "$SNPEFF_DATA_DIR" ]] || { echo "SnpEff data目录不存在：$SNPEFF_DATA_DIR" >&2; exit 1; }
  require_cmd java
fi

if [[ "$RUN_WGCNA" == "1" ]]; then
  require_file "$TRAIT_FILE"
  "$RSCRIPT" -e 'suppressPackageStartupMessages(library(WGCNA))' >/dev/null
  python3 - "$TRAIT_FILE" <<'PYTRAIT'
import csv, math, sys
with open(sys.argv[1], newline="", encoding="utf-8-sig") as f:
    rows = list(csv.DictReader(f))
required = {"Sample", "Fruit_Length", "Fruit_Width", "Fruit_Weight"}
if len(rows) != 24 or not required.issubset(rows[0] if rows else {}):
    raise SystemExit("fruit_traits.csv必须包含24行，并含Sample、Fruit_Length、Fruit_Width、Fruit_Weight四列")
if len({r["Sample"] for r in rows}) != 24:
    raise SystemExit("fruit_traits.csv的Sample必须唯一")
for i, row in enumerate(rows, 2):
    for col in ("Fruit_Length", "Fruit_Width", "Fruit_Weight"):
        try:
            x = float(row[col])
            if not math.isfinite(x): raise ValueError
        except Exception:
            raise SystemExit(f"fruit_traits.csv第{i}行{col}为空或非数值")
print("果实性状表检查通过：24个样本、三项性状均为有效数值")
PYTRAIT
fi

run_step() {
  local name="$1"; shift
  local log="${OUT_DIR}/logs/${name}_$(date +%Y%m%d_%H%M%S).log"
  echo
  echo "========== ${name} 开始：$(date) =========="
  "$@" 2>&1 | tee "$log"
  echo "========== ${name} 完成：$(date) =========="
}

[[ "$RUN_RNASEQ" == "1" ]] && run_step "01_RNAseq" bash "${ROOT}/01_RNAseq/run_rnaseq.sh"
[[ "$RUN_WGS" == "1" ]] && run_step "02_WGS" bash "${ROOT}/02_WGS/01_wgs_fastp_bwa_jointcall.sh"
[[ "$RUN_SNPEFF" == "1" ]] && run_step "03_SnpEff" bash "${ROOT}/03_SnpEff/01_snpeff_annotate.sh"
[[ "$RUN_INTEGRATION" == "1" ]] && run_step "04_Integration" bash "${ROOT}/04_Integration/01_run_integration.sh"
[[ "$RUN_WGCNA" == "1" ]] && run_step "05_WGCNA" bash "${ROOT}/05_WGCNA/04_run_wgcna.sh"

if [[ "$RUN_WGCNA" == "1" ]]; then
  result="${OUT_DIR}/05_WGCNA/candidate_screen/candidate_high_priority_geneIDs.txt"
  [[ -s "$result" ]] || { echo "未生成最终37基因列表：$result" >&2; exit 1; }
  n="$(grep -cve '^[[:space:]]*$' "$result")"
  [[ "$n" -eq "$EXPECTED_HIGH_PRIORITY_GENES" ]] || {
    echo "最终候选基因数量不是${EXPECTED_HIGH_PRIORITY_GENES}，实际为${n}；请检查日志。" >&2; exit 1;
  }
fi

{
  echo "Run date: $(date -Is)"
  echo "Project: $PROJECT_DIR"
  echo "Output: $OUT_DIR"
  echo "WGS mode: $WGS_EFFECTIVE_MODE"
  echo "WGS VCF input: $WGS_VCF_INPUT"
  echo "RNA GTF: $GTF"
  echo "Genome FASTA: $GTF_GENOME_FA"
  echo "Annotation: $ANNO_FILE"
  echo "Trait file: $TRAIT_FILE"
  echo "Strict reproducibility: $STRICT_REPRODUCIBILITY"
} > "${OUT_DIR}/run_manifest.txt"

echo
echo "五模块流程执行完成：$(date)"
echo "结果目录：${OUT_DIR}"
if [[ "$RUN_WGCNA" == "1" ]]; then
  echo "最终37基因：${OUT_DIR}/05_WGCNA/candidate_screen/candidate_high_priority_geneIDs.txt"
fi
