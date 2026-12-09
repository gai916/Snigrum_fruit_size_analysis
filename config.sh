#!/usr/bin/env bash
# Configuration for integrated genomic and transcriptomic
# analysis of fruit size variation in Solanum nigrum.
# Configure input paths, software dependencies, and analysis
# parameters before running the workflow.

# Project and output directories
PIPELINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="${PROJECT_DIR:-$(dirname "$PIPELINE_DIR")}"
OUT_DIR="${OUT_DIR:-${PROJECT_DIR}/Snigrum_5module_results}"

# Reference genome and annotation resources
WGS_REF="${WGS_REF:-${PROJECT_DIR}/Snigrum.fasta}"
GTF="${GTF:-${PROJECT_DIR}/Index/Snigrum.integratedNLR.gtf}"
GTF_GENOME_FA="${GTF_GENOME_FA:-${PROJECT_DIR}/Index/Snigrum.fasta}"
RNA_INDEX="${RNA_INDEX:-${PROJECT_DIR}/Index/naive_index}"
ANNO_FILE="${ANNO_FILE:-${PROJECT_DIR}/Sequencing_transcriptome/Snigrum.GO.IPR.Ara.xls}"

# Whole-genome resequencing input settings
# auto: use an existing VCF if available, otherwise use FASTQ files
# vcf: use an existing joint VCF file
# fastq: perform alignment and joint variant calling
WGS_MODE="${WGS_MODE:-auto}"
WGS_VCF_INPUT="${WGS_VCF_INPUT:-${PROJECT_DIR}/BIG_small_solanum_nigrum.merge.vcf.gz}"

# Sample identifiers for genotype comparison
WGS_BIG_SAMPLE="${WGS_BIG_SAMPLE:-Big_LK}"
WGS_SMALL_SAMPLE="${WGS_SMALL_SAMPLE:-SN_14}"

# Sequencing and phenotypic data
RNA_RAW_DIR="${RNA_RAW_DIR:-${PROJECT_DIR}/Transcriptome}"
WGS_RAW_DIR="${WGS_RAW_DIR:-${PROJECT_DIR}}"
TRAIT_FILE="${TRAIT_FILE:-${PROJECT_DIR}/Transcriptome/fruit_traits.csv}"

# Software executables
FASTP="${FASTP:-fastp}"
RSCRIPT="${RSCRIPT:-Rscript}"
PREPDE="${PREPDE:-${PIPELINE_DIR}/01_RNAseq/prepDE.py}"

# Optional ISA-L shared library directory
ISA_L_LIB="${ISA_L_LIB:-}"
if [[ -n "$ISA_L_LIB" && -d "$ISA_L_LIB" ]]; then
  case ":${LD_LIBRARY_PATH:-}:" in
    *":${ISA_L_LIB}:"*) ;;
    *) export LD_LIBRARY_PATH="${ISA_L_LIB}${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}" ;;
  esac
fi

# SnpEff configuration
SNPEFF_JAR="${SNPEFF_JAR:-${PROJECT_DIR}/software/snpEff/snpEff.jar}"
SNPEFF_CONFIG="${SNPEFF_CONFIG:-${PROJECT_DIR}/software/snpEff/snpEff.config}"
SNPEFF_DATA_DIR="${SNPEFF_DATA_DIR:-${PROJECT_DIR}/software/snpEff/data}"
SNPEFF_DB="${SNPEFF_DB:-Snigrum}"
SNPEFF_MEM="${SNPEFF_MEM:--Xmx20g}"

# Computational resources and sequencing parameters
THREADS_RNA="${THREADS_RNA:-6}"
THREADS_WGS="${THREADS_WGS:-12}"
THREADS_FASTP_WGS="${THREADS_FASTP_WGS:-8}"
READ_LENGTH="${READ_LENGTH:-75}"
MIN_MAPQ="${MIN_MAPQ:-20}"
MIN_BASEQ="${MIN_BASEQ:-20}"

# WGCNA network construction parameters
WGCNA_POWER="${WGCNA_POWER:-30}"
WGCNA_MAX_BLOCK="${WGCNA_MAX_BLOCK:-70000}"
WGCNA_MIN_MODULE="${WGCNA_MIN_MODULE:-30}"
WGCNA_MERGE_CUT="${WGCNA_MERGE_CUT:-0.25}"

# Candidate gene selection thresholds
WGCNA_MM_CUT="${WGCNA_MM_CUT:-0.80}"
WGCNA_GS_CUT="${WGCNA_GS_CUT:-0.60}"

# Dataset-specific consistency checks
# 1: enable consistency checks
# 0: disable dataset-specific consistency checks
# These values are used for validation, not candidate selection.
STRICT_REPRODUCIBILITY="${STRICT_REPRODUCIBILITY:-1}"

EXPECTED_TEMPORAL_GENES="${EXPECTED_TEMPORAL_GENES:-1217}"
EXPECTED_WGS_GENES="${EXPECTED_WGS_GENES:-56497}"
EXPECTED_INTERSECTION_GENES="${EXPECTED_INTERSECTION_GENES:-517}"
EXPECTED_INITIAL_CANDIDATES="${EXPECTED_INITIAL_CANDIDATES:-515}"
EXPECTED_WGCNA_GENES="${EXPECTED_WGCNA_GENES:-68277}"
EXPECTED_WGCNA_MODULES="${EXPECTED_WGCNA_MODULES:-32}"
EXPECTED_MAPPED_GENES="${EXPECTED_MAPPED_GENES:-494}"
EXPECTED_SIGNIFICANT_MODULES="${EXPECTED_SIGNIFICANT_MODULES:-13}"
EXPECTED_TRAIT_CANDIDATES="${EXPECTED_TRAIT_CANDIDATES:-163}"
EXPECTED_HIGH_PRIORITY_GENES="${EXPECTED_HIGH_PRIORITY_GENES:-37}"

# Export workflow parameters
export THREADS_RNA THREADS_WGS THREADS_FASTP_WGS READ_LENGTH
export STRICT_REPRODUCIBILITY EXPECTED_TEMPORAL_GENES EXPECTED_WGS_GENES
export EXPECTED_INTERSECTION_GENES EXPECTED_INITIAL_CANDIDATES EXPECTED_WGCNA_GENES
export EXPECTED_WGCNA_MODULES EXPECTED_MAPPED_GENES EXPECTED_SIGNIFICANT_MODULES
export EXPECTED_TRAIT_CANDIDATES EXPECTED_HIGH_PRIORITY_GENES

# Create output directories
mkdir -p "$OUT_DIR" "$OUT_DIR/logs"
