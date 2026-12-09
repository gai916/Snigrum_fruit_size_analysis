# Release Notes

## 1. Overview

This document describes the analytical settings, data processing procedures, workflow implementation, and software validation for the integrated genomic and transcriptomic analysis of fruit size variation in *Solanum nigrum*.

## 2. Analytical Settings

### 2.1 Temporal Differential Expression Analysis

- Gene expression filtering: `rowSums(counts) > 20`.
- Adjusted P-value threshold: `padj < 0.05`.
- Log2 fold change threshold: `|log2FC| > 0.5`.
- Temporal candidate selection: genes differentially expressed at both 40 and 55 DPA but not at 0 or 25 DPA.
- Variance-stabilizing transformation (VST): `blind = TRUE`.

### 2.2 Genomic Variant Analysis

- Genotype comparison between BIG and SN-14.
- Selection of contrasting homozygous genotypes (`0/0` versus `1/1`).
- Exclusion of multiallelic variant records.
- Retention of variants classified as HIGH or MODERATE impact by SnpEff.
- Extraction of gene identifiers from the fifth field of the ANN annotation.
- Genotypes of SN-17 and A6n are not additional filtering criteria in this module.

### 2.3 Integrated Candidate Gene Analysis

- Intersection of temporal differentially expressed genes and genes associated with genomic variants.
- Application of the gene exclusion list specified in the integration module.
- Excluded gene identifiers:
  - `Snigrum_NLR_00G000850`
  - `Snigrum_NLR_00G015550`
- Separate output of the complete intersection and the filtered candidate gene set.

### 2.4 Gene Identifier Mapping

- Mapping of transcriptomic network identifiers to reference gene identifiers using the StringTie merged GTF file.
- Selection of the first network identifier in the sorted mapping table when multiple network identifiers correspond to the same reference gene.
- Reporting of ambiguous identifier mappings.
- Termination of the mapping procedure when a network identifier corresponds to multiple reference genes.

### 2.5 Module–Trait Association Analysis

- Pearson correlation analysis between WGCNA modules and three fruit-related traits.
- Benjamini–Hochberg correction across all module–trait association tests.
- Significance threshold: FDR < 0.05.

### 2.6 Candidate Gene Prioritization

Candidate genes are prioritized using the following thresholds:

| Parameter | Threshold |
| --- | --- |
| Absolute module membership (MM) | >= 0.80 |
| Maximum absolute gene significance (GSmax) | >= 0.60 |

Dataset-specific candidate lists are provided for consistency assessment.

## 3. Workflow Implementation

The workflow includes the following features:

- Centralized configuration of input paths and analytical parameters.
- Input file and software dependency checks.
- Modular execution of analytical procedures.
- Module-specific execution logs.
- Optional regeneration of intermediate files using `FORCE_REBUILD=1`.
- Dataset-specific consistency checks.
- Generation of a workflow execution manifest.

## 4. Software Validation

The following checks were performed during workflow development:

| Validation procedure | Status |
| --- | --- |
| Shell script syntax checks (`bash -n`) | Passed |
| Python syntax checks (`python3 -m py_compile`) | Passed |
| Synthetic VCF genotype filtering tests | Passed |
| SnpEff annotation parsing tests | Passed |
| Candidate gene integration tests | Passed |
| GTF attribute parsing and identifier mapping tests | Passed |
| Candidate reference list uniqueness check | Passed |

The synthetic tests are available in `tests/smoke_test.sh`.

## 5. Execution Requirements

Full workflow execution requires:

- Raw RNA-seq sequencing reads.
- Whole-genome resequencing reads or a joint VCF file.
- Reference genome sequences and gene annotations.
- Gene functional annotation files.
- Fruit phenotypic data.
- Required bioinformatic software and R packages.

Input paths and software settings are specified in `config.sh`. Additional usage instructions are provided in `README.md`.

The workflow has undergone syntax checks and synthetic-data testing. End-to-end execution of the complete packaged workflow using the original sequencing datasets has not yet been verified.
