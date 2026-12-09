# Supplementary Genomic and Transcriptomic Analyses

## 1. Overview

This directory contains supplementary bioinformatic and statistical analysis scripts for investigating fruit size variation in *Solanum nigrum*.

The analyses include temporal differential gene expression, fruit-shape-related gene family identification, genomic variant characterization, structural variant annotation, reference genome assessment, candidate gene variation visualization, and fruit-trait correlation analysis.

## 2. Directory Structure

```text
Reviewer_analyses/
├── 01_RNAseq/
├── 02_Fruit_shape_families/
├── 03_WGS_variants/
├── 04_SV/
├── 05_Candidate37_variation_plot/
├── 05_Reference_audit/
├── 06_Data_manifest/
├── 07_Phenotype/
└── README.md
```

## 3. Analysis Modules

| Directory | Analysis | Main output |
| --- | --- | --- |
| `01_RNAseq/` | Temporal differential expression and candidate gene expression | Stage-specific DEG lists and expression matrices |
| `02_Fruit_shape_families/` | Identification and expression analysis of fruit-shape-related gene families | Candidate homologs and expression heatmaps |
| `03_WGS_variants/` | Small variant characterization across four accessions | Variant annotations, genotypes, and dosage information |
| `04_SV/` | Structural variant annotation | Candidate gene-associated structural variants |
| `05_Candidate37_variation_plot/` | Candidate gene variation visualization | Genomic variation figures |
| `05_Reference_audit/` | Reference genome assessment | Chromosome composition and sequence-name consistency |
| `06_Data_manifest/` | Sequencing data file assessment | MD5 checksums and file-size manifests |
| `07_Phenotype/` | Fruit-trait correlation analysis | Pearson and Spearman correlation results |

## 4. Temporal Differential Expression Analysis

### 4.1 Input Files

- Gene count matrix containing 69,971 genes and 24 RNA-seq samples.
- Candidate gene information table containing `Snigrum_ID` and `MSTRG_ID`.
- Gene identifier mapping table containing `MSTRG_ID` and `Snigrum_ID`.
- Temporal candidate gene list.

RNA-seq samples represent two accessions, BIG and SN-14, at four developmental stages (0, 25, 40, and 55 days post-anthesis, DPA), with three biological replicates per accession and developmental stage.

### 4.2 Analysis Parameters

Differential expression analysis is performed using DESeq2.

| Parameter | Setting |
| --- | --- |
| DESeq2 version | 1.42.1 |
| Adjusted P-value | < 0.05 |
| Absolute log2 fold change | > 0.5 |
| Developmental stages | 0, 25, 40, and 55 DPA |
| Biological replicates | 3 |
| VST transformation | `blind = TRUE` |

Temporal candidate genes are defined as:

```text
(DEG_40DPA ∩ DEG_55DPA) − (DEG_0DPA ∪ DEG_25DPA)
```

### 4.3 Usage

Run the following command from the `Reviewer_analyses` directory:

```bash
Rscript 01_RNAseq/01_reanalyse_historical_DEGs_and_37_expression_fixed.R \
  /path/to/gene_count_matrix.csv \
  /path/to/candidate37_WGCNA_priority.csv \
  /path/to/MSTRG_Snigrum_mapping_1217.tsv \
  /path/to/core_candidate_earlyNoDiff_lateBothDEG.txt \
  results/RNAseq
```

The gene count matrix must contain the required 69,971 genes and 24 samples. The supplied temporal candidate gene list is used for dataset consistency assessment.

### 4.4 Output

- Stage-specific differentially expressed gene lists.
- Temporal candidate gene list.
- Candidate gene differential expression statistics.
- Normalized gene expression matrices.
- Variance-stabilized expression matrices.
- Analysis parameter and software environment information.

## 5. Fruit-Shape-Related Gene Family Analysis

### 5.1 Reference Gene Families

The analysis focuses on four gene families associated with fruit development and morphology:

- SUN
- OVATE
- TRM
- OFP

Representative reference protein sequences are obtained from tomato (*Solanum lycopersicum*) and cucumber (*Cucumis sativus*).

Reference gene identifiers are provided in:

```text
02_Fruit_shape_families/reference_gene_queries.tsv
```

Reference protein sequences are provided in:

```text
02_Fruit_shape_families/reference_proteins.fasta
```

Reference sequence metadata and extraction scripts are available in:

```text
02_Fruit_shape_families/reference_sequences/
```

The tomato loci `Solyc02g085500` and `Solyc02g085510` are retained as separate reference entries.

### 5.2 Protein Sequence Similarity Search

Required input files:

- Reference protein FASTA file.
- *S. nigrum* protein FASTA file.

Reference FASTA headers follow the format:

```text
>Family|Species|ReferenceGeneID|Symbol
```

Example:

```text
>SUN|Solanum_lycopersicum|Solyc10g079240|SlSUN
```

Run the BLASTP analysis:

```bash
bash 02_Fruit_shape_families/01_blast_reference_families.sh \
  /path/to/Snigrum.pep.fa \
  02_Fruit_shape_families/reference_proteins.fasta \
  results/family_blast
```

### 5.3 BLASTP Parameters

| Parameter | Setting |
| --- | --- |
| Search algorithm | BLASTP |
| E-value threshold | 1e-5 |
| Maximum target sequences | 50 |
| Number of threads | 8 |

BLAST hits are ranked using bit score, E-value, and query coverage.

### 5.4 Candidate Homolog Identification and Expression Analysis

The following scripts are used for candidate homolog processing and expression visualization:

| Script | Function |
| --- | --- |
| `01_blast_reference_families.sh` | Protein database construction and BLASTP search |
| `02_summarize_blast_hits.py` | BLAST result processing and ranking |
| `03_filter_candidate_homologs.py` | Candidate homolog filtering |
| `04_extract_homolog_expression.py` | Extraction of candidate homolog expression information |
| `05_plot_homolog_heatmaps.R` | Gene expression heatmap generation |

### 5.5 Output

- BLASTP alignment results.
- Ranked protein sequence similarity results.
- Candidate homolog lists.
- Candidate homolog expression matrices.
- Developmental-stage differential expression statistics.
- Gene expression heatmaps.

Sequence similarity provides evidence for candidate homolog identification. Paralogs and homoeologs are retained as separate loci where appropriate. Sequence similarity alone does not establish one-to-one orthology.

## 6. Small Variant Analysis Across Four Accessions

### 6.1 Input Files

- Joint VCF containing four *S. nigrum* accessions.
- SnpEff functional variant annotations.
- Candidate gene identifier list.

The default VCF sample identifiers are:

| Accession | Sample identifier |
| --- | --- |
| BIG | `Big_LK` |
| SN-14 | `SN_14` |
| SN-17 | `SN_17` |
| 6n | `A6n` |

### 6.2 Variant Annotation

```bash
java -Xmx20g -jar /path/to/snpEff.jar -v Snigrum \
  BIG_small_solanum_nigrum.merge.vcf.gz \
  > BIG_small_solanum_nigrum.merge.snpeff.vcf
```

### 6.3 Usage

```bash
python3 03_WGS_variants/01_candidate37_four_accession_variant_audit.py \
  BIG_small_solanum_nigrum.merge.snpeff.vcf \
  03_WGS_variants/candidate37_geneIDs_reference.list \
  results/WGS
```

### 6.4 Output

- Candidate gene-associated variant sites.
- HIGH- and MODERATE-impact variant subsets.
- Genotype information for each accession.
- Ploidy and alternative allele dosage.
- Genotype classification.
- Unique gene-associated variant summaries.

Variant counts are calculated using unique gene–variant associations rather than repeated transcript annotation records.

The analysis reports the observed genotypes of all four accessions without requiring SN-17 and 6n to carry the same alleles as SN-14.

## 7. Structural Variant Annotation

### 7.1 Input Files

- Structural variant VCF.
- Reference genome GTF annotation.
- Candidate gene identifier list.

### 7.2 Usage

```bash
python3 04_SV/01_annotate_candidate37_SVs.py \
  /path/to/four_accessions.SV.vcf.gz \
  /path/to/Snigrum.integratedNLR.gtf \
  03_WGS_variants/candidate37_geneIDs_reference.list \
  results/SV \
  --flank 2000
```

### 7.3 Analysis Parameters

| Parameter | Setting |
| --- | --- |
| Gene-associated region | Gene body |
| Upstream flanking region | 2,000 bp |
| Downstream flanking region | 2,000 bp |

### 7.4 Output

- Candidate gene-associated structural variants.
- Gene-body structural variant overlaps.
- Upstream and downstream structural variant overlaps.
- Structural variant annotation summaries.

This module annotates structural variants from an existing SV call set. Structural variant detection must be performed separately using an appropriate variant caller.

## 8. Candidate Gene Variation Visualization

The visualization script is available at:

```text
05_Candidate37_variation_plot/02_plot_candidate37_variations.R
```

The script is used to visualize genomic variation associated with candidate genes.

Input files are derived from the small variant and structural variant analysis modules.

## 9. Reference Genome Assessment

### 9.1 Reference Genome

The reference genome corresponds to the H1 haplotype assembly of *Solanum nigrum* described by Kong et al. (2026).

Reference:

Kong et al. (2026). *Cell Reports*, 45(3), 117037.

DOI: https://doi.org/10.1016/j.celrep.2026.117037

Genome resources:

https://github.com/xfcypeng/Genome

Reference study BioProject:

https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA046083

The H1 assembly represents the A, B1, and B2 subgenomes of hexaploid *S. nigrum*.

### 9.2 Input Files

- Reference genome FASTA.
- Reference genome GTF annotation.
- Joint VCF (optional).

### 9.3 Usage

```bash
python3 05_Reference_audit/01_audit_H1_reference.py \
  /path/to/Snigrum.fasta \
  /path/to/Snigrum.integratedNLR.gtf \
  --vcf /path/to/BIG_small_solanum_nigrum.merge.vcf.gz \
  --out results/H1_reference
```

### 9.4 Output

- Reference sequence composition.
- Chromosome and subgenome statistics.
- Gene annotation statistics.
- FASTA, GTF, and VCF sequence-name consistency information.

The script assesses reference sequence identifiers and genome composition. Assembly accession information must be obtained from the associated reference genome metadata.

## 10. Sequencing Data Manifest

The following script generates sequencing data file manifests:

```text
06_Data_manifest/make_data_manifest.sh
```

Input data consist of raw sequencing files in FASTQ or FQ format.

The main outputs include:

- Sequencing file names.
- File sizes.
- MD5 checksums.

Additional instructions are available in:

```text
06_Data_manifest/README.md
```

## 11. Fruit-Trait Correlation Analysis

### 11.1 Input Data

Individual fruit measurements are organized using the template:

```text
07_Phenotype/phenotype_template.csv
```

The analyzed traits include:

- Fruit longitudinal diameter.
- Fruit transverse diameter.
- Individual fruit weight.
- Seed number.

Each row represents an individual fruit observation.

### 11.2 Usage

```bash
Rscript 07_Phenotype/01_fruit_trait_correlations.R \
  /path/to/fruit_phenotype_raw.csv \
  results/Phenotype_correlations
```

### 11.3 Statistical Analysis

- Pearson correlation analysis.
- Spearman rank correlation analysis.
- Correlation analysis across all accessions.
- Accession-specific correlation analysis.
- Plant-level correlation analysis when plant identifiers are available.

Missing observations are handled using pairwise complete observations without imputation.

### 11.4 Output

- Correlation coefficients.
- Statistical significance results.
- Pairwise sample sizes.
- Accession-specific correlation summaries.
- Plant-level correlation summaries when applicable.

## 12. Software Requirements

The analyses require the following software:

| Software | Application |
| --- | --- |
| R | Statistical analysis and visualization |
| DESeq2 | Differential gene expression analysis |
| Python 3 | Sequence and variant data processing |
| BLAST+ | Protein sequence similarity search |
| SnpEff | Functional variant annotation |
| Java | SnpEff execution |
| Bash | Workflow execution and data processing |

## 13. Data Availability

Raw RNA-seq sequencing data are deposited in the Genome Sequence Archive (GSA) at the National Genomics Data Center (NGDC).

- BioProject: PRJCA082723
- RNA-seq accession: CRA056144

GSA:

https://ngdc.cncb.ac.cn/gsa

Reference genome resources are available from the associated genome publication and its data repositories.

Raw sequencing reads, complete reference genome files, and joint variant datasets are not included in this code repository and must be obtained separately.

## 14. Notes

- Configure input paths according to the local computing environment.
- Use consistent reference genome and gene annotation versions throughout the analyses.
- Preserve accession identifiers and individual fruit measurements in the input datasets.
- Candidate homolog identification and genomic variant association provide computational evidence and require appropriate biological interpretation and experimental validation.

