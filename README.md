# Integrated Genomics and Transcriptomics Identify Candidate Genes Associated with Fruit Size Variation in *Solanum nigrum*

## 1. Overview

This repository contains the bioinformatic and statistical analysis scripts associated with the study of fruit size variation in *Solanum nigrum*. The analytical framework integrates transcriptome sequencing, whole-genome resequencing, functional variant annotation, and weighted gene co-expression network analysis (WGCNA) to identify and prioritize candidate genes associated with fruit size variation.

## 2. Repository Structure

```text
Snigrum_fruit_size_analysis/
├── 01_RNAseq/
├── 02_WGS/
├── 03_SnpEff/
├── 04_Integration/
├── 05_WGCNA/
├── Reviewer_analyses/
├── tests/
├── config.sh
├── run_all.sh
├── REVISION_NOTES.md
└── README.md
```

| Directory or file | Description |
|---|---|
| `01_RNAseq/` | RNA-seq data processing and differential expression analysis |
| `02_WGS/` | Whole-genome resequencing data processing and variant calling |
| `03_SnpEff/` | Functional annotation and filtering of genomic variants |
| `04_Integration/` | Integration of transcriptomic and genomic candidate genes |
| `05_WGCNA/` | Co-expression network analysis and candidate gene prioritization |
| `Reviewer_analyses/` | Additional bioinformatic and statistical analyses |
| `tests/` | Pipeline testing scripts |
| `config.sh` | Input paths, software settings, and analysis parameters |
| `run_all.sh` | Main workflow execution script |
| `REVISION_NOTES.md` | Workflow revision notes |

## 3. Software Requirements

The following software packages are required for the main workflow and associated analyses.

| Software | Application |
|---|---|
| fastp | Sequencing read quality control |
| HISAT2 | RNA-seq read alignment |
| SAMtools | Alignment processing and indexing |
| StringTie | Transcript assembly and expression quantification |
| prepDE.py | Gene-level and transcript-level count matrix generation |
| DESeq2 | Differential gene expression analysis |
| BWA | Whole-genome sequencing read alignment |
| GATK | Duplicate marking and alignment processing |
| BCFtools | Genomic variant calling and processing |
| SnpEff | Functional annotation of genomic variants |
| gffread | Transcript and protein sequence extraction |
| WGCNA | Weighted gene co-expression network analysis |
| BLAST+ | Protein sequence similarity analysis |
| Python 3 | Data processing and candidate gene integration |
| R | Statistical analysis and visualization |
| Java | SnpEff execution |

Software paths and environment-specific settings can be configured in `config.sh`.

## 4. Input Data

The following input files and reference resources are required.

| Input | Default file or directory | Description |
|---|---|---|
| RNA-seq reads | `Transcriptome/` | Paired-end FASTQ files for 24 samples |
| WGS variants | `BIG_small_solanum_nigrum.merge.vcf.gz` | Joint variant calls for four accessions |
| WGS reads | User-defined paths | Paired-end whole-genome sequencing reads |
| Reference genome | `Snigrum.fasta` | *S. nigrum* reference genome sequence |
| HISAT2 index | `Index/naive_index.*.ht2` | Reference genome alignment index |
| Genome annotation | `Index/Snigrum.integratedNLR.gtf` | Gene and transcript annotations |
| Annotation-associated genome | `Index/Snigrum.fasta` | Genome sequence corresponding to the GTF annotation |
| Functional annotation | `Sequencing_transcriptome/Snigrum.GO.IPR.Ara.xls` | Gene functional annotations |
| Fruit trait data | `Transcriptome/fruit_traits.csv` | Fruit phenotypic measurements |
| SnpEff resources | User-defined paths | SnpEff JAR file, configuration file, and genome database |

### 4.1 RNA-seq Samples

The RNA-seq dataset consists of two *S. nigrum* accessions, BIG and SN-14, sampled at four fruit developmental stages:

- 0 days post-anthesis (DPA)
- 25 DPA
- 40 DPA
- 55 DPA

Three biological replicates are included for each accession at each developmental stage, resulting in 24 RNA-seq samples.

Paired-end sequencing files should follow the naming convention:

```text
SampleName_1.fq.gz
SampleName_2.fq.gz
```

Sample identifiers must be consistent across sequencing files, expression matrices, and phenotypic data.

### 4.2 Whole-Genome Resequencing Samples

The whole-genome resequencing dataset includes four *S. nigrum* accessions:

| Accession | Description |
|---|---|
| BIG | Large-fruited accession |
| SN-14 | Small-fruited accession |
| SN-17 | Small-fruited accession |
| 6n | Small-fruited accession |

The workflow accepts either an existing joint VCF file or paired-end whole-genome resequencing reads.

### 4.3 Phenotypic Data

The fruit trait input table for WGCNA should contain the following columns:

| Column | Description |
|---|---|
| `Sample` | Sample identifier |
| `Fruit_Length` | Longitudinal fruit diameter |
| `Fruit_Width` | Transverse fruit diameter |
| `Fruit_Weight` | Individual fruit weight |

The input table should contain 24 rows corresponding to the RNA-seq samples.

All phenotypic measurements should be supplied using consistent measurement units.

## 5. Analysis Workflow

### 5.1 RNA-seq Data Processing and Differential Expression Analysis

Raw RNA-seq reads are processed using fastp, aligned to the reference genome using HISAT2, and quantified using StringTie. Gene-level count matrices are generated using prepDE.py.

Differential expression analysis is performed using DESeq2.

The main filtering parameters are:

| Parameter | Value |
|---|---|
| Minimum total gene count | Greater than 20 across all samples |
| Adjusted P-value | Less than 0.05 |
| Absolute log2 fold change | Greater than 0.5 |
| Developmental stages | 0, 25, 40, and 55 DPA |

Candidate genes are selected by identifying genes that are significantly differentially expressed between BIG and SN-14 at both 40 and 55 DPA but are not significantly differentially expressed at 0 or 25 DPA.

The selection procedure is expressed as:

```text
(DEG_40DPA ∩ DEG_55DPA) − (DEG_0DPA ∪ DEG_25DPA)
```

### 5.2 Whole-Genome Resequencing Analysis

Whole-genome resequencing reads are processed using fastp and aligned to the reference genome using BWA.

Alignment files are processed using SAMtools and GATK. Genomic variants are identified using BCFtools.

An existing joint VCF file can also be supplied directly to the workflow.

### 5.3 Functional Annotation of Genomic Variants

Genomic variants are functionally annotated using SnpEff.

The main variant filtering criteria implemented in this module are:

| Parameter | Setting |
|---|---|
| Functional impact | HIGH or MODERATE |
| Genotype comparison | Opposite homozygous genotypes |
| Genotype states | 0/0 versus 1/1, or vice versa |
| Accessions compared | BIG and SN-14 |
| Multiallelic sites | Excluded |
| Gene identifier | Extracted from the SnpEff ANN field |

SN-17 and 6n are retained in the joint VCF for additional four-accession variant analyses.

### 5.4 Integration of Transcriptomic and Genomic Data

Candidate genes identified through temporal differential expression analysis are integrated with genes associated with functionally annotated genomic variants.

Gene identifiers are matched across the transcriptomic, genomic, and functional annotation datasets.

The integration module applies a predefined exclusion list containing the following two NLR gene identifiers:

```text
Snigrum_NLR_00G000850
Snigrum_NLR_00G015550
```

The complete intersection, excluded gene identifiers, retained candidate genes, and associated functional annotations are exported separately.

### 5.5 Weighted Gene Co-expression Network Analysis

Gene expression values are transformed using the variance-stabilizing transformation (VST) implemented in DESeq2.

Weighted gene co-expression networks are constructed using WGCNA.

The main network construction and candidate selection parameters are:

| Parameter | Value |
|---|---|
| Expression transformation | DESeq2 VST |
| VST blind | TRUE |
| Network type | Signed |
| TOM type | Signed |
| Soft-thresholding power | 30 |
| Maximum block size | 70000 |
| Minimum module size | 30 |
| Module merging threshold | 0.25 |
| Correlation method | Pearson |
| Multiple testing correction | Benjamini–Hochberg |
| Module–trait FDR | Less than 0.05 |
| Absolute module membership (MM) | At least 0.80 |
| Maximum absolute gene significance (GSmax) | At least 0.60 |

Module–trait associations are evaluated using longitudinal fruit diameter, transverse fruit diameter, and individual fruit weight.

Integrated candidate genes are mapped to the co-expression network and prioritized according to module–trait associations, module membership, and gene significance.

## 6. Configuration and Execution

### 6.1 Download the Repository

```bash
git clone https://github.com/gai916/Snigrum_fruit_size_analysis.git
cd Snigrum_fruit_size_analysis
```

### 6.2 Configure Input Files

Before running the workflow, edit `config.sh` to specify the local project directory, input files, reference genome, annotation files, software paths, and output directory.

The main configuration variables include:

| Variable | Description |
|---|---|
| `WGS_MODE` | Whole-genome resequencing input mode |
| `WGS_VCF_INPUT` | Path to the input VCF file |
| `GTF_GENOME_FA` | Genome FASTA corresponding to the GTF annotation |
| `FASTP` | Path to the fastp executable |
| `RSCRIPT` | Path to the Rscript executable |
| `ISA_L_LIB` | ISA-L library path, if required |
| `OUT_DIR` | Analysis output directory |
| `FORCE_REBUILD` | Regeneration of intermediate results |
| `STRICT_REPRODUCIBILITY` | Reference dataset consistency checks |

All input paths should be adjusted according to the local computing environment.

### 6.3 WGS Input Modes

Three input modes are supported.

| Mode | Description |
|---|---|
| `auto` | Uses an existing VCF when available; otherwise processes WGS FASTQ files |
| `vcf` | Uses a specified VCF file |
| `fastq` | Performs read processing, alignment, and variant calling from FASTQ files |

To use an existing VCF file:

```bash
WGS_MODE=vcf \
WGS_VCF_INPUT=/path/to/input.vcf.gz \
bash run_all.sh
```

To perform analysis from raw WGS sequencing reads:

```bash
WGS_MODE=fastq bash run_all.sh
```

### 6.4 Run the Complete Workflow

After configuring the required input files and software dependencies, execute:

```bash
bash run_all.sh
```

To regenerate intermediate analysis results:

```bash
FORCE_REBUILD=1 bash run_all.sh
```

Original sequencing reads, reference genome files, and input VCF files are not removed by this option.

### 6.5 Run Individual Modules

Individual modules can be enabled or disabled using the following variables:

| Variable | Analysis module |
|---|---|
| `RUN_RNASEQ` | RNA-seq analysis |
| `RUN_WGS` | Whole-genome resequencing analysis |
| `RUN_SNPEFF` | Variant annotation |
| `RUN_INTEGRATION` | Transcriptomic and genomic data integration |
| `RUN_WGCNA` | Co-expression network analysis |

For example, to execute the WGCNA module using previously generated intermediate files:

```bash
RUN_RNASEQ=0 \
RUN_WGS=0 \
RUN_SNPEFF=0 \
RUN_INTEGRATION=0 \
RUN_WGCNA=1 \
bash run_all.sh
```

When upstream modules are disabled, the corresponding intermediate files must already be available in the output directory.

### 6.6 Analysis Consistency Checks

The workflow includes optional dataset-specific consistency checks for intermediate gene sets, network modules, candidate gene counts, and gene identifiers.

These checks are enabled by default through:

```bash
STRICT_REPRODUCIBILITY=1
```

The reference dataset-specific checks can be disabled when applying the workflow to alternative datasets:

```bash
STRICT_REPRODUCIBILITY=0 bash run_all.sh
```

Candidate gene selection is performed according to the specified analytical criteria and statistical thresholds.

## 7. Output Files

The main output files are organized by analysis module within the configured output directory.

### 7.1 RNA-seq Analysis

| Output file | Description |
|---|---|
| `01_RNAseq/DEG_result/core_candidate_earlyNoDiff_lateBothDEG.txt` | Candidate genes identified through temporal differential expression analysis |
| `01_RNAseq/DEG_result/datExpr_allgenes.rds` | Transformed gene expression matrix for co-expression network analysis |

### 7.2 Whole-Genome Resequencing Analysis

| Output file | Description |
|---|---|
| `02_WGS/joint_call/four_samples.joint.raw.vcf.gz` | Joint genomic variant calls generated from WGS reads |

### 7.3 Functional Variant Annotation

| Output file | Description |
|---|---|
| `03_SnpEff/genome_sequencing_all_region.txt` | Functionally annotated variants and associated gene identifiers |

### 7.4 Integrated Candidate Gene Analysis

| Output file | Description |
|---|---|
| `04_Integration/intersection_genes.list` | Intersection of transcriptomic and genomic candidate genes |
| `04_Integration/candidate_515.list` | Retained candidate gene identifiers |
| `04_Integration/excluded_2_NLR.tsv` | Excluded NLR gene identifiers |
| `04_Integration/table_final_intersection.tsv` | Integrated candidate gene annotation table |

### 7.5 WGCNA and Candidate Gene Prioritization

The main WGCNA output directory is `05_WGCNA/`.

| Output file | Description |
|---|---|
| `WGCNA_network_summary.txt` | Co-expression network summary |
| `candidate_screen/candidate_network_mapping.tsv` | Candidate gene mapping to the co-expression network |
| `candidate_screen/candidate_unmapped_geneIDs.txt` | Candidate genes not mapped to the network |
| `candidate_screen/candidate_163_trait_associated_modules.tsv` | Candidate genes within trait-associated modules |
| `candidate_screen/candidate163_score.csv` | Module membership and gene significance scores |
| `candidate_screen/candidate37_WGCNA_MM_GS.csv` | Prioritized candidate genes and associated network statistics |
| `candidate_screen/candidate_high_priority_geneIDs.txt` | High-priority candidate gene identifiers |

### 7.6 Execution Records

| Output | Description |
|---|---|
| `run_manifest.txt` | Workflow execution information |
| `logs/` | Module-specific execution logs |

## 8. Additional Analyses

The `Reviewer_analyses/` directory contains additional scripts for genomic, transcriptomic, and phenotypic analyses.

| Directory | Description |
|---|---|
| `01_RNAseq/` | Differential expression and expression profiling of candidate genes |
| `02_Fruit_shape_families/` | Identification and expression analysis of fruit size- and shape-related gene homologs |
| `03_WGS_variants/` | Genomic variant analysis across four accessions |
| `04_SV/` | Structural variant annotation |
| `05_Candidate37_variation_plot/` | Candidate gene variation visualization |
| `05_Reference_audit/` | Reference genome and annotation assessment |
| `06_Data_manifest/` | Sequencing data and input file documentation |
| `07_Phenotype/` | Fruit trait correlation analysis |

The fruit size- and shape-related homolog analysis includes reference proteins and associated metadata for the SUN, OVATE, OFP, and TRM gene families.

Additional usage instructions are provided in `Reviewer_analyses/README.md`.

## 9. Data Availability

The RNA-seq data associated with this study have been deposited in the Genome Sequence Archive (GSA) at the National Genomics Data Center (NGDC), China National Center for Bioinformation.

| Dataset | Accession number |
|---|---|
| BioProject | PRJCA082723 |
| RNA-seq | CRA056144 |
| Whole-genome resequencing | Pending |

- GSA: https://ngdc.cncb.ac.cn/gsa
- RNA-seq: https://ngdc.cncb.ac.cn/gsa/browse/CRA056144
- BioProject: https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA082723

## 10. Usage Notes

Input datasets, reference genome sequences, genome annotations, and sample identifiers should be consistent across analysis modules.

The software environment and input data should be configured before executing the workflow. Dataset-specific consistency checks and predefined gene exclusion lists should be reviewed when applying the workflow to other datasets.

The repository includes testing scripts for selected workflow components. Complete end-to-end execution using the original sequencing datasets has not yet been verified for this packaged workflow.

## 11. Citation

If you use the scripts or analytical framework provided in this repository, please cite the associated manuscript:

**Integrated Genomics and Transcriptomics Identify Candidate Genes Associated with Fruit Size Variation in *Solanum nigrum*.**

Full bibliographic information will be updated upon publication.
