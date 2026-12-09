# Solanum nigrum manuscript revision: code-based reviewer analyses

This add-on package is designed to address reviewer comments that can be resolved computationally. It does **not** overwrite the original 1,217 → 515 → 494 → 163 → 37 candidate-selection pipeline.

## What is included

| Reviewer comment | Script | Input | Main output |
|---|---|---|---|
| R1-1: SUN / OVATE / TRM / OFP expression | `02_Fruit_shape_families/01_blast_reference_families.sh` + `01_RNAseq/01_reanalyse_historical_DEGs_and_37_expression.R` | Reference protein FASTA, `Snigrum.pep.fa`, historical count matrix, mapping table | BLAST-ranked S. nigrum family hits; expression and stage-wise DE results |
| R2-2: early vs late divergence | `01_RNAseq/01_reanalyse_historical_DEGs_and_37_expression.R` | Historical 69,971 × 24 count matrix, 1,217 list, ID map | 0/25/40/55 DPA DEG lists, exact 1,217-set reproduction, 37-gene stage-wise results |
| R1-2 / R2-4: variants in 37 genes and four accessions | `03_WGS_variants/01_candidate37_four_accession_variant_audit.py` | One joint four-accession SnpEff-annotated VCF | All variant sites, HIGH/MODERATE subset, per-accession genotype/dosage, unique-site summary |
| R1-2: structural variants | `04_SV/01_annotate_candidate37_SVs.py` | SV VCF, GTF, 37 list | Candidate gene-body and optional flank overlaps |
| R2-1 / Editor-8: H1 reference audit | `05_Reference_audit/01_audit_H1_reference.py` | FASTA, GTF, optional VCF | H1 chromosome/subgenome counts and sequence-name consistency |
| Editor-1: data submission preparation | `06_Data_manifest/make_data_manifest.sh` | Raw FASTQ/FQ directory | MD5 and file-size manifests |

## 1. RNA-seq: use the historically verified matrix

**Important:** do not use the newer 94,901-row `gene_count_matrix.csv` for the historical 1,217-gene reproduction. The prior audit identified `historical_recovery/final_reference/historical_counts_69971.csv` as the reference matrix, with 69,971 genes and 24 samples. The model was audited under DESeq2 1.42.1. The historical temporal rule remains:

`(40 DPA DEG ∩ 55 DPA DEG) − (0 DPA DEG ∪ 25 DPA DEG)`

with `padj < 0.05` and `|log2FC| > 0.5`.

Prepare an ID mapping file with columns `Network_ID` and `Snigrum_ID` (the previously generated `MSTRG_Snigrum_mapping_1217.tsv` can be used if it covers all genes). The 37-gene WGCNA file must contain `Snigrum_ID` and `MSTRG_ID`.

```bash
Rscript 01_RNAseq/01_reanalyse_historical_DEGs_and_37_expression.R \
  historical_recovery/final_reference/historical_counts_69971.csv \
  Sequencing_transcriptome/candidate37_WGCNA_priority.csv \
  Transcriptome/DEG_result/MSTRG_Snigrum_mapping_1217.tsv \
  Transcriptome/DEG_result/core_candidate_earlyNoDiff_lateBothDEG.txt \
  reviewer_revision_results/RNAseq
```

The script stops if the matrix is not 69,971 × 24 or if the re-extracted temporal set does not exactly match the historical 1,217 IDs. It does not silently replace the old threshold or force the candidate count.

## 2. SUN / OVATE / TRM / OFP family search

The reference list is curated from published tomato/cucumber fruit-shape gene tables and locus resources. There is an identifier discrepancy around the tomato OVATE locus: the classic SGN locus is indexed as `Solyc02g085500`, whereas some review tables list `Solyc02g085510` as OVATE; the latter is also annotated as an OVATE-family protein/OFP1 in SGN. Both identifiers are therefore included as separate query entries. Do not merge them or assume they are identical without checking the actual protein sequences and annotation release.

`reference_gene_queries.tsv` lists representative functionally studied tomato/cucumber loci. Obtain the corresponding protein sequences from SGN / Ensembl Plants / NCBI and place them in a FASTA file. Use FASTA headers in this exact format:

`>Family|Species|ReferenceGeneID|Symbol`

Example:

`>SUN|Solanum_lycopersicum|Solyc10g079240|SlSUN`

Then run:

```bash
bash 02_Fruit_shape_families/01_blast_reference_families.sh \
  Index/Snigrum.pep.fa reference_proteins.fasta reviewer_revision_results/family_blast
```

Review the ranked BLAST hits before treating them as homologs. A BLAST hit is a candidate homolog, not proof of one-to-one orthology. If multiple S. nigrum paralogs/homoeologs are recovered, retain and report them separately. Then pass `fruit_shape_family_hits.tsv` as the optional sixth argument to the RNA-seq R script to extract their expression and DE results.

## 3. Four-accession small variants

The variant audit requires a **single joint VCF** containing SnpEff `ANN` annotations and GT calls for `Big_LK`, `SN_14`, `SN_17`, and `A6n` (or pass sample aliases on the command line). This avoids joining two VCFs solely by position and correctly tracks ALT allele indexes at multiallelic sites.

Annotate the unfiltered four-accession joint VCF, not only the previously filtered BIG-vs-SN-14 fixed-variant VCF:

```bash
java -Xmx20g -jar /path/to/snpEff.jar -v Snigrum \
  BIG_small_solanum_nigrum.merge.vcf.gz > BIG_small_solanum_nigrum.merge.snpeff.vcf
```

Run:

```bash
python3 03_WGS_variants/01_candidate37_four_accession_variant_audit.py \
  BIG_small_solanum_nigrum.merge.snpeff.vcf \
  Sequencing_transcriptome/candidate37_geneIDs.txt \
  reviewer_revision_results/WGS
```

This script reports each accession's GT, ploidy, ALT dosage and genotype class. It does **not** assume SN-17 and 6n must carry the same allele as SN-14; it reports their actual genotypes for interpretation. HIGH/MODERATE counts are based on unique gene/variant sites, not repeated transcript ANN rows.

## 4. Structural variants

The current historical candidate variant table is based on SnpEff-annotated small variants. It is not, by itself, an SV call set. Obtain or call a four-accession SV VCF from the original BAM/long-read data, then run:

```bash
python3 04_SV/01_annotate_candidate37_SVs.py \
  four_accessions.SV.vcf.gz Index/Snigrum.integratedNLR.gtf \
  Sequencing_transcriptome/candidate37_geneIDs.txt \
  reviewer_revision_results/SV --flank 2000
```

The output separates gene-body overlaps from the optional 2-kb flanking regions. This script annotates an existing SV VCF; it does not call structural variants. Select the SV caller according to the actual sequencing technology and BAM type used for these four accessions.

## 5. H1 reference audit

The relevant reference is the H1 haplotype assembly described by Kong et al. (2026), *Cell Reports* 45(3):117037, DOI `10.1016/j.celrep.2026.117037`. The paper states that H1 was used for downstream analyses and describes the hexaploid AABBBB constitution with three subgenomes (A, B1 and B2). Therefore, if the local FASTA/GTF contain `H1Chr...A`, `H1Chr...B1` and `H1Chr...B2`, these homoeologous subgenomes are represented as separate sequences; they should not be described as having been collapsed. The audit script reports the number of H1 contigs and unique GTF gene IDs per subgenome. The paper's key resources table points to `https://github.com/xfcypeng/Genome` for the genome files and GSA project `PRJCA046083` for deposited sequencing data.


```bash
python3 05_Reference_audit/01_audit_H1_reference.py \
  Index/Snigrum.fasta Index/Snigrum.integratedNLR.gtf \
  --vcf BIG_small_solanum_nigrum.merge.vcf.gz \
  --out reviewer_revision_results/H1_reference_audit
```

The Kong et al. (2026) paper states that it used haplotype H1 for downstream analyses and describes the hexaploid A/B1/B2 subgenomes. The H1 chromosome names in the current files should be audited against the FASTA/GTF before finalizing the manuscript wording. The reference audit script checks names and chromosome/subgenome composition; it cannot infer the assembly accession/version if that metadata is absent from the FASTA/GTF headers.

## Important limitations

1. No raw FASTQ, complete reference FASTA/GTF, joint annotated VCF, or SV VCF is bundled here. The scripts are designed to run on the user's Linux workstation where these files reside.
2. The R script requires the exact historical 69,971 × 24 matrix and exact historical 1,217 list. It intentionally stops rather than silently changing the analysis.
3. SUN/OVATE/TRM/OFP homologs must be manually reviewed after sequence similarity search. The family search should not rely only on a single Arabidopsis best-hit annotation.
4. Small variants and structural variants are distinct evidence classes. Do not describe SNP/Indel results as a complete SV analysis.
5. These scripts do not replace biological validation (Sanger sequencing, allele-specific expression, locule counting, or cytology).

## 6. Fruit-trait correlation analysis (when the phenotype file is ready)

The raw fruit measurements can address Reviewer 1 comment 5 and part of Reviewer 2 comment 3. Arrange the data as one row per fruit using `07_Phenotype/phenotype_template.csv` as a column template. Preserve the raw measurements and do not replace individual observations with group means.

```bash
Rscript 07_Phenotype/01_fruit_trait_correlations.R \
  fruit_phenotype_raw.csv reviewer_revision_results/Phenotype_correlations
```

The script reports Pearson and Spearman correlations for all genotypes pooled and for each genotype separately. It also reports plant-level mean correlations when `Plant_ID` is available, to reduce pseudoreplication from multiple fruits sampled from the same plant. Missing values are handled pairwise; no imputation is performed. The seed-number sample size may differ from fruit-size sample sizes, and the output records `N` separately for every pair.

## 7. Optional allele-specific expression (ASE) for the eight final candidates

ASE can be evaluated only at sites that are heterozygous **within the accession** whose RNA-seq reads are being counted. BIG-vs-SN-14 fixed homozygous differences are not, by themselves, ASE sites. This module therefore extracts biallelic SNPs that are heterozygous in BIG or SN-14 and annotated to the eight candidate genes.

Prepare an eight-gene list using the **Snigrum gene IDs**, not Arabidopsis homolog IDs, then run:

```bash
python3 08_ASE/01_extract_heterozygous_candidate_sites.py \
  BIG_small_solanum_nigrum.merge.snpeff.vcf final_eight_candidate_Snigrum_IDs.list \
  reviewer_revision_results/ASE_sites

bash 08_ASE/02_run_gatk_ase_read_counter.sh \
  Index/Snigrum.fasta sample_bam_manifest.tsv \
  reviewer_revision_results/ASE_sites reviewer_revision_results/ASE_counts gatk
```

The BAM manifest must contain the 24 RNA-seq BAMs (or the available subset) with accession labels `BIG` and `SN_14`. ASE counts need additional quality control for mapping bias and homoeolog cross-mapping; they should not be interpreted as definitive allele-specific transcription without considering the H1 polyploid reference and read-mapping bias.
