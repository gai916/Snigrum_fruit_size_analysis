# 龙葵WGS + RNA-seq五模块全流程（历史37基因复现版）

## 1. 目标与历史筛选链

本版本从RNA-seq FASTQ与WGS输入VCF/FASTQ开始，按已核查的历史分析方法执行：

```text
RNA-seq 24样本FASTQ
  fastp → HISAT2 → StringTie → prepDE → DESeq2
  rowSums(counts)>20；padj<0.05；|log2FC|>0.5
  (40DPA ∩ 55DPA) - (0DPA ∪ 25DPA) → 1217

WGS四材料VCF（或四份WGS FASTQ重新联合分型）
  SnpEff HIGH/MODERATE注释
  只比较BIG与SN-14的0/0、1/1相反纯合；跳过多ALT位点
  ANN第5项取GeneID → 历史变异关联基因集（预期56497）

WGS基因集 ∩ 1217时序候选 → 517
  明确排除历史两个NLR：
  Snigrum_NLR_00G000850
  Snigrum_NLR_00G015550
  → 515

全基因VST表达矩阵（DESeq2 vst blind=TRUE）→ 68277基因
  signed one-block WGCNA，power=30，minModuleSize=30，mergeCutHeight=0.25
  32个模块 × 3性状 = 96次Pearson检验；全部P值统一BH
  FDR<0.05 → 13个显著模块

515 → WGCNA映射494 → 显著模块内163
  |MM|≥0.80 且 GSmax≥0.60 → 37
  最终37个ID必须与历史37基因名单完全一致
```

**两个NLR的处理是显式历史名单排除，不再依赖GTF是否存在转录本记录。** 517个原始交集会完整保存，515个正式候选另行输出。该设置用于复现既有分析，不代表这两个基因没有生物学功能。

## 2. 运行前需要准备的原始输入

默认项目目录：`/mnt/data/gaiyilei/work/callVariant/`

- RNA-seq：`Transcriptome/` 下24个样本的双端FASTQ，文件名为`样本名_1.fq.gz`和`样本名_2.fq.gz`
- WGS：优先使用`BIG_small_solanum_nigrum.merge.vcf.gz`；若没有该VCF，可设置`WGS_MODE=fastq`，使用四个材料的FASTQ重新比对和联合分型
- WGS参考基因组：`Snigrum.fasta`
- HISAT2索引：`Index/naive_index.*.ht2`或`*.ht2l`
- 注释GTF：`Index/Snigrum.integratedNLR.gtf`
- 与GTF匹配的参考基因组FASTA：默认使用`Index/Snigrum.fasta`；若实际文件在其他位置，请在`config.sh`中设置`GTF_GENOME_FA`
- 功能注释：`Sequencing_transcriptome/Snigrum.GO.IPR.Ara.xls`
- 真实果实性状：`Transcriptome/fruit_traits.csv`，必须包含24行及`Sample`、`Fruit_Length`、`Fruit_Width`、`Fruit_Weight`四列
- SnpEff：jar、config及`Snigrum`数据库

若路径不同，先修改`config.sh`。默认`FASTP`和`RSCRIPT`路径沿用此前服务器环境；若本机安装位置不同，请覆盖`FASTP`、`RSCRIPT`和`ISA_L_LIB`。不要用模板中的示例值代替真实果实性状。

## 3. WGS输入模式

`config.sh`中的`WGS_MODE`默认是`auto`：

- 若`WGS_VCF_INPUT`存在，优先使用该四样本合并VCF；这最适合复现历史WGS基因集。
- 若不存在，则从四份WGS FASTQ开始，执行fastp、BWA、MarkDuplicates和bcftools联合分型。
- 如需强制从FASTQ开始，设置`WGS_MODE=fastq`。
- 如需指定其他历史VCF，设置`WGS_VCF_INPUT=/完整路径/xxx.vcf.gz`并设置`WGS_MODE=vcf`。

历史变异关联基因筛选只比较BIG与SN-14。SN-17和A6n仍保留在四样本VCF中，但不参与该历史筛选条件；这与另一个“四材料严格固定差异/CDS筛选”分支不同，不能混用。

## 4. 运行

```bash
cd /path/to/Snigrum_5module_pipeline
chmod +x run_all.sh
bash run_all.sh
```

强制重建中间结果（不会删除原始FASTQ、参考基因组或输入VCF）：

```bash
FORCE_REBUILD=1 bash run_all.sh
```

若只想单独运行某个模块，可设置：

```bash
RUN_RNASEQ=0 RUN_WGS=0 RUN_SNPEFF=0 RUN_INTEGRATION=0 bash run_all.sh
```

单独跳过上游模块前，必须确保`OUT_DIR`中已有该模块的完整输出。

## 5. 严格复现检查

默认`STRICT_REPRODUCIBILITY=1`。流程不会为了得到历史数字而补基因或截断名单；每个节点都会按实际结果检查：

- RNA时序候选：1217
- WGS变异关联基因：56497
- 原始交集：517
- 历史排除两个NLR后：515
- WGCNA输入基因：68277
- WGCNA模块：32；模块-性状检验：96
- WGCNA映射：494；显著模块：13；模块内候选：163
- 双阈值候选：37，且GeneID集合必须与`05_WGCNA/expected_candidate37_geneIDs.txt`完全一致

任何节点不一致都会停止，并输出实际数量或ID差异。不要手工修改名单以通过检查。若需要先查看非严格运行的真实结果，可设置`STRICT_REPRODUCIBILITY=0`，但此时不能称为历史37基因复现。

## 6. 关键结果文件

- `01_RNAseq/DEG_result/core_candidate_earlyNoDiff_lateBothDEG.txt`
- `01_RNAseq/DEG_result/datExpr_allgenes.rds`
- `02_WGS/joint_call/four_samples.joint.raw.vcf.gz`
- `03_SnpEff/genome_sequencing_all_region.txt`
- `04_Integration/intersection_genes.list`（517）
- `04_Integration/candidate_515.list`（515）
- `04_Integration/excluded_2_NLR.tsv`
- `04_Integration/table_final_intersection.tsv`
- `05_WGCNA/WGCNA_network_summary.txt`
- `05_WGCNA/candidate_screen/candidate_network_mapping.tsv`（494）
- `05_WGCNA/candidate_screen/candidate_unmapped_geneIDs.txt`（21）
- `05_WGCNA/candidate_screen/candidate_163_trait_associated_modules.tsv`（163）
- `05_WGCNA/candidate_screen/candidate163_score.csv`
- `05_WGCNA/candidate_screen/candidate37_WGCNA_MM_GS.csv`
- `05_WGCNA/candidate_screen/candidate_high_priority_geneIDs.txt`（最终37）
- `run_manifest.txt`及`logs/`中的各模块日志

## 7. 方法边界

本包已按历史代码与已提供核查记录统一规则，但当前交付环境没有用户服务器上的原始FASTQ、VCF、参考文件、性状数据和实际运行环境，因此这里可以完成代码静态检查和合成数据测试，不能声称已经在真实测序数据上重新跑出37个基因。真实运行时，严格模式会逐节点核对数量和最终37个GeneID；若上游工具版本、VCF来源、GTF版本或表达矩阵与历史运行不同，程序会停止并报告差异。
