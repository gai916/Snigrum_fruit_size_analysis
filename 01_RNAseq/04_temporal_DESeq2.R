#!/usr/bin/env Rscript
# 历史时序筛选：rowSums(counts)>20；padj<0.05；|log2FC|>0.5。
# 候选定义：(40DPA ∩ 55DPA) - (0DPA ∪ 25DPA)。
# WGCNA矩阵沿用历史VST处理：vst(dds, blind=TRUE)，行=样本、列=基因。

suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("用法：Rscript 04_temporal_DESeq2.R <gene_count_matrix.csv> <outdir> <datExpr.rds>")
count_file <- args[1]; outdir <- args[2]; datExpr_file <- args[3]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

count_df <- read.csv(count_file, row.names = 1, check.names = FALSE)
count_mat <- as.matrix(count_df)
storage.mode(count_mat) <- "numeric"
rownames(count_mat) <- sub("\\|.*$", "", rownames(count_mat))
if (anyDuplicated(rownames(count_mat))) {
  count_mat <- rowsum(count_mat, group = rownames(count_mat), reorder = FALSE)
}
if (any(!is.finite(count_mat)) || any(count_mat < 0)) stop("count矩阵含NA/Inf/负值")
count_mat <- round(count_mat)
storage.mode(count_mat) <- "integer"

expected <- c(
  paste0("BIG_0DPA_", 1:3), paste0("BIG_25DPA-C", 1:3),
  paste0("BIG_40DPA-C", 1:3), paste0("BIG_55DPA-C", 1:3),
  paste0("SN_14_0DPA_", 1:3), paste0("SN_14_25DPA-C", 1:3),
  paste0("SN_14_40DPA-C", 1:3), paste0("SN_14_55DPA-C", 1:3)
)
if (length(colnames(count_mat)) != 24 || !setequal(colnames(count_mat), expected)) {
  stop("count矩阵必须包含预期的24个RNA-seq样本；请检查样本名和列数")
}
count_mat <- count_mat[, expected, drop = FALSE]
samples <- colnames(count_mat)
cultivar <- ifelse(grepl("^BIG_", samples), "BIG", "SN_14")
stage <- sub(".*_(0|25|40|55)DPA.*", "\\1DPA", samples)
group <- paste(cultivar, stage, sep = "_")
coldata <- data.frame(row.names = samples, group = factor(group))
stopifnot(identical(colnames(count_mat), rownames(coldata)))

dds <- DESeqDataSetFromMatrix(countData = count_mat, colData = coldata, design = ~ group)
dds <- dds[rowSums(counts(dds)) > 20, ]
cat("rowSums(counts)>20后基因数：", nrow(dds), "\n")
if (Sys.getenv("STRICT_REPRODUCIBILITY", "1") == "1" &&
    nrow(dds) != as.integer(Sys.getenv("EXPECTED_WGCNA_GENES", "68277"))) {
  stop("VST/WGCNA基因数与历史值不一致；预期 ", Sys.getenv("EXPECTED_WGCNA_GENES", "68277"),
       "，实际 ", nrow(dds), "。不要继续建网，请先核查count矩阵和基因ID处理。")
}
dds <- DESeq(dds)

stages <- c("0DPA", "25DPA", "40DPA", "55DPA")
deg_genes <- list()
for (s in stages) {
  res <- results(dds, contrast = c("group", paste0("BIG_", s), paste0("SN_14_", s)))
  df <- as.data.frame(res)
  df$GeneID <- sub("\\|.*$", "", rownames(df))
  df <- df[order(df$padj, na.last = TRUE), , drop = FALSE]
  write.csv(df, file.path(outdir, paste0(s, "_BIG_vs_SN14_all_genes.csv")), row.names = FALSE)
  sig <- !is.na(df$padj) & df$padj < 0.05 & abs(df$log2FoldChange) > 0.5
  deg_genes[[s]] <- unique(df$GeneID[sig])
  writeLines(deg_genes[[s]], file.path(outdir, paste0(s, "_DEG_geneIDs.txt")))
  cat(s, "显著差异基因：", length(deg_genes[[s]]), "\n")
}
early <- union(deg_genes[["0DPA"]], deg_genes[["25DPA"]])
late <- intersect(deg_genes[["40DPA"]], deg_genes[["55DPA"]])
temporal <- sort(setdiff(late, early))
writeLines(temporal, file.path(outdir, "core_candidate_earlyNoDiff_lateBothDEG.txt"))
cat("时序候选基因数：", length(temporal), "\n")
if (Sys.getenv("STRICT_REPRODUCIBILITY", "1") == "1" &&
    length(temporal) != as.integer(Sys.getenv("EXPECTED_TEMPORAL_GENES", "1217"))) {
  stop("时序候选数与历史1217不一致；实际为 ", length(temporal),
       "。请检查DESeq2输入、过滤阈值、对比方向和样本顺序。")
}

# 与历史solanum_transcriptome_analysis.R一致：blind=TRUE。
v <- vst(dds, blind = TRUE)
expr <- t(assay(v))
colnames(expr) <- sub("\\|.*$", "", colnames(expr))
if (anyDuplicated(colnames(expr))) stop("VST矩阵去除gene_name后出现重复GeneID")
if (nrow(expr) != 24) stop("VST矩阵方向错误：应为24行样本")
saveRDS(expr, datExpr_file)
writeLines(c(
  paste("Count matrix:", count_file),
  paste("Filtered genes (rowSums > 20):", ncol(expr)),
  paste("Temporal candidates:", length(temporal)),
  "DEG threshold: padj < 0.05 and abs(log2FC) > 0.5",
  "Temporal definition: (40DPA intersect 55DPA) minus (0DPA union 25DPA)",
  "WGCNA expression: DESeq2 vst(dds, blind=TRUE), transposed to samples x genes"
), file.path(outdir, "temporal_DESeq2_summary.txt"))
cat("WGCNA输入矩阵：", nrow(expr), "样本 ×", ncol(expr), "基因\n")
