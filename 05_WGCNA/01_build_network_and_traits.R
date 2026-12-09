#!/usr/bin/env Rscript
# 历史WGCNA建网参数：全基因VST、signed网络、power=30、单Block。
suppressPackageStartupMessages(library(WGCNA))
options(stringsAsFactors = FALSE)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 8) stop("用法：01_build_network_and_traits.R <datExpr.rds> <traits.csv> <outdir> <power> <maxBlockSize> <minModuleSize> <mergeCutHeight> <threads>")
expr_file <- args[1]; trait_file <- args[2]; outdir <- args[3]
power <- as.numeric(args[4]); max_block <- as.integer(args[5])
min_module <- as.integer(args[6]); merge_cut <- as.numeric(args[7]); n_threads <- as.integer(args[8])
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
if (file.exists(file.path(outdir, "WGCNA_allgenes_oneblock_net.rds")) && Sys.getenv("FORCE_REBUILD", "0") != "1") {
  stop("WGCNA网络对象已存在；如需按当前输入重新建网，设置FORCE_REBUILD=1")
}
if (n_threads > 0) WGCNA::enableWGCNAThreads(nThreads = n_threads)
datExpr <- as.matrix(readRDS(expr_file))
storage.mode(datExpr) <- "double"
if (is.null(rownames(datExpr)) || is.null(colnames(datExpr))) stop("datExpr必须包含样本名和基因名")
if (any(!is.finite(datExpr))) stop("datExpr含NA/NaN/Inf")
if (nrow(datExpr) != 24) stop("datExpr必须为24个样本×基因；当前样本数：", nrow(datExpr))
if (ncol(datExpr) > max_block) stop("基因数超过maxBlockSize，无法按历史设置保证单Block")
if (Sys.getenv("STRICT_REPRODUCIBILITY", "1") == "1" && ncol(datExpr) != as.integer(Sys.getenv("EXPECTED_WGCNA_GENES", "68277"))) {
  stop("WGCNA表达矩阵基因数与历史68277不一致：", ncol(datExpr))
}

traits_raw <- read.csv(trait_file, check.names = FALSE, stringsAsFactors = FALSE)
trait_names <- c("Fruit_Length", "Fruit_Width", "Fruit_Weight")
if (!all(c("Sample", trait_names) %in% names(traits_raw))) stop("性状表必须含Sample、Fruit_Length、Fruit_Width、Fruit_Weight")
if (anyDuplicated(traits_raw$Sample)) stop("性状表Sample重复")
idx <- match(rownames(datExpr), traits_raw$Sample)
if (anyNA(idx)) stop("性状表缺少样本：", paste(rownames(datExpr)[is.na(idx)], collapse = ", "))
datTraits <- traits_raw[idx, trait_names, drop = FALSE]
for (nm in trait_names) datTraits[[nm]] <- as.numeric(datTraits[[nm]])
if (any(!is.finite(as.matrix(datTraits)))) stop("果实性状表含缺失/非数值")
rownames(datTraits) <- rownames(datExpr)
saveRDS(datExpr, file.path(outdir, "datExpr_allgenes.rds"))
saveRDS(datTraits, file.path(outdir, "datTraits.rds"))

net <- WGCNA::blockwiseModules(
  datExpr, power = power, networkType = "signed", TOMType = "signed",
  maxBlockSize = max_block, minModuleSize = min_module,
  mergeCutHeight = merge_cut, numericLabels = TRUE,
  pamRespectsDendro = FALSE, saveTOMs = TRUE,
  saveTOMFileBase = file.path(outdir, "WGCNA_oneblock_TOM"),
  nThreads = n_threads, verbose = 3
)
if (length(net$blockGenes) != 1L || length(net$dendrograms) != 1L) {
  stop("本次WGCNA沒有形成單Block；實際Block數：", length(net$blockGenes))
}
moduleColors <- WGCNA::labels2colors(net$colors)
names(moduleColors) <- colnames(datExpr)
MEs <- WGCNA::orderMEs(WGCNA::moduleEigengenes(datExpr, colors = moduleColors)$eigengenes)

moduleTraitCor <- WGCNA::cor(MEs, datTraits, use = "p", method = "pearson")
moduleTraitPvalue <- WGCNA::corPvalueStudent(moduleTraitCor, nSamples = nrow(datExpr))
moduleTraitFDR <- matrix(p.adjust(as.vector(moduleTraitPvalue), method = "BH"),
                         nrow = nrow(moduleTraitPvalue), ncol = ncol(moduleTraitPvalue),
                         dimnames = dimnames(moduleTraitPvalue))

saveRDS(net, file.path(outdir, "WGCNA_allgenes_oneblock_net.rds"))
saveRDS(moduleColors, file.path(outdir, "WGCNA_allgenes_oneblock_moduleColors.rds"))
saveRDS(MEs, file.path(outdir, "WGCNA_allgenes_oneblock_MEs.rds"))
write.csv(moduleTraitCor, file.path(outdir, "Module_Trait_Correlation.csv"))
write.csv(moduleTraitPvalue, file.path(outdir, "Module_Trait_Pvalue.csv"))
write.csv(moduleTraitFDR, file.path(outdir, "Module_Trait_FDR.csv"))
write.csv(data.frame(Network_ID = colnames(datExpr), Module = moduleColors),
          file.path(outdir, "WGCNA_oneblock_gene_module.csv"), row.names = FALSE)

n_modules <- nrow(MEs)
n_tests <- length(moduleTraitPvalue)
sig_modules <- sum(rowSums(moduleTraitFDR < 0.05, na.rm = TRUE) > 0)
summary <- c(
  paste("Samples:", nrow(datExpr)), paste("Genes:", ncol(datExpr)),
  paste("Soft-threshold power:", power), paste("maxBlockSize:", max_block),
  paste("minModuleSize:", min_module), paste("mergeCutHeight:", merge_cut),
  "Network type: signed", "TOM type: signed", "Blocks: 1",
  paste("Modules tested (grey excluded):", n_modules),
  paste("Module-trait tests:", n_tests),
  paste("Modules significant in >=1 trait (BH FDR<0.05):", sig_modules)
)
writeLines(summary, file.path(outdir, "WGCNA_network_summary.txt"))
cat(paste(summary, collapse = "\n"), "\n")
if (Sys.getenv("STRICT_REPRODUCIBILITY", "1") == "1") {
  expected_modules <- as.integer(Sys.getenv("EXPECTED_WGCNA_MODULES", "32"))
  if (n_modules != expected_modules) stop("模块数与历史结果不一致：预期", expected_modules, "，实际", n_modules)
  if (n_tests != expected_modules * 3L) stop("模块-性状检验数不是模块数×3")
}
