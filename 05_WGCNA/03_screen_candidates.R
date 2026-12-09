#!/usr/bin/env Rscript
# 历史筛选：515 -> 494 -> 163 -> 37。
# 96次模块-性状检验统一BH；37基因阈值 |MM|>=0.80 且 GSmax>=0.60。
suppressPackageStartupMessages(library(WGCNA))
options(stringsAsFactors = FALSE)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 7) stop("用法：03_screen_candidates.R <candidate_515.list> <datExpr.rds> <moduleColors.rds> <traits.csv> <mapping.tsv> <outdir> <expected37.list>")
candidate_file <- args[1]; expr_file <- args[2]; colors_file <- args[3]
trait_file <- args[4]; mapping_file <- args[5]; outdir <- args[6]; expected37_file <- args[7]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
strict <- Sys.getenv("STRICT_REPRODUCIBILITY", "1") == "1"

read_ids <- function(file) {
  x <- readLines(file, warn = FALSE, encoding = "UTF-8")
  x <- trimws(sub("\\t.*$", "", x))
  x <- sub("\\.[0-9]+$", "", x)
  sort(unique(x[nzchar(x) & !grepl("^#", x)]))
}
candidate515 <- read_ids(candidate_file)
expected37 <- read_ids(expected37_file)
datExpr <- as.matrix(readRDS(expr_file)); storage.mode(datExpr) <- "double"
if (is.null(rownames(datExpr)) || is.null(colnames(datExpr))) stop("datExpr缺少样本名或基因名")
if (any(!is.finite(datExpr))) stop("datExpr含NA/NaN/Inf")
moduleColors <- readRDS(colors_file)
if (length(moduleColors) != ncol(datExpr)) stop("moduleColors长度与datExpr基因数不一致")
if (!is.null(names(moduleColors))) {
  if (!setequal(names(moduleColors), colnames(datExpr))) stop("moduleColors名称与datExpr列名不完全一致")
  moduleColors <- moduleColors[colnames(datExpr)]
}
moduleColors <- as.character(moduleColors); names(moduleColors) <- colnames(datExpr)

traits_raw <- read.csv(trait_file, check.names = FALSE, stringsAsFactors = FALSE)
trait_names <- c("Fruit_Length", "Fruit_Width", "Fruit_Weight")
if (!all(c("Sample", trait_names) %in% names(traits_raw))) stop("性状表缺少必需列")
if (anyDuplicated(traits_raw$Sample)) stop("性状表Sample重复")
trait_idx <- match(rownames(datExpr), traits_raw$Sample)
if (anyNA(trait_idx)) stop("性状表缺少datExpr样本：", paste(rownames(datExpr)[is.na(trait_idx)], collapse = ", "))
traits <- traits_raw[trait_idx, trait_names, drop = FALSE]
for (nm in trait_names) traits[[nm]] <- as.numeric(traits[[nm]])
if (any(!is.finite(as.matrix(traits)))) stop("果实性状表存在缺失/非数值")
rownames(traits) <- rownames(datExpr)

# 模块特征向量与全部模块×性状检验；BH一次性校正全部P值。
MEs <- WGCNA::orderMEs(WGCNA::moduleEigengenes(datExpr, colors = moduleColors)$eigengenes)
moduleTraitCor <- WGCNA::cor(MEs, traits, use = "p", method = "pearson")
moduleTraitP <- WGCNA::corPvalueStudent(moduleTraitCor, nSamples = nrow(datExpr))
moduleTraitFDR <- matrix(p.adjust(as.vector(moduleTraitP), method = "BH"),
                         nrow = nrow(moduleTraitP), ncol = ncol(moduleTraitP),
                         dimnames = dimnames(moduleTraitP))
write.csv(moduleTraitCor, file.path(outdir, "Module_Trait_Correlation_recalculated.csv"))
write.csv(moduleTraitP, file.path(outdir, "Module_Trait_Pvalue_recalculated.csv"))
write.csv(moduleTraitFDR, file.path(outdir, "Module_Trait_FDR_recalculated.csv"))
module_trait_table <- expand.grid(Module = rownames(moduleTraitCor), Trait = colnames(moduleTraitCor), stringsAsFactors = FALSE)
module_trait_table$Correlation <- as.vector(moduleTraitCor)
module_trait_table$P_value <- as.vector(moduleTraitP)
module_trait_table$FDR <- as.vector(moduleTraitFDR)
write.table(module_trait_table, file.path(outdir, "module_trait_all_tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
sig_modules <- sub("^ME", "", rownames(moduleTraitFDR)[rowSums(moduleTraitFDR < 0.05, na.rm = TRUE) > 0])

# 构建MSTRG/网络ID -> Snigrum ID映射；直接Snigrum列名自动补自映射。
map <- read.delim(mapping_file, check.names = FALSE, stringsAsFactors = FALSE)
if (!all(c("Network_ID", "Snigrum_ID") %in% names(map))) stop("mapping.tsv必须包含Network_ID和Snigrum_ID列")
map <- map[, c("Network_ID", "Snigrum_ID")]
map$Network_ID <- trimws(map$Network_ID)
map$Snigrum_ID <- sub("\\.[0-9]+$", "", trimws(map$Snigrum_ID))
identity <- colnames(datExpr)[grepl("^Snigrum_", colnames(datExpr))]
map <- unique(rbind(map, data.frame(Network_ID = identity, Snigrum_ID = identity)))
map <- map[nzchar(map$Network_ID) & nzchar(map$Snigrum_ID) &
             map$Network_ID %in% colnames(datExpr) & map$Snigrum_ID %in% candidate515, , drop = FALSE]

# 复现旧版match()行为：若同一Snigrum_ID对应多个网络ID，按Network_ID排序后取首个，另存审计表。
network_multi <- unique(map$Network_ID[duplicated(map$Network_ID)])
if (length(network_multi)) stop("一个Network_ID对应多个Snigrum_ID，映射关系不唯一：", paste(network_multi, collapse = ", "))
map <- map[order(map$Snigrum_ID, map$Network_ID), , drop = FALSE]
ambiguous_ids <- unique(map$Snigrum_ID[duplicated(map$Snigrum_ID)])
if (length(ambiguous_ids)) {
  write.table(map[map$Snigrum_ID %in% ambiguous_ids, ], file.path(outdir, "multiple_network_ID_same_Snigrum_audit.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  map <- map[!duplicated(map$Snigrum_ID), , drop = FALSE]
}

mapped_ids <- map$Snigrum_ID
unmapped_ids <- setdiff(candidate515, mapped_ids)
write.table(map, file.path(outdir, "candidate_network_mapping.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(unmapped_ids, file.path(outdir, "candidate_unmapped_geneIDs.txt"))
if (nrow(map) == 0) stop("515候选基因没有映射到WGCNA表达矩阵")

idx <- match(map$Network_ID, colnames(datExpr))
map$Module <- moduleColors[idx]
map$In_Significant_Module <- map$Module %in% sig_modules
candidate163 <- map[map$In_Significant_Module, , drop = FALSE]

GS_all <- WGCNA::cor(datExpr, traits, use = "p", method = "pearson")
MM_all <- WGCNA::cor(datExpr, MEs, use = "p", method = "pearson")
if (nrow(candidate163) == 0) stop("显著模块中没有整合候选基因")
candidate163$MM <- NA_real_
candidate163$GS_Length <- GS_all[candidate163$Network_ID, "Fruit_Length"]
candidate163$GS_Width <- GS_all[candidate163$Network_ID, "Fruit_Width"]
candidate163$GS_Weight <- GS_all[candidate163$Network_ID, "Fruit_Weight"]
for (i in seq_len(nrow(candidate163))) {
  me_name <- paste0("ME", candidate163$Module[i])
  if (!me_name %in% colnames(MM_all)) stop("找不到所属模块ME：", me_name)
  candidate163$MM[i] <- MM_all[candidate163$Network_ID[i], me_name]
}
candidate163$GSmax <- pmax(abs(candidate163$GS_Length), abs(candidate163$GS_Width), abs(candidate163$GS_Weight))
candidate163$absMM <- abs(candidate163$MM)
candidate163$WGCNA_score <- candidate163$absMM * candidate163$GSmax
candidate163$MSTRG_ID <- candidate163$Network_ID
candidate163$module <- candidate163$Module
candidate163 <- candidate163[order(-candidate163$WGCNA_score), , drop = FALSE]
write.csv(candidate163, file.path(outdir, "candidate163_score.csv"), row.names = FALSE)
write.table(candidate163, file.path(outdir, "candidate_163_trait_associated_modules.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

candidate37 <- candidate163[!is.na(candidate163$absMM) & !is.na(candidate163$GSmax) &
                               candidate163$absMM >= as.numeric(Sys.getenv("WGCNA_MM_CUT", "0.80")) &
                               candidate163$GSmax >= as.numeric(Sys.getenv("WGCNA_GS_CUT", "0.60")), , drop = FALSE]
candidate37 <- candidate37[order(-candidate37$WGCNA_score), , drop = FALSE]
write.csv(candidate37, file.path(outdir, "candidate_high_priority_MM_GS.csv"), row.names = FALSE)
write.csv(candidate37, file.path(outdir, "candidate37_WGCNA_MM_GS.csv"), row.names = FALSE)
write.csv(candidate37, file.path(outdir, "candidate37_WGCNA_priority.csv"), row.names = FALSE)
writeLines(candidate37$Snigrum_ID, file.path(outdir, "candidate_high_priority_geneIDs.txt"))

observed <- c(initial = length(candidate515), mapped = nrow(map),
              significant_modules = length(sig_modules), candidates_163 = nrow(candidate163),
              candidates_37 = nrow(candidate37))
summary <- c(
  paste("515 initial candidates:", observed["initial"]),
  paste("Mapped to WGCNA:", observed["mapped"]),
  paste("Unmapped:", length(unmapped_ids)),
  paste("Modules tested:", nrow(moduleTraitCor)),
  paste("Module-trait tests:", length(moduleTraitP)),
  paste("Significant modules (BH FDR<0.05):", observed["significant_modules"]),
  paste("Candidates in significant modules:", observed["candidates_163"]),
  paste("Candidates passing |MM| and GSmax thresholds:", observed["candidates_37"]),
  paste("MM cutoff:", Sys.getenv("WGCNA_MM_CUT", "0.80")),
  paste("GSmax cutoff:", Sys.getenv("WGCNA_GS_CUT", "0.60"))
)
writeLines(summary, file.path(outdir, "candidate_screen_summary.txt"))
cat(paste(summary, collapse = "\n"), "\n")

if (strict) {
  checks <- c(
    nrow(moduleTraitCor) == as.integer(Sys.getenv("EXPECTED_WGCNA_MODULES", "32")),
    length(moduleTraitP) == as.integer(Sys.getenv("EXPECTED_WGCNA_MODULES", "32")) * 3L,
    length(candidate515) == as.integer(Sys.getenv("EXPECTED_INITIAL_CANDIDATES", "515")),
    nrow(map) == as.integer(Sys.getenv("EXPECTED_MAPPED_GENES", "494")),
    length(sig_modules) == as.integer(Sys.getenv("EXPECTED_SIGNIFICANT_MODULES", "13")),
    nrow(candidate163) == as.integer(Sys.getenv("EXPECTED_TRAIT_CANDIDATES", "163")),
    nrow(candidate37) == as.integer(Sys.getenv("EXPECTED_HIGH_PRIORITY_GENES", "37")),
    setequal(candidate37$Snigrum_ID, expected37)
  )
  if (!all(checks)) {
    missing37 <- setdiff(expected37, candidate37$Snigrum_ID)
    extra37 <- setdiff(candidate37$Snigrum_ID, expected37)
    stop("历史筛选结果核验失败。实际节点：", paste(observed, collapse = " -> "),
         "；缺失历史37基因：", paste(missing37, collapse = ", "),
         "；额外基因：", paste(extra37, collapse = ", "))
  }
  cat("\n严格复现核验通过：37个GeneID与历史名单完全一致。\n")
}
