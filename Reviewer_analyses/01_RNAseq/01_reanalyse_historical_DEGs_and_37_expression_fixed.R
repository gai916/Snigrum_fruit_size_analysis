#!/usr/bin/env Rscript

# ============================================================
# 龙葵果实大小项目：历史 RNA-seq 复现及 37 个候选基因表达分析
#
# 固定分析逻辑：
# 1. 使用历史 69,971 x 24 raw-count 矩阵（行名为 Snigrum_ID）。
# 2. DESeq2 design = ~ group；逐时期比较 BIG vs SN-14。
# 3. DEG：padj < 0.05 且 abs(log2FoldChange) > 0.5。
#    results() 的独立过滤参数显式采用历史默认 alpha = 0.1。
# 4. 历史 1,217 候选定义：
#    (40DPA DEG intersect 55DPA DEG) -
#    (0DPA DEG union 25DPA DEG)。
# 5. 37 个候选基因的表达量一律用 Snigrum_ID 从 Count 矩阵提取；
#    MSTRG_ID 只用于 WGCNA 映射核验和结果标注。
#
# 默认从项目根目录运行：
# Rscript Snigrum_5module_pipeline/Snigrum_reviewer_code_20261125/01_RNAseq/01_reanalyse_historical_DEGs_and_37_expression_fixed.R
#
# 也支持传入 5 个必需参数和 1 个可选参数：
# Rscript <script.R> <count.csv> <candidate37.csv> <mapping.tsv>
#   <historical_1217.list> <outdir> [fruit_shape_family_hits.tsv]
#
# 可通过 PROJECT_ROOT 环境变量指定项目根目录。
# ============================================================

options(stringsAsFactors = FALSE, scipen = 999)

suppressPackageStartupMessages({
  if (!requireNamespace("DESeq2", quietly = TRUE)) {
    stop("缺少 DESeq2。请在已安装 DESeq2 1.42.1 的 bioinfo 环境中运行。")
  }
  library(DESeq2)
})

# ---------- 0. 定位项目根目录 ----------
find_project_root <- function() {
  starts <- character(0)

  wd <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  starts <- c(starts, wd)

  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg) > 0) {
    script_path <- sub("^--file=", "", file_arg[1])
    script_dir <- dirname(normalizePath(script_path, winslash = "/", mustWork = TRUE))
    starts <- c(starts, script_dir)
  }

  env_root <- Sys.getenv("PROJECT_ROOT", unset = "")
  if (nzchar(env_root)) {
    starts <- c(starts, normalizePath(env_root, winslash = "/", mustWork = TRUE))
  }

  for (start in unique(starts)) {
    current <- start
    repeat {
      if (dir.exists(file.path(current, "Transcriptome")) &&
          dir.exists(file.path(current, "Sequencing_transcriptome"))) {
        return(normalizePath(current, winslash = "/", mustWork = TRUE))
      }
      parent <- dirname(current)
      if (identical(parent, current)) break
      current <- parent
    }
  }

  stop(
    "无法自动定位项目根目录。请从项目根目录运行，或设置 PROJECT_ROOT 环境变量。"
  )
}

project_root <- find_project_root()

# ---------- 1. 输入文件和输出目录 ----------
args <- commandArgs(trailingOnly = TRUE)

if (length(args) == 0) {
  count_file <- file.path(
    project_root,
    "Transcriptome/historical_recovery/final_reference/historical_counts_69971.csv"
  )
  candidate37_file <- file.path(
    project_root,
    "Sequencing_transcriptome/candidate37_WGCNA_priority.csv"
  )
  mapping_file <- file.path(
    project_root,
    "Transcriptome/DEG_result/MSTRG_Snigrum_mapping_1217.tsv"
  )
  historical1217_file <- file.path(
    project_root,
    "Transcriptome/DEG_result/core_candidate_earlyNoDiff_lateBothDEG.txt"
  )
  outdir <- file.path(
    project_root,
    "Snigrum_5module_pipeline/Snigrum_reviewer_code_20261125/",
    "reviewer_revision_results/RNAseq_historical_37genes"
  )
  family_file <- NA_character_
} else if (length(args) %in% c(5, 6)) {
  resolve_arg_path <- function(x) {
    if (grepl("^(/|~)", x)) {
      path.expand(x)
    } else {
      file.path(project_root, x)
    }
  }

  count_file <- resolve_arg_path(args[1])
  candidate37_file <- resolve_arg_path(args[2])
  mapping_file <- resolve_arg_path(args[3])
  historical1217_file <- resolve_arg_path(args[4])
  outdir <- resolve_arg_path(args[5])
  family_file <- if (length(args) == 6) resolve_arg_path(args[6]) else NA_character_
} else {
  stop(
    paste(
      "参数数量错误。",
      "不提供参数时使用项目内默认路径；",
      "或提供 5 个必需参数及 1 个可选 family-hit 文件。"
    )
  )
}

required_files <- c(
  count_file,
  candidate37_file,
  mapping_file,
  historical1217_file
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0) {
  stop(
    "以下输入文件不存在：\n",
    paste(missing_files, collapse = "\n")
  )
}
if (!is.na(family_file) && !file.exists(family_file)) {
  stop("指定的果实大小基因家族文件不存在：", family_file)
}

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
outdir <- normalizePath(outdir, winslash = "/", mustWork = TRUE)

expected_n_genes <- 69971L
expected_n_samples <- 24L
expected_n_temporal <- 1217L
stages <- c("0DPA", "25DPA", "40DPA", "55DPA")

cat("========== 项目与输入文件 ==========\n")
cat("项目根目录：", project_root, "\n")
cat("Count矩阵：", count_file, "\n")
cat("37基因文件：", candidate37_file, "\n")
cat("ID映射文件：", mapping_file, "\n")
cat("历史1217文件：", historical1217_file, "\n")
cat("结果目录：", outdir, "\n\n")

# ---------- 2. 读取并严格检查历史 Count 矩阵 ----------
count_df <- read.csv(
  count_file,
  row.names = 1,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (nrow(count_df) != expected_n_genes) {
  stop(
    "历史 Count 矩阵基因数错误：期望 ",
    expected_n_genes, "，实际 ", nrow(count_df),
    "。不要用新版 94,901 行矩阵替代。"
  )
}
if (ncol(count_df) != expected_n_samples) {
  stop(
    "历史 Count 矩阵样本数错误：期望 ",
    expected_n_samples, "，实际 ", ncol(count_df)
  )
}
if (!all(vapply(count_df, is.numeric, logical(1)))) {
  bad_cols <- names(count_df)[!vapply(count_df, is.numeric, logical(1))]
  stop("Count矩阵存在非数值样本列：", paste(bad_cols, collapse = ", "))
}

count_mat <- as.matrix(count_df)
storage.mode(count_mat) <- "double"

if (any(!is.finite(count_mat)) || any(count_mat < 0)) {
  stop("Count矩阵含有 NA、Inf 或负数。")
}
if (any(abs(count_mat - round(count_mat)) > 1e-8)) {
  stop("历史 raw Count 矩阵存在非整数值；脚本不会自动取整。")
}
if (anyDuplicated(rownames(count_mat))) {
  stop("Count矩阵存在重复行名。")
}
if (anyDuplicated(colnames(count_mat))) {
  stop("Count矩阵存在重复样本名。")
}
if (any(!grepl("^Snigrum_", rownames(count_mat)))) {
  stop("历史 Count 矩阵行名并非全部为 Snigrum_ID，请检查输入矩阵。")
}

storage.mode(count_mat) <- "integer"

cat("========== Count矩阵核验 ==========\n")
cat("基因数：", nrow(count_mat), "\n")
cat("样本数：", ncol(count_mat), "\n")
cat("GeneID类型：Snigrum_ID\n")
cat("非整数Count：0\n\n")

# ---------- 3. 样本分组：按样本名识别，不依赖列顺序 ----------
samples <- colnames(count_mat)

get_group <- function(s) {
  if (grepl("^BIG_0DPA", s)) return("BIG_0DPA")
  if (grepl("^BIG_25DPA", s)) return("BIG_25DPA")
  if (grepl("^BIG_40DPA", s)) return("BIG_40DPA")
  if (grepl("^BIG_55DPA", s)) return("BIG_55DPA")
  if (grepl("^SN_14_0DPA", s)) return("SN_14_0DPA")
  if (grepl("^SN_14_25DPA", s)) return("SN_14_25DPA")
  if (grepl("^SN_14_40DPA", s)) return("SN_14_40DPA")
  if (grepl("^SN_14_55DPA", s)) return("SN_14_55DPA")
  NA_character_
}

groups <- vapply(samples, get_group, character(1))
if (anyNA(groups)) {
  stop(
    "无法识别以下样本名：",
    paste(samples[is.na(groups)], collapse = ", ")
  )
}

levels_expected <- c(
  "BIG_0DPA", "BIG_25DPA", "BIG_40DPA", "BIG_55DPA",
  "SN_14_0DPA", "SN_14_25DPA", "SN_14_40DPA", "SN_14_55DPA"
)

coldata <- data.frame(
  row.names = samples,
  group = factor(groups, levels = levels_expected)
)

group_n <- table(coldata$group)
if (length(group_n) != 8L || any(group_n != 3L)) {
  print(group_n)
  stop("样本分组错误：八个基因型×时期组合必须各有3个生物学重复。")
}

write.table(
  data.frame(Sample = rownames(coldata), Group = as.character(coldata$group)),
  file.path(outdir, "sample_group_information.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

cat("========== 样本分组核验 ==========\n")
print(group_n)
cat("\n")

# ---------- 4. 读取 MSTRG_ID -> Snigrum_ID 映射 ----------
map_raw <- read.delim(
  mapping_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (!all(c("MSTRG_ID", "Snigrum_ID") %in% names(map_raw))) {
  stop("映射文件必须包含 MSTRG_ID 和 Snigrum_ID 两列。")
}

id_map <- data.frame(
  MSTRG_ID = trimws(as.character(map_raw$MSTRG_ID)),
  Snigrum_ID = sub(
    "\\.[0-9]+$", "",
    trimws(as.character(map_raw$Snigrum_ID))
  ),
  stringsAsFactors = FALSE
)

id_map <- id_map[
  !is.na(id_map$MSTRG_ID) &
    !is.na(id_map$Snigrum_ID) &
    nzchar(id_map$MSTRG_ID) &
    nzchar(id_map$Snigrum_ID),
  ,
  drop = FALSE
]
id_map <- unique(id_map)

if (anyDuplicated(id_map$MSTRG_ID)) {
  stop("映射文件中一个 MSTRG_ID 对应多个 Snigrum_ID。")
}
if (anyDuplicated(id_map$Snigrum_ID)) {
  stop("映射文件中一个 Snigrum_ID 对应多个 MSTRG_ID。")
}

map_in_count <- id_map$Snigrum_ID %in% rownames(count_mat)
mapping_audit <- data.frame(
  MSTRG_ID = id_map$MSTRG_ID,
  Snigrum_ID = id_map$Snigrum_ID,
  In_historical_count_matrix = map_in_count,
  stringsAsFactors = FALSE
)

write.table(
  mapping_audit,
  file.path(outdir, "MSTRG_Snigrum_mapping_audit.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

if (any(!map_in_count)) {
  writeLines(
    id_map$Snigrum_ID[!map_in_count],
    file.path(outdir, "mapping_Snigrum_ID_missing_from_count.list")
  )
  stop(
    "映射文件中有 Snigrum_ID 不存在于历史 Count 矩阵；",
    "请检查 mapping audit。"
  )
}

cat("========== ID映射文件核验 ==========\n")
cat("唯一映射数：", nrow(id_map), "\n")
cat("Snigrum_ID存在于Count矩阵：", sum(map_in_count), "\n\n")

# ---------- 5. DESeq2 历史模型 ----------
cat("DESeq2版本：", as.character(packageVersion("DESeq2")), "\n")
if (as.character(packageVersion("DESeq2")) != "1.42.1") {
  warning(
    "历史核验版本为 DESeq2 1.42.1；当前版本不同。",
    "请记录版本差异，并优先在原 bioinfo 环境运行。"
  )
}

dds <- DESeqDataSetFromMatrix(
  countData = count_mat,
  colData = coldata,
  design = ~ group
)
dds <- DESeq(dds, quiet = FALSE)

saveRDS(
  dds,
  file.path(outdir, "reviewer_DESeq2_historical_model.rds")
)

# ---------- 6. 四个时期 BIG vs SN-14 ----------
res_by_stage <- list()
deg_by_stage <- list()

for (st in stages) {
  cat("\n========== 正在分析：", st, " BIG vs SN-14 ==========\n")

  res <- results(
    dds,
    contrast = c("group", paste0("BIG_", st), paste0("SN_14_", st)),
    alpha = 0.1,
    independentFiltering = TRUE,
    cooksCutoff = TRUE,
    pAdjustMethod = "BH"
  )

  df <- as.data.frame(res)
  df$Snigrum_ID <- rownames(df)
  df$MSTRG_ID <- id_map$MSTRG_ID[
    match(df$Snigrum_ID, id_map$Snigrum_ID)
  ]
  df$Stage <- st

  # 与历史候选筛选一致：padj < 0.05 且 |log2FC| > 0.5
  df$DEG <- !is.na(df$padj) &
    df$padj < 0.05 &
    !is.na(df$log2FoldChange) &
    abs(df$log2FoldChange) > 0.5

  df <- df[, c(
    "Stage", "Snigrum_ID", "MSTRG_ID",
    "baseMean", "log2FoldChange", "lfcSE",
    "stat", "pvalue", "padj", "DEG"
  )]

  write.table(
    df,
    file.path(outdir, paste0(st, "_BIG_vs_SN14_all_results.tsv")),
    sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
  )

  res_by_stage[[st]] <- df
  deg_by_stage[[st]] <- sort(unique(df$Snigrum_ID[df$DEG]))

  writeLines(
    deg_by_stage[[st]],
    file.path(outdir, paste0(st, "_DEG_Snigrum_IDs.list"))
  )

  cat("检测基因数：", nrow(df), "\n")
  cat("显著DEG数：", length(deg_by_stage[[st]]), "\n")
}

# 历史复现审计中已确认的四时期 DEG 数量。
# 若不同，先检查 DESeq2 版本、样本分组及过滤参数，不自动放宽阈值。
expected_stage_deg <- c(
  "0DPA" = 855L,
  "25DPA" = 3125L,
  "40DPA" = 5058L,
  "55DPA" = 6966L
)
observed_stage_deg <- vapply(
  stages,
  function(st) length(deg_by_stage[[st]]),
  integer(1)
)
stage_count_audit <- data.frame(
  Stage = stages,
  Historical_DEG_count = as.integer(expected_stage_deg[stages]),
  Reproduced_DEG_count = as.integer(observed_stage_deg[stages]),
  Count_equal = as.integer(expected_stage_deg[stages]) ==
    as.integer(observed_stage_deg[stages]),
  stringsAsFactors = FALSE
)
write.table(
  stage_count_audit,
  file.path(outdir, "historical_stage_DEG_count_audit.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
if (any(!stage_count_audit$Count_equal)) {
  warning(
    "四时期 DEG 数量与历史核验值不完全一致；",
    "请检查 historical_stage_DEG_count_audit.tsv。"
  )
}

# ---------- 7. 复现历史 1,217 个时序候选 ----------
early_0_25 <- sort(union(
  deg_by_stage[["0DPA"]],
  deg_by_stage[["25DPA"]]
))
late_40_55 <- sort(intersect(
  deg_by_stage[["40DPA"]],
  deg_by_stage[["55DPA"]]
))
temporal_reproduced <- sort(setdiff(late_40_55, early_0_25))

writeLines(
  early_0_25,
  file.path(outdir, "early_DEGs_union_0_25DPA.list")
)
writeLines(
  late_40_55,
  file.path(outdir, "late_DEGs_intersection_40_55DPA.list")
)
writeLines(
  temporal_reproduced,
  file.path(outdir, "temporal_candidates_reproduced.list")
)

historical1217 <- unique(trimws(readLines(historical1217_file, warn = FALSE)))
historical1217 <- historical1217[nzchar(historical1217)]

if (anyDuplicated(historical1217)) {
  stop("历史1217候选文件中存在重复 GeneID。")
}
if (length(historical1217) != expected_n_temporal) {
  stop(
    "历史候选文件数量不是预期的1217：实际 ",
    length(historical1217)
  )
}
if (any(!historical1217 %in% rownames(count_mat))) {
  missing_historical_count <- setdiff(historical1217, rownames(count_mat))
  writeLines(
    missing_historical_count,
    file.path(outdir, "historical1217_missing_from_count.list")
  )
  stop("历史1217文件中存在不在Count矩阵中的Snigrum_ID。")
}
if (any(!historical1217 %in% id_map$Snigrum_ID)) {
  missing_historical_map <- setdiff(historical1217, id_map$Snigrum_ID)
  writeLines(
    missing_historical_map,
    file.path(outdir, "historical1217_missing_from_mapping.list")
  )
  stop("历史1217文件中存在未在MSTRG-Snigrum映射文件中找到的基因。")
}

missing_from_reproduction <- setdiff(historical1217, temporal_reproduced)
extra_in_reproduction <- setdiff(temporal_reproduced, historical1217)
set_equal_1217 <- length(missing_from_reproduction) == 0L &&
  length(extra_in_reproduction) == 0L

writeLines(
  missing_from_reproduction,
  file.path(outdir, "temporal_missing_vs_historical.list")
)
writeLines(
  extra_in_reproduction,
  file.path(outdir, "temporal_extra_vs_historical.list")
)

temporal_summary <- data.frame(
  Metric = c(
    "0DPA_DEG",
    "25DPA_DEG",
    "40DPA_DEG",
    "55DPA_DEG",
    "Early_union_0_25",
    "Late_intersection_40_55",
    "Temporal_reproduced",
    "Historical_1217",
    "Temporal_set_equal_historical"
  ),
  Value = c(
    length(deg_by_stage[["0DPA"]]),
    length(deg_by_stage[["25DPA"]]),
    length(deg_by_stage[["40DPA"]]),
    length(deg_by_stage[["55DPA"]]),
    length(early_0_25),
    length(late_40_55),
    length(temporal_reproduced),
    length(historical1217),
    as.character(set_equal_1217)
  ),
  stringsAsFactors = FALSE
)

write.table(
  temporal_summary,
  file.path(outdir, "reviewer_DEG_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

cat("\n========== 历史1217候选复现 ==========\n")
print(temporal_summary, row.names = FALSE)

if (length(historical1217) != expected_n_temporal ||
    !set_equal_1217) {
  stop(
    "重新提取的时序候选与历史1217集合不完全一致。",
    "请检查 temporal_missing_vs_historical.list 和 temporal_extra_vs_historical.list；",
    "脚本不会自动修改或替换历史候选集合。"
  )
}
cat("PASS：历史1,217个候选基因集合完全复现。\n")

# ---------- 8. 读取并核验37个 WGCNA 候选 ----------
c37 <- read.csv(
  candidate37_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (!all(c("Snigrum_ID", "MSTRG_ID") %in% names(c37))) {
  stop("37基因文件必须包含 Snigrum_ID 和 MSTRG_ID 两列。")
}

c37$Snigrum_ID <- sub(
  "\\.[0-9]+$", "",
  trimws(as.character(c37$Snigrum_ID))
)
c37$MSTRG_ID <- trimws(as.character(c37$MSTRG_ID))

if (nrow(c37) != 37L) {
  stop("37基因文件记录数不是37：实际 ", nrow(c37))
}
if (anyNA(c37$Snigrum_ID) || anyNA(c37$MSTRG_ID) ||
    any(!nzchar(c37$Snigrum_ID)) || any(!nzchar(c37$MSTRG_ID))) {
  stop("37基因文件中存在空 Snigrum_ID 或 MSTRG_ID。")
}
if (anyDuplicated(c37$Snigrum_ID) || anyDuplicated(c37$MSTRG_ID)) {
  stop("37基因文件中的 Snigrum_ID 或 MSTRG_ID 存在重复。")
}

# 关键：Count矩阵的行名是 Snigrum_ID，不是 MSTRG_ID。
missing_snigrum <- setdiff(c37$Snigrum_ID, rownames(count_mat))
if (length(missing_snigrum) > 0) {
  stop(
    "以下37候选 Snigrum_ID 不存在于历史 Count 矩阵：",
    paste(missing_snigrum, collapse = ", ")
  )
}

map_idx <- match(c37$MSTRG_ID, id_map$MSTRG_ID)
mapped_snigrum <- id_map$Snigrum_ID[map_idx]
mapping_consistent <- !is.na(map_idx) &
  !is.na(mapped_snigrum) &
  mapped_snigrum == c37$Snigrum_ID

candidate37_mapping_audit <- data.frame(
  Snigrum_ID = c37$Snigrum_ID,
  MSTRG_ID = c37$MSTRG_ID,
  Mapped_Snigrum_ID = mapped_snigrum,
  In_historical_Count = c37$Snigrum_ID %in% rownames(count_mat),
  Mapping_consistent = mapping_consistent,
  stringsAsFactors = FALSE
)

write.table(
  candidate37_mapping_audit,
  file.path(outdir, "candidate37_ID_mapping_audit.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)

if (any(!mapping_consistent)) {
  stop(
    "37个候选基因中存在 MSTRG_ID 与 Snigrum_ID 映射缺失或不一致；",
    "请检查 candidate37_ID_mapping_audit.tsv。"
  )
}

cat("\n========== 37个候选基因ID核验 ==========\n")
cat("候选基因数：", nrow(c37), "\n")
cat("Snigrum_ID在Count矩阵中存在：",
    sum(candidate37_mapping_audit$In_historical_Count), "\n")
cat("MSTRG_ID与Snigrum_ID映射一致：",
    sum(candidate37_mapping_audit$Mapping_consistent), "\n")

# ---------- 9. 导出37个基因四时期差异分析结果 ----------
c37_deg_list <- lapply(stages, function(st) {
  z <- res_by_stage[[st]]
  idx <- match(c37$Snigrum_ID, z$Snigrum_ID)

  if (anyNA(idx)) {
    stop("37个候选基因在 ", st, " 的差异分析结果中存在缺失。")
  }

  zz <- z[idx, , drop = FALSE]
  zz$MSTRG_ID <- c37$MSTRG_ID
  zz[, c(
    "Stage", "Snigrum_ID", "MSTRG_ID",
    "baseMean", "log2FoldChange", "lfcSE",
    "stat", "pvalue", "padj", "DEG"
  )]
})

c37_deg <- do.call(rbind, c37_deg_list)
rownames(c37_deg) <- NULL

if (nrow(c37_deg) != 37L * 4L) {
  stop("37基因四时期差异结果行数错误，期望148行。")
}

write.table(
  c37_deg,
  file.path(outdir, "candidate37_DEG_four_stages.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
)

# ---------- 10. 导出37个基因在24个样本中的表达量 ----------
norm_mat <- counts(dds, normalized = TRUE)

# 保留原脚本的 blind=TRUE 设置，便于与原分析保持一致。
v <- vst(dds, blind = TRUE)
vst_mat <- assay(v)

c37_norm <- norm_mat[c37$Snigrum_ID, , drop = FALSE]
c37_vst <- vst_mat[c37$Snigrum_ID, , drop = FALSE]

if (any(!is.finite(c37_norm)) || any(!is.finite(c37_vst))) {
  stop("37个候选基因的标准化表达矩阵存在非有限值。")
}

expr_rows <- lapply(seq_len(nrow(c37)), function(i) {
  sid <- c37$Snigrum_ID[i]
  data.frame(
    Snigrum_ID = sid,
    MSTRG_ID = c37$MSTRG_ID[i],
    Sample = colnames(norm_mat),
    Group = vapply(colnames(norm_mat), get_group, character(1)),
    Normalized_Count = as.numeric(norm_mat[sid, ]),
    VST = as.numeric(vst_mat[sid, ]),
    stringsAsFactors = FALSE
  )
})

expr_long <- do.call(rbind, expr_rows)
rownames(expr_long) <- NULL

if (nrow(expr_long) != 37L * 24L) {
  stop("37个基因表达量长表行数错误，期望888行。")
}

write.table(
  expr_long,
  file.path(outdir, "candidate37_expression_24_samples.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# 同时输出宽表，方便后续绘图和统计。
norm_wide <- data.frame(
  Snigrum_ID = c37$Snigrum_ID,
  MSTRG_ID = c37$MSTRG_ID,
  norm_mat[c37$Snigrum_ID, , drop = FALSE],
  check.names = FALSE
)
vst_wide <- data.frame(
  Snigrum_ID = c37$Snigrum_ID,
  MSTRG_ID = c37$MSTRG_ID,
  vst_mat[c37$Snigrum_ID, , drop = FALSE],
  check.names = FALSE
)

write.table(
  norm_wide,
  file.path(outdir, "candidate37_normalized_counts_wide.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  vst_wide,
  file.path(outdir, "candidate37_VST_wide.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# ---------- 11. 可选：SUN / OVATE / TRM / OFP 家族候选 ----------
if (!is.na(family_file)) {
  fam <- read.delim(
    family_file,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  if (!all(c("Snigrum_ID", "Family") %in% names(fam))) {
    stop("果实大小基因家族文件必须包含 Snigrum_ID 和 Family 两列。")
  }

  fam$Snigrum_ID <- sub(
    "\\.[0-9]+$", "",
    trimws(as.character(fam$Snigrum_ID))
  )
  fam$Family <- trimws(as.character(fam$Family))
  fam <- unique(fam[
    !is.na(fam$Snigrum_ID) & nzchar(fam$Snigrum_ID) &
      !is.na(fam$Family) & nzchar(fam$Family),
    ,
    drop = FALSE
  ])

  fam$In_historical_Count <- fam$Snigrum_ID %in% rownames(count_mat)
  fam$MSTRG_ID <- id_map$MSTRG_ID[
    match(fam$Snigrum_ID, id_map$Snigrum_ID)
  ]

  fam_missing <- fam[!fam$In_historical_Count, , drop = FALSE]
  fam_present <- fam[fam$In_historical_Count, , drop = FALSE]

  write.table(
    fam_missing,
    file.path(outdir, "fruit_shape_family_ID_missing_from_count.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )

  if (nrow(fam_present) > 0) {
    fam_deg_list <- lapply(stages, function(st) {
      z <- res_by_stage[[st]]
      idx <- match(fam_present$Snigrum_ID, z$Snigrum_ID)
      zz <- z[idx, , drop = FALSE]

      data.frame(
        Family = fam_present$Family,
        Snigrum_ID = fam_present$Snigrum_ID,
        MSTRG_ID = fam_present$MSTRG_ID,
        Stage = st,
        baseMean = zz$baseMean,
        log2FoldChange = zz$log2FoldChange,
        lfcSE = zz$lfcSE,
        stat = zz$stat,
        pvalue = zz$pvalue,
        padj = zz$padj,
        DEG = zz$DEG,
        stringsAsFactors = FALSE
      )
    })

    fam_deg <- do.call(rbind, fam_deg_list)
    write.table(
      fam_deg,
      file.path(outdir, "fruit_shape_family_DEG_by_stage.tsv"),
      sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
    )

    fam_expr_list <- lapply(seq_len(nrow(fam_present)), function(i) {
      sid <- fam_present$Snigrum_ID[i]
      data.frame(
        Family = fam_present$Family[i],
        Snigrum_ID = sid,
        MSTRG_ID = fam_present$MSTRG_ID[i],
        Sample = colnames(norm_mat),
        Group = vapply(colnames(norm_mat), get_group, character(1)),
        Normalized_Count = as.numeric(norm_mat[sid, ]),
        VST = as.numeric(vst_mat[sid, ]),
        stringsAsFactors = FALSE
      )
    })

    fam_expr <- do.call(rbind, fam_expr_list)
    write.table(
      fam_expr,
      file.path(outdir, "fruit_shape_family_expression_24_samples.tsv"),
      sep = "\t", quote = FALSE, row.names = FALSE
    )
  } else {
    warning("家族候选文件中的基因均未在历史 Count 矩阵中找到。")
  }

  cat("\n家族候选总记录：", nrow(fam), "\n")
  cat("家族候选匹配Count矩阵：", nrow(fam_present), "\n")
  cat("家族候选未匹配：", nrow(fam_missing), "\n")
}

# ---------- 12. 输入摘要、参数记录和运行审计 ----------
input_md5 <- tools::md5sum(c(
  count_file,
  candidate37_file,
  mapping_file,
  historical1217_file
))

write.table(
  data.frame(
    File = names(input_md5),
    MD5 = unname(input_md5),
    stringsAsFactors = FALSE
  ),
  file.path(outdir, "input_file_MD5.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

readme <- c(
  "RNA-seq historical reproduction and candidate37 expression analysis",
  paste0("Project root: ", project_root),
  paste0("Count matrix: ", count_file),
  paste0("Count matrix dimensions: ", nrow(count_mat), " genes x ", ncol(count_mat), " samples"),
  paste0("DESeq2 version: ", as.character(packageVersion("DESeq2"))),
  "Design: ~ group",
  "Contrasts: BIG vs SN-14 separately at 0, 25, 40 and 55 DPA",
  "Positive log2FoldChange means higher expression in BIG.",
  "DEG definition: padj < 0.05 and abs(log2FoldChange) > 0.5.",
  "Historical DEG-count audit: 0DPA=855; 25DPA=3125; 40DPA=5058; 55DPA=6966.",
  "DESeq2 results(): alpha=0.1, independentFiltering=TRUE, cooksCutoff=TRUE, pAdjustMethod=BH.",
  "Historical temporal definition: (40DPA DEG intersect 55DPA DEG) minus (0DPA DEG union 25DPA DEG).",
  paste0("Historical temporal candidate count: ", length(historical1217)),
  paste0("Reproduced temporal candidate count: ", length(temporal_reproduced)),
  paste0("Temporal candidate set identical to historical 1,217: ", set_equal_1217),
  "Count matrix row IDs are Snigrum_ID.",
  "MSTRG_ID is used only for mapping and WGCNA annotation; it is not used to index the Count matrix.",
  "37 candidate expression values were extracted by Snigrum_ID.",
  "VST transformation: vst(dds, blind=TRUE), retained from the submitted script."
)

writeLines(
  readme,
  file.path(outdir, "README_analysis_parameters.txt")
)

capture.output(
  sessionInfo(),
  file = file.path(outdir, "sessionInfo.txt")
)

cat("\n========== 最终运行核验 ==========\n")
cat("历史1217集合完全一致：", set_equal_1217, "\n")
cat("37基因ID映射一致：", all(mapping_consistent), "\n")
cat("37基因四时期DE结果：", nrow(c37_deg), "行（预期148）\n")
cat("37基因24样本表达量：", nrow(expr_long), "行（预期888）\n")
cat("结果目录：", outdir, "\n")
cat("分析完成。\n")
