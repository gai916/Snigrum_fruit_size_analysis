suppressPackageStartupMessages({
  library(DESeq2)
  library(grid)
})

# ==================================================
# 1. 路径设置
# ==================================================

root <- "/mnt/data/gaiyilei/work/callVariant"

work <- file.path(
  root,
  "Snigrum_5module_pipeline",
  "Snigrum_reviewer_code_20261125",
  "02_Fruit_shape_families"
)

res <- file.path(work, "results")
out <- file.path(res, "heatmaps")

dir.create(
  out,
  recursive = TRUE,
  showWarnings = FALSE
)

count_file <- file.path(
  root,
  "Transcriptome/historical_recovery/final_reference",
  "historical_counts_69971.csv"
)

expr_file <- file.path(
  res,
  "Fruit_shape_homolog_expression.tsv"
)

# ==================================================
# 2. 字体检查
# ==================================================

font_family <- "Times New Roman"

font_check <- system2(
  "fc-match",
  args = c("-f", shQuote("%{family}"), 
           shQuote(font_family)),
  stdout = TRUE
)

cat("当前匹配字体：", font_check, "\n")

if (!any(grepl(
  "Times New Roman",
  font_check,
  ignore.case = TRUE
))) {
  warning(
    "未检测到真正的Times New Roman字体。",
    "本次暂时使用Liberation Serif替代，",
    "正式投稿前需要安装Times New Roman并重新绘图。"
  )

  font_family <- "Liberation Serif"
}

stopifnot(capabilities("cairo"))

# ==================================================
# 3. 读取表达矩阵和同源基因信息
# ==================================================

counts <- read.csv(
  count_file,
  row.names = 1,
  check.names = FALSE
)

info <- read.delim(
  expr_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

stopifnot(
  nrow(counts) == 69971,
  ncol(counts) == 24,
  nrow(info) == 65,
  !anyDuplicated(info$Gene_ID)
)

# 保留具有表达矩阵记录的59个基因
info <- info[
  info$Count_available == "Yes",
]

stopifnot(
  nrow(info) == 59,
  all(info$Gene_ID %in% rownames(counts))
)

# ==================================================
# 4. 基因家族分类与排序
# ==================================================

families <- c(
  "SUN",
  "OVATE",
  "OFP",
  "TRM"
)

info$Plot_family <- gsub(
  ";",
  "/",
  info$Families,
  fixed = TRUE
)

# 跨家族基因单独归类
dual_families <- sort(
  unique(
    info$Plot_family[
      grepl("/", info$Plot_family)
    ]
  )
)

family_levels <- c(
  families,
  dual_families
)

info$Plot_family <- factor(
  info$Plot_family,
  levels = family_levels
)

stopifnot(!anyNA(info$Plot_family))

info <- info[
  order(info$Plot_family, info$Gene_ID),
]

genes <- info$Gene_ID

cat("\n===== 各家族基因数量 =====\n")
print(table(info$Plot_family))

cat("\n===== 跨家族基因 =====\n")
print(
  info[
    grepl("/", info$Plot_family),
    c("Gene_ID", "Families")
  ]
)

# ==================================================
# 5. 样本信息与排序
# ==================================================

samples <- colnames(counts)

stopifnot(
  all(grepl("^(BIG_|SN_14_)", samples))
)

genotype <- ifelse(
  grepl("^BIG_", samples),
  "BIG",
  "SN-14"
)

stage <- sub(
  ".*_([0-9]+)DPA.*",
  "\\1",
  samples
)

meta <- data.frame(
  Genotype = factor(
    genotype,
    levels = c("BIG", "SN-14")
  ),
  DPA = factor(
    stage,
    levels = c("0", "25", "40", "55")
  ),
  row.names = samples
)

stopifnot(
  !anyNA(meta),
  all(table(meta$Genotype, meta$DPA) == 3)
)

ord <- order(
  meta$Genotype,
  meta$DPA
)

meta <- meta[ord, , drop = FALSE]

counts <- counts[
  , rownames(meta),
  drop = FALSE
]

# ==================================================
# 6. DESeq2表达量标准化
# ==================================================

count_mat <- as.matrix(counts)

stopifnot(
  all(is.finite(count_mat)),
  all(count_mat >= 0),
  all(count_mat == round(count_mat))
)

dds <- DESeqDataSetFromMatrix(
  countData = count_mat,
  colData = meta,
  design = ~ 1
)

dds <- estimateSizeFactors(dds)

norm <- counts(
  dds,
  normalized = TRUE
)

# 提取59个候选基因
norm_gene <- norm[
  genes,
  ,
  drop = FALSE
]

# log2转换
expr <- log2(norm_gene + 1)

# 按基因计算Z-score
z <- t(scale(t(expr)))

z[!is.finite(z)] <- NA

# ==================================================
# 7. 提取差异表达结果
# ==================================================

stages <- c(
  "0DPA",
  "25DPA",
  "40DPA",
  "55DPA"
)

fc <- as.matrix(
  info[, paste0(stages, "_log2FC")]
)

padj <- as.matrix(
  info[, paste0(stages, "_padj")]
)

storage.mode(fc) <- "numeric"
storage.mode(padj) <- "numeric"

rownames(fc) <- genes
rownames(padj) <- genes

colnames(fc) <- c("0", "25", "40", "55")
colnames(padj) <- colnames(fc)

# 保持论文原有差异表达标准
valid <- is.finite(fc) & is.finite(padj)

sig <- valid &
       padj < 0.05 &
       abs(fc) > 0.5

# 与已有差异表达标记进行核对
old_deg <- as.matrix(
  info[, paste0(stages, "_DEG")]
)

stopifnot(
  all(sig == (old_deg == "Yes"), na.rm = TRUE)
)

# 无有效统计结果的单元格设置为NA
fc_plot <- fc
fc_plot[!valid] <- NA

# ==================================================
# 8. 输出统计结果
# ==================================================

summary <- data.frame(
  Stage = stages,
  Higher_in_BIG = colSums(
    sig & fc > 0,
    na.rm = TRUE
  ),
  Higher_in_SN14 = colSums(
    sig & fc < 0,
    na.rm = TRUE
  ),
  Not_DEG = colSums(valid & !sig),
  Missing = colSums(!valid)
)

cat("\n===== 差异表达统计 =====\n")
print(summary)

write.table(
  norm_gene,
  file.path(
    out,
    "Homolog_normalized_expression.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

write.table(
  z,
  file.path(
    out,
    "Homolog_expression_Zscore.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

write.table(
  info,
  file.path(
    out,
    "Homolog_differential_expression.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  summary,
  file.path(
    out,
    "Homolog_DEG_summary.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# ==================================================
# 9. 热图颜色设置
# ==================================================

heat_colors <- colorRampPalette(
  c(
    "#2166AC",
    "#F7F7F7",
    "#B2182B"
  )
)(201)

family_colors <- c(
  SUN = "#547FA6",
  OVATE = "#DB9D51",
  OFP = "#639C80",
  TRM = "#9A80B4"
)

if (length(dual_families) > 0) {
  family_colors <- c(
    family_colors,
    setNames(
      rep("#777777", length(dual_families)),
      dual_families
    )
  )
}

na_color <- "#BDBDBD"

# 数值转换为热图颜色
value_color <- function(x, limit) {

  result <- rep(
    na_color,
    length(x)
  )

  ok <- is.finite(x)

  clipped <- pmax(
    -limit,
    pmin(limit, x[ok])
  )

  index <- round(
    (clipped + limit) /
    (2 * limit) * 200
  ) + 1

  result[ok] <- heat_colors[index]

  result
}

# ==================================================
# 10. 统一字体设置
# ==================================================

# 所有文字均为常规字体，不使用粗体
text_gp <- function(size = 9) {
  gpar(
    fontfamily = font_family,
    fontface = "plain",
    fontsize = size,
    col = "black"
  )
}

# ==================================================
# 11. 图片布局
# ==================================================

# 单位：毫米
cell_h <- 3.4
cell_w_a <- 4.2
cell_w_b <- 7.0

stage_gap <- 0.8
genotype_gap <- 2.0
family_gap <- 1.3

# 图A起始位置
x_a <- 13

# 基因行位置
row_y <- numeric(length(genes))
row_y[1] <- 25

for (i in 2:length(genes)) {

  extra_gap <- ifelse(
    info$Plot_family[i] !=
    info$Plot_family[i - 1],
    family_gap,
    0
  )

  row_y[i] <- row_y[i - 1] +
              cell_h +
              extra_gap
}

# 图A的24个样本列位置
col_a <- numeric(24)

col_a[1] <- x_a

for (i in 2:24) {

  gap <- 0

  if ((i - 1) %% 3 == 0) {
    gap <- stage_gap
  }

  if (i == 13) {
    gap <- genotype_gap
  }

  col_a[i] <- col_a[i - 1] +
              cell_w_a +
              gap
}

end_a <- max(col_a) + cell_w_a / 2

# 基因ID放在两个面板中间
x_gene <- end_a + 2

# 图B位置
x_b <- x_gene + 39

col_b <- x_b +
         (0:3) * cell_w_b

end_b <- max(col_b) +
         cell_w_b / 2

# 图例统一放在右侧
x_legend <- end_b + 8

# 最终图片尺寸
fig_width <- x_legend + 30

fig_height <- max(row_y) + 14

# 毫米坐标转换为grid坐标
ux <- function(x) {
  unit(x, "mm")
}

uy <- function(y) {
  unit(fig_height - y, "mm")
}

# ==================================================
# 12. 绘制颜色图例
# ==================================================

draw_color_legend <- function(
  x, y, title, limit
) {

  grid.text(
    title,
    x = ux(x),
    y = uy(y),
    just = "left",
    gp = text_gp(9)
  )

  legend_h <- 32
  n <- length(heat_colors)

  for (i in seq_len(n)) {

    grid.rect(
      x = ux(x + 2),
      y = uy(
        y + 5 +
        (i - 0.5) * legend_h / n
      ),
      width = unit(4, "mm"),
      height = unit(
        legend_h / n + 0.02,
        "mm"
      ),
      gp = gpar(
        fill = rev(heat_colors)[i],
        col = NA
      )
    )
  }

  ticks <- seq(
    limit,
    -limit,
    length.out = 5
  )

  for (i in seq_along(ticks)) {

    yy <- y + 5 +
          (i - 1) * legend_h / 4

    grid.segments(
      x0 = ux(x + 4),
      x1 = ux(x + 5),
      y0 = uy(yy),
      y1 = uy(yy),
      gp = gpar(lwd = 0.5)
    )

    grid.text(
      format(ticks[i], trim = TRUE),
      x = ux(x + 6),
      y = uy(yy),
      just = "left",
      gp = text_gp(9)
    )
  }
}

# ==================================================
# 13. 绘制完整双面板热图
# ==================================================

draw_figure <- function() {

  grid.newpage()

  # 白色背景
  grid.rect(
    gp = gpar(
      fill = "white",
      col = NA
    )
  )

  # ------------------------------
  # 面板编号与标题
  # ------------------------------

  grid.text(
    "a",
    x = ux(4),
    y = uy(5),
    gp = text_gp(10)
  )

  grid.text(
    "Relative expression",
    x = ux(mean(range(col_a))),
    y = uy(5),
    gp = text_gp(10)
  )

  grid.text(
    "b",
    x = ux(x_b - 4),
    y = uy(5),
    gp = text_gp(10)
  )

  grid.text(
    "BIG vs SN-14",
    x = ux(mean(col_b)),
    y = uy(5),
    gp = text_gp(10)
  )

  # ------------------------------
  # BIG与SN-14顶部标签
  # ------------------------------

  for (g in c("BIG", "SN-14")) {

    idx <- which(
      meta$Genotype == g
    )

    grid.text(
      g,
      x = ux(mean(col_a[idx])),
      y = uy(11),
      gp = text_gp(10)
    )

    grid.segments(
      x0 = ux(
        min(col_a[idx]) - cell_w_a / 2
      ),
      x1 = ux(
        max(col_a[idx]) + cell_w_a / 2
      ),
      y0 = uy(14),
      y1 = uy(14),
      gp = gpar(
        col = "black",
        lwd = 0.6
      )
    )
  }

  # ------------------------------
  # 图A发育时期标签
  # ------------------------------

  for (i in 1:8) {

    idx <- ((i - 1) * 3 + 1):(i * 3)

    grid.text(
      rep(
        c("0", "25", "40", "55"),
        2
      )[i],
      x = ux(mean(col_a[idx])),
      y = uy(19),
      gp = text_gp(9)
    )
  }

  # 图B发育时期标签
  for (i in 1:4) {

    grid.text(
      c("0", "25", "40", "55")[i],
      x = ux(col_b[i]),
      y = uy(19),
      gp = text_gp(9)
    )
  }

  # ------------------------------
  # 基因家族色条
  # ------------------------------

  for (i in seq_along(genes)) {

    grid.rect(
      x = ux(x_a - 5),
      y = uy(row_y[i]),
      width = unit(2.5, "mm"),
      height = unit(cell_h, "mm"),
      gp = gpar(
        fill = family_colors[
          as.character(
            info$Plot_family[i]
          )
        ],
        col = NA
      )
    )
  }

  # ------------------------------
  # 图A：表达热图
  # ------------------------------

  for (i in seq_len(nrow(z))) {

    grid.rect(
      x = ux(col_a),
      y = uy(row_y[i]),
      width = unit(cell_w_a, "mm"),
      height = unit(cell_h, "mm"),
      gp = gpar(
        fill = value_color(z[i, ], 2.5),
        col = NA
      )
    )
  }

  # ------------------------------
  # 基因ID
  # ------------------------------

  for (i in seq_along(genes)) {

    grid.text(
      genes[i],
      x = ux(x_gene),
      y = uy(row_y[i]),
      just = "left",
      gp = text_gp(8)
    )
  }

  # ------------------------------
  # 图B：差异表达热图
  # ------------------------------

  for (i in seq_len(nrow(fc_plot))) {

    grid.rect(
      x = ux(col_b),
      y = uy(row_y[i]),
      width = unit(cell_w_b, "mm"),
      height = unit(cell_h, "mm"),
      gp = gpar(
        fill = value_color(
          fc_plot[i, ],
          10
        ),
        col = NA
      )
    )

    # 显著差异表达标记
    for (j in 1:4) {

      if (isTRUE(sig[i, j])) {

        grid.text(
          "*",
          x = ux(col_b[j]),
          y = uy(row_y[i]),
          gp = text_gp(9)
        )
      }
    }
  }

  # ------------------------------
  # 生物学重复编号
  # ------------------------------

  for (i in 1:24) {

    grid.text(
      rep(1:3, 8)[i],
      x = ux(col_a[i]),
      y = uy(max(row_y) + 4),
      gp = text_gp(8)
    )
  }

  grid.text(
    "Biological replicates",
    x = ux(mean(col_a)),
    y = uy(max(row_y) + 9),
    gp = text_gp(9)
  )

  grid.text(
    "Developmental stage (DPA)",
    x = ux(mean(col_b)),
    y = uy(max(row_y) + 7),
    gp = text_gp(9)
  )

  # ------------------------------
  # 右侧统一图例
  # ------------------------------

  draw_color_legend(
    x = x_legend,
    y = 25,
    title = "Z-score",
    limit = 2.5
  )

  draw_color_legend(
    x = x_legend,
    y = 73,
    title = "log2FC",
    limit = 10
  )

  # 基因家族图例
  grid.text(
    "Family",
    x = ux(x_legend),
    y = uy(121),
    just = "left",
    gp = text_gp(9)
  )

  for (i in seq_along(family_colors)) {

    yy <- 127 + (i - 1) * 6

    grid.rect(
      x = ux(x_legend + 2),
      y = uy(yy),
      width = unit(4, "mm"),
      height = unit(4, "mm"),
      gp = gpar(
        fill = family_colors[i],
        col = NA
      )
    )

    grid.text(
      names(family_colors)[i],
      x = ux(x_legend + 6),
      y = uy(yy),
      just = "left",
      gp = text_gp(9)
    )
  }

  # 显著性图例
  legend_y <- 127 +
              length(family_colors) * 6 +
              5

  grid.text(
    "*",
    x = ux(x_legend + 2),
    y = uy(legend_y),
    gp = text_gp(9)
  )

  grid.text(
    "Significant",
    x = ux(x_legend + 6),
    y = uy(legend_y),
    just = "left",
    gp = text_gp(9)
  )

  # 缺失统计结果图例
  grid.rect(
    x = ux(x_legend + 2),
    y = uy(legend_y + 7),
    width = unit(4, "mm"),
    height = unit(4, "mm"),
    gp = gpar(
      fill = na_color,
      col = NA
    )
  )

  grid.text(
    "NA",
    x = ux(x_legend + 6),
    y = uy(legend_y + 7),
    just = "left",
    gp = text_gp(9)
  )
}

# ==================================================
# 14. 导出正式投稿图片
# ==================================================

width_in <- fig_width / 25.4
height_in <- fig_height / 25.4

# PDF矢量图
cairo_pdf(
  file.path(
    out,
    "Figure_R1_homolog_heatmaps.pdf"
  ),
  width = width_in,
  height = height_in,
  family = font_family,
  bg = "white"
)

draw_figure()
dev.off()

# TIFF高清投稿图
tiff(
  file.path(
    out,
    "Figure_R1_homolog_heatmaps.tiff"
  ),
  width = width_in,
  height = height_in,
  units = "in",
  res = 600,
  compression = "lzw",
  type = "cairo",
  bg = "white"
)

draw_figure()
dev.off()

# PNG高清预览图
png(
  file.path(
    out,
    "Figure_R1_homolog_heatmaps.png"
  ),
  width = width_in,
  height = height_in,
  units = "in",
  res = 600,
  type = "cairo",
  bg = "white"
)

draw_figure()
dev.off()

# ==================================================
# 15. 输出图片参数
# ==================================================

cat("\n===== 最终图片参数 =====\n")

cat("字体：", font_family, "\n")
cat("字体样式：Regular\n")
cat("字号：8-10 pt\n")
cat("分辨率：600 dpi\n")
cat("基因数量：", length(genes), "\n")
cat("图片宽度(mm)：", fig_width, "\n")
cat("图片高度(mm)：", fig_height, "\n")
cat("结果目录：", out, "\n")

cat("\n全部绘图完成！\n")
