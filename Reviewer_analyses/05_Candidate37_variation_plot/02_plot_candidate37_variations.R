
library(ggplot2)
library(tidyr)
library(dplyr)
library(patchwork)

# ==================================================
# 1. 输入输出路径
# ==================================================

input <- "Sequencing_transcriptome/WGS_37genes_final/BIG_SN14_37genes_integrated.tsv"

outdir <- paste0(
  "Snigrum_5module_pipeline/",
  "Snigrum_reviewer_code_20261125/",
  "05_Candidate37_variation_plot/results"
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ==================================================
# 2. 读取数据
# ==================================================

dat <- read.delim(
  input,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

stopifnot(
  nrow(dat) == 37,
  length(unique(dat$Gene_ID)) == 37
)

seq_cols <- c(
  "Sequence_SNP",
  "Sequence_MNV",
  "Sequence_Insertion",
  "Sequence_Deletion",
  "Sequence_Complex_InDel"
)

impact_cols <- c(
  "Sequence_HIGH",
  "Sequence_MODERATE",
  "Sequence_LOW",
  "Sequence_MODIFIER"
)

sv_cols <- c(
  "SV_DEL",
  "SV_INS",
  "SV_DUP"
)

required <- c(
  "Gene_ID",
  "Sequence_High_Confidence",
  "SV_Total_SV",
  seq_cols,
  impact_cols,
  sv_cols
)

missing_cols <- setdiff(required, names(dat))

if (length(missing_cols) > 0) {
  stop(
    "Missing columns: ",
    paste(missing_cols, collapse = ", ")
  )
}

for (x in setdiff(required, "Gene_ID")) {
  dat[[x]] <- as.numeric(dat[[x]])
}

stopifnot(
  !anyNA(dat[required])
)

# ==================================================
# 3. 核对审稿回复中的统计结果
# ==================================================

seq_total <- colSums(dat[seq_cols])
impact_total <- colSums(dat[impact_cols])
sv_total <- colSums(dat[sv_cols])

cat("\n===== Sequence variants =====\n")
print(seq_total)

cat("\n===== Functional impacts =====\n")
print(impact_total)

cat("\n===== Structural variants =====\n")
print(sv_total)

cat("\n===== Total counts =====\n")

cat(
  "Sequence variants:",
  sum(seq_total), "\n"
)

cat(
  "Gene-SV associations:",
  sum(sv_total), "\n"
)

seq_n <- rowSums(dat[seq_cols])
impact_n <- rowSums(dat[impact_cols])
sv_n <- rowSums(dat[sv_cols])

cat("Genes with sequence variants:",
    sum(seq_n > 0), "\n")

cat("Genes with structural variants:",
    sum(sv_n > 0), "\n")

cat("Genes with either variation:",
    sum(seq_n > 0 | sv_n > 0), "\n")

cat("Genes with both variations:",
    sum(seq_n > 0 & sv_n > 0), "\n")

stopifnot(
  all(seq_total == c(1488, 123, 132, 153, 65)),
  all(impact_total == c(5, 92, 83, 1781)),
  all(sv_total == c(15, 5, 1)),
  all(seq_n == impact_n),
  all(seq_n == dat$Sequence_High_Confidence),
  all(sv_n == dat$SV_Total_SV),
  sum(seq_n > 0) == 36,
  sum(sv_n > 0) == 14,
  sum(seq_n > 0 | sv_n > 0) == 37
)

cat("\nAll count checks passed.\n")

# ==================================================
# 4. 基因排序
# ==================================================

dat <- dat %>%
  arrange(Gene_ID)

gene_order <- rev(dat$Gene_ID)

# ==================================================
# 5. 序列变异数据
# ==================================================

seq_dat <- dat %>%
  select(Gene_ID, all_of(seq_cols)) %>%
  pivot_longer(
    cols = -Gene_ID,
    names_to = "Type",
    values_to = "Count"
  )

seq_dat$Type <- factor(
  seq_dat$Type,
  levels = seq_cols,
  labels = c(
    "SNP", "MNV", "Insertion",
    "Deletion", "Complex"
  )
)

seq_dat$Gene_ID <- factor(
  seq_dat$Gene_ID,
  levels = gene_order
)

# ==================================================
# 6. 功能影响数据
# ==================================================

impact_dat <- dat %>%
  select(Gene_ID, all_of(impact_cols)) %>%
  pivot_longer(
    cols = -Gene_ID,
    names_to = "Impact",
    values_to = "Count"
  )

impact_dat$Impact <- factor(
  impact_dat$Impact,
  levels = impact_cols,
  labels = c(
    "HIGH", "MODERATE",
    "LOW", "MODIFIER"
  )
)

impact_dat$Gene_ID <- factor(
  impact_dat$Gene_ID,
  levels = gene_order
)

# ==================================================
# 7. 结构变异数据
# ==================================================

sv_dat <- dat %>%
  select(Gene_ID, all_of(sv_cols)) %>%
  pivot_longer(
    cols = -Gene_ID,
    names_to = "Type",
    values_to = "Count"
  )

sv_dat$Type <- factor(
  sv_dat$Type,
  levels = sv_cols,
  labels = c("DEL", "INS", "DUP")
)

sv_dat$Gene_ID <- factor(
  sv_dat$Gene_ID,
  levels = gene_order
)

# ==================================================
# 8. 保存绘图数据
# ==================================================

write.table(
  seq_dat,
  file.path(outdir, "Candidate37_sequence_variant_counts.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

write.table(
  impact_dat,
  file.path(outdir, "Candidate37_functional_impact_counts.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

write.table(
  sv_dat,
  file.path(outdir, "Candidate37_structural_variant_counts.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# ==================================================
# 9. 字体及主题
# ==================================================

font <- "serif"


base_theme <- theme_classic(
  base_size = 9,
  base_family = font
) +
  theme(
    text = element_text(face = "plain"),
    axis.text = element_text(
      size = 8,
      color = "black"
    ),
    axis.title = element_text(size = 9),
    plot.title = element_text(
      size = 10,
      face = "plain",
      hjust = 0.5
    ),
    plot.tag = element_text(
      size = 10,
      face = "plain"
    ),
    legend.title = element_blank(),
    legend.text = element_text(size = 8),
    legend.position = "bottom",
    legend.key.size = grid::unit(3, "mm"),
    axis.ticks.y = element_blank(),
    plot.margin = margin(5, 5, 5, 5)
  )

max_seq <- max(seq_n)

# ==================================================
# 10. Panel a：序列变异类型
# ==================================================

p1 <- ggplot(
  seq_dat,
  aes(x = Count, y = Gene_ID, fill = Type)
) +
  geom_col(
    width = 0.72,
    position = position_stack(reverse = TRUE)
  ) +
  scale_fill_manual(
    values = c(
      SNP = "#4C78A8",
      MNV = "#72B7B2",
      Insertion = "#59A14F",
      Deletion = "#E15759",
      Complex = "#B279A2"
    )
  ) +
  scale_x_continuous(
    limits = c(0, max_seq * 1.05),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_y_discrete(
    drop = FALSE,
    expand = expansion(add = 0.6)
  ) +
  labs(
    title = "Sequence variants",
    x = "Number of variants",
    y = NULL,
    tag = "a"
  ) +
  guides(fill = guide_legend(nrow = 2)) +
  base_theme

# ==================================================
# 11. Panel b：功能影响等级
# ==================================================

p2 <- ggplot(
  impact_dat,
  aes(x = Count, y = Gene_ID, fill = Impact)
) +
  geom_col(
    width = 0.72,
    position = position_stack(reverse = TRUE)
  ) +
  scale_fill_manual(
    values = c(
      HIGH = "#C43C39",
      MODERATE = "#F2A541",
      LOW = "#76A5C8",
      MODIFIER = "#C5C8CD"
    )
  ) +
  scale_x_continuous(
    limits = c(0, max_seq * 1.05),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_y_discrete(
    drop = FALSE,
    expand = expansion(add = 0.6)
  ) +
  labs(
    title = "Predicted functional impacts",
    x = "Number of variants",
    y = NULL,
    tag = "b"
  ) +
  guides(fill = guide_legend(nrow = 2)) +
  base_theme +
  theme(
    axis.text.y = element_blank(),
    axis.line.y = element_blank()
  )

# ==================================================
# 12. Panel c：结构变异热图
# ==================================================

p3 <- ggplot(
  sv_dat,
  aes(x = Type, y = Gene_ID)
) +
  geom_tile(
    aes(fill = Count),
    color = "white",
    linewidth = 0.3
  ) +
  geom_text(
    aes(
      label = ifelse(Count == 0, "", Count),
      color = Count > max(sv_dat$Count) / 2
    ),
    family = font,
    size = 2.8
  ) +
  scale_color_manual(
    values = c("FALSE" = "black", "TRUE" = "white"),
    guide = "none"
  ) +
  scale_fill_gradient(
    low = "#F2F2F2",
    high = "#B2182B",
    breaks = 0:max(sv_dat$Count)
  ) +
  scale_y_discrete(
    drop = FALSE,
    expand = expansion(add = 0.6)
  ) +
  labs(
    title = "Structural variants",
    x = "SV type",
    y = NULL,
    tag = "c"
  ) +
  base_theme +
  theme(
    axis.text.y = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank()
  )

# ==================================================
# 13. 拼接三个面板
# ==================================================

fig <- p1 + p2 + p3 +
  plot_layout(
    widths = c(1.3, 1.2, 0.65)
  )

# ==================================================
# 14. 输出高清图片
# ==================================================

ggsave(
  file.path(outdir, "Candidate37_variations.pdf"),
  fig,
  width = 240,
  height = 245,
  units = "mm",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  file.path(outdir, "Candidate37_variations.tiff"),
  fig,
  width = 240,
  height = 245,
  units = "mm",
  dpi = 600,
  compression = "lzw",
  type = "cairo",
  bg = "white"
)

ggsave(
  file.path(outdir, "Candidate37_variations.png"),
  fig,
  width = 240,
  height = 245,
  units = "mm",
  dpi = 600,
  type = "cairo",
  bg = "white"
)

cat("\nAll figures exported successfully.\n")

EOFcd /mnt/data/gaiyilei/work/callVariant

D=Snigrum_5module_pipeline/Snigrum_reviewer_code_20261125/05_Candidate37_variation_plot

cat > "$D/02_plot_candidate37_variations.R" <<'EOF'

library(ggplot2)
library(tidyr)
library(dplyr)
library(patchwork)

# ==================================================
# 1. 输入输出路径
# ==================================================

input <- "Sequencing_transcriptome/WGS_37genes_final/BIG_SN14_37genes_integrated.tsv"

outdir <- paste0(
  "Snigrum_5module_pipeline/",
  "Snigrum_reviewer_code_20261125/",
  "05_Candidate37_variation_plot/results"
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ==================================================
# 2. 读取数据
# ==================================================

dat <- read.delim(
  input,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

stopifnot(
  nrow(dat) == 37,
  length(unique(dat$Gene_ID)) == 37
)

seq_cols <- c(
  "Sequence_SNP",
  "Sequence_MNV",
  "Sequence_Insertion",
  "Sequence_Deletion",
  "Sequence_Complex_InDel"
)

impact_cols <- c(
  "Sequence_HIGH",
  "Sequence_MODERATE",
  "Sequence_LOW",
  "Sequence_MODIFIER"
)

sv_cols <- c(
  "SV_DEL",
  "SV_INS",
  "SV_DUP"
)

required <- c(
  "Gene_ID",
  "Sequence_High_Confidence",
  "SV_Total_SV",
  seq_cols,
  impact_cols,
  sv_cols
)

missing_cols <- setdiff(required, names(dat))

if (length(missing_cols) > 0) {
  stop(
    "Missing columns: ",
    paste(missing_cols, collapse = ", ")
  )
}

for (x in setdiff(required, "Gene_ID")) {
  dat[[x]] <- as.numeric(dat[[x]])
}

stopifnot(
  !anyNA(dat[required])
)

# ==================================================
# 3. 核对审稿回复中的统计结果
# ==================================================

seq_total <- colSums(dat[seq_cols])
impact_total <- colSums(dat[impact_cols])
sv_total <- colSums(dat[sv_cols])

cat("\n===== Sequence variants =====\n")
print(seq_total)

cat("\n===== Functional impacts =====\n")
print(impact_total)

cat("\n===== Structural variants =====\n")
print(sv_total)

cat("\n===== Total counts =====\n")

cat(
  "Sequence variants:",
  sum(seq_total), "\n"
)

cat(
  "Gene-SV associations:",
  sum(sv_total), "\n"
)

seq_n <- rowSums(dat[seq_cols])
impact_n <- rowSums(dat[impact_cols])
sv_n <- rowSums(dat[sv_cols])

cat("Genes with sequence variants:",
    sum(seq_n > 0), "\n")

cat("Genes with structural variants:",
    sum(sv_n > 0), "\n")

cat("Genes with either variation:",
    sum(seq_n > 0 | sv_n > 0), "\n")

cat("Genes with both variations:",
    sum(seq_n > 0 & sv_n > 0), "\n")

stopifnot(
  all(seq_total == c(1488, 123, 132, 153, 65)),
  all(impact_total == c(5, 92, 83, 1781)),
  all(sv_total == c(15, 5, 1)),
  all(seq_n == impact_n),
  all(seq_n == dat$Sequence_High_Confidence),
  all(sv_n == dat$SV_Total_SV),
  sum(seq_n > 0) == 36,
  sum(sv_n > 0) == 14,
  sum(seq_n > 0 | sv_n > 0) == 37
)

cat("\nAll count checks passed.\n")

# ==================================================
# 4. 基因排序
# ==================================================

dat <- dat %>%
  arrange(Gene_ID)

gene_order <- rev(dat$Gene_ID)

# ==================================================
# 5. 序列变异数据
# ==================================================

seq_dat <- dat %>%
  select(Gene_ID, all_of(seq_cols)) %>%
  pivot_longer(
    cols = -Gene_ID,
    names_to = "Type",
    values_to = "Count"
  )

seq_dat$Type <- factor(
  seq_dat$Type,
  levels = seq_cols,
  labels = c(
    "SNP", "MNV", "Insertion",
    "Deletion", "Complex"
  )
)

seq_dat$Gene_ID <- factor(
  seq_dat$Gene_ID,
  levels = gene_order
)

# ==================================================
# 6. 功能影响数据
# ==================================================

impact_dat <- dat %>%
  select(Gene_ID, all_of(impact_cols)) %>%
  pivot_longer(
    cols = -Gene_ID,
    names_to = "Impact",
    values_to = "Count"
  )

impact_dat$Impact <- factor(
  impact_dat$Impact,
  levels = impact_cols,
  labels = c(
    "HIGH", "MODERATE",
    "LOW", "MODIFIER"
  )
)

impact_dat$Gene_ID <- factor(
  impact_dat$Gene_ID,
  levels = gene_order
)

# ==================================================
# 7. 结构变异数据
# ==================================================

sv_dat <- dat %>%
  select(Gene_ID, all_of(sv_cols)) %>%
  pivot_longer(
    cols = -Gene_ID,
    names_to = "Type",
    values_to = "Count"
  )

sv_dat$Type <- factor(
  sv_dat$Type,
  levels = sv_cols,
  labels = c("DEL", "INS", "DUP")
)

sv_dat$Gene_ID <- factor(
  sv_dat$Gene_ID,
  levels = gene_order
)

# ==================================================
# 8. 保存绘图数据
# ==================================================

write.table(
  seq_dat,
  file.path(outdir, "Candidate37_sequence_variant_counts.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

write.table(
  impact_dat,
  file.path(outdir, "Candidate37_functional_impact_counts.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

write.table(
  sv_dat,
  file.path(outdir, "Candidate37_structural_variant_counts.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# ==================================================
# 9. 字体及主题
# ==================================================

font <- "serif"


base_theme <- theme_classic(
  base_size = 9,
  base_family = font
) +
  theme(
    text = element_text(face = "plain"),
    axis.text = element_text(
      size = 8,
      color = "black"
    ),
    axis.title = element_text(size = 9),
    plot.title = element_text(
      size = 10,
      face = "plain",
      hjust = 0.5
    ),
    plot.tag = element_text(
      size = 10,
      face = "plain"
    ),
    legend.title = element_blank(),
    legend.text = element_text(size = 8),
    legend.position = "bottom",
    legend.key.size = grid::unit(3, "mm"),
    axis.ticks.y = element_blank(),
    plot.margin = margin(5, 5, 5, 5)
  )

max_seq <- max(seq_n)

# ==================================================
# 10. Panel a：序列变异类型
# ==================================================

p1 <- ggplot(
  seq_dat,
  aes(x = Count, y = Gene_ID, fill = Type)
) +
  geom_col(
    width = 0.72,
    position = position_stack(reverse = TRUE)
  ) +
  scale_fill_manual(
    values = c(
      SNP = "#4C78A8",
      MNV = "#72B7B2",
      Insertion = "#59A14F",
      Deletion = "#E15759",
      Complex = "#B279A2"
    )
  ) +
  scale_x_continuous(
    limits = c(0, max_seq * 1.05),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_y_discrete(
    drop = FALSE,
    expand = expansion(add = 0.6)
  ) +
  labs(
    title = "Sequence variants",
    x = "Number of variants",
    y = NULL,
    tag = "a"
  ) +
  guides(fill = guide_legend(nrow = 2)) +
  base_theme

# ==================================================
# 11. Panel b：功能影响等级
# ==================================================

p2 <- ggplot(
  impact_dat,
  aes(x = Count, y = Gene_ID, fill = Impact)
) +
  geom_col(
    width = 0.72,
    position = position_stack(reverse = TRUE)
  ) +
  scale_fill_manual(
    values = c(
      HIGH = "#C43C39",
      MODERATE = "#F2A541",
      LOW = "#76A5C8",
      MODIFIER = "#C5C8CD"
    )
  ) +
  scale_x_continuous(
    limits = c(0, max_seq * 1.05),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_y_discrete(
    drop = FALSE,
    expand = expansion(add = 0.6)
  ) +
  labs(
    title = "Predicted functional impacts",
    x = "Number of variants",
    y = NULL,
    tag = "b"
  ) +
  guides(fill = guide_legend(nrow = 2)) +
  base_theme +
  theme(
    axis.text.y = element_blank(),
    axis.line.y = element_blank()
  )

# ==================================================
# 12. Panel c：结构变异热图
# ==================================================

p3 <- ggplot(
  sv_dat,
  aes(x = Type, y = Gene_ID)
) +
  geom_tile(
    aes(fill = Count),
    color = "white",
    linewidth = 0.3
  ) +
  geom_text(
    aes(
      label = ifelse(Count == 0, "", Count),
      color = Count > max(sv_dat$Count) / 2
    ),
    family = font,
    size = 2.8
  ) +
  scale_color_manual(
    values = c("FALSE" = "black", "TRUE" = "white"),
    guide = "none"
  ) +
  scale_fill_gradient(
    low = "#F2F2F2",
    high = "#B2182B",
    breaks = 0:max(sv_dat$Count)
  ) +
  scale_y_discrete(
    drop = FALSE,
    expand = expansion(add = 0.6)
  ) +
  labs(
    title = "Structural variants",
    x = "SV type",
    y = NULL,
    tag = "c"
  ) +
  base_theme +
  theme(
    axis.text.y = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank()
  )

# ==================================================
# 13. 拼接三个面板
# ==================================================

fig <- p1 + p2 + p3 +
  plot_layout(
    widths = c(1.3, 1.2, 0.65)
  )

# ==================================================
# 14. 输出高清图片
# ==================================================

ggsave(
  file.path(outdir, "Candidate37_variations.pdf"),
  fig,
  width = 240,
  height = 245,
  units = "mm",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  file.path(outdir, "Candidate37_variations.tiff"),
  fig,
  width = 240,
  height = 245,
  units = "mm",
  dpi = 600,
  compression = "lzw",
  type = "cairo",
  bg = "white"
)

ggsave(
  file.path(outdir, "Candidate37_variations.png"),
  fig,
  width = 240,
  height = 245,
  units = "mm",
  dpi = 600,
  type = "cairo",
  bg = "white"
)

cat("\nAll figures exported successfully.\n")

