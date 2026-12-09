#!/usr/bin/env Rscript
# Correlation analysis for Reviewer 1 comment 5 and Reviewer 2 comment 3.
# Input: one row per fruit, with columns:
# Genotype, Plant_ID, Fruit_ID, Fruit_Length, Fruit_Diameter, Fruit_Weight, Seed_Number
# Missing values are retained and handled by pairwise complete observations.
# Outputs overall, within-genotype, and (if Plant_ID is available) plant-mean correlations.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript 01_fruit_trait_correlations.R <phenotype.csv> <outdir>")
}
infile <- args[1]; outdir <- args[2]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

x <- read.csv(infile, check.names = FALSE, stringsAsFactors = FALSE)
required <- c("Genotype", "Fruit_Length", "Fruit_Diameter", "Fruit_Weight", "Seed_Number")
miss <- setdiff(required, names(x))
if (length(miss)) stop("Missing required columns: ", paste(miss, collapse = ", "))
traits <- c("Fruit_Length", "Fruit_Diameter", "Fruit_Weight", "Seed_Number")
for (nm in traits) x[[nm]] <- suppressWarnings(as.numeric(x[[nm]]))
x$Genotype <- trimws(as.character(x$Genotype))
x <- x[nzchar(x$Genotype), , drop = FALSE]
if (nrow(x) < 5) stop("Too few fruit records for correlation analysis")

pairs <- combn(traits, 2, simplify = FALSE)
cor_table <- function(dat, scope, method) {
  out <- lapply(pairs, function(p) {
    a <- dat[[p[1]]]; b <- dat[[p[2]]]
    ok <- is.finite(a) & is.finite(b)
    n <- sum(ok)
    if (n < 3 || length(unique(a[ok])) < 2 || length(unique(b[ok])) < 2) {
      return(data.frame(Scope = scope, Method = method, Trait1 = p[1], Trait2 = p[2],
                        N = n, Correlation = NA_real_, P_value = NA_real_))
    }
    z <- suppressWarnings(cor.test(a[ok], b[ok], method = method, exact = FALSE))
    data.frame(Scope = scope, Method = method, Trait1 = p[1], Trait2 = p[2],
               N = n, Correlation = unname(z$estimate), P_value = z$p.value)
  })
  do.call(rbind, out)
}

all_results <- list()
for (method in c("pearson", "spearman")) {
  all_results[[paste0("overall_", method)]] <- cor_table(x, "All_genotypes", method)
  for (g in sort(unique(x$Genotype))) {
    all_results[[paste(g, method, sep = "_")]] <- cor_table(x[x$Genotype == g, , drop = FALSE], g, method)
  }
}
res <- do.call(rbind, all_results)
# BH correction is performed separately within each Scope x Method family of six pairwise tests.
res$FDR <- NA_real_
for (key in unique(paste(res$Scope, res$Method, sep = "|"))) {
  ii <- which(paste(res$Scope, res$Method, sep = "|") == key & !is.na(res$P_value))
  if (length(ii)) res$FDR[ii] <- p.adjust(res$P_value[ii], method = "BH")
}
write.table(res, file.path(outdir, "fruit_trait_correlations_overall_and_by_genotype.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

# Plant-level means reduce pseudoreplication when multiple fruits come from the same plant.
if ("Plant_ID" %in% names(x) && any(nzchar(trimws(as.character(x$Plant_ID))))) {
  x$Plant_ID <- trimws(as.character(x$Plant_ID))
  x$Plant_ID[!nzchar(x$Plant_ID)] <- NA_character_
  xp <- aggregate(x[, traits, drop = FALSE],
                  by = list(Genotype = x$Genotype, Plant_ID = x$Plant_ID),
                  FUN = function(z) if (all(is.na(z))) NA_real_ else mean(z, na.rm = TRUE))
  xp <- xp[!is.na(xp$Plant_ID), , drop = FALSE]
  if (nrow(xp) >= 5) {
    pr <- do.call(rbind, lapply(c("pearson", "spearman"), function(method) cor_table(xp, "Plant_means_all_genotypes", method)))
    pr$FDR <- NA_real_
    for (method in unique(pr$Method)) {
      ii <- which(pr$Method == method & !is.na(pr$P_value))
      if (length(ii)) pr$FDR[ii] <- p.adjust(pr$P_value[ii], method = "BH")
    }
    write.table(xp, file.path(outdir, "plant_level_mean_traits.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    write.table(pr, file.path(outdir, "fruit_trait_correlations_plant_means.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  }
}

# Pairwise scatter plots, with one PDF page per trait pair.
pdf(file.path(outdir, "fruit_trait_correlation_scatterplots.pdf"), width = 7, height = 6)
cols <- grDevices::hcl.colors(length(unique(x$Genotype)), palette = "Dark 3")
names(cols) <- sort(unique(x$Genotype))
for (p in pairs) {
  ok <- is.finite(x[[p[1]]]) & is.finite(x[[p[2]]])
  plot(x[[p[1]]][ok], x[[p[2]]][ok], pch = 19,
       col = cols[x$Genotype[ok]], xlab = p[1], ylab = p[2],
       main = paste(p[1], "vs", p[2]))
  legend("topleft", legend = names(cols), col = cols, pch = 19, bty = "n", cex = 0.8)
}
dev.off()

writeLines(c(
  paste("Fruit records:", nrow(x)),
  paste("Genotypes:", paste(sort(unique(x$Genotype)), collapse = ", ")),
  "Methods: Pearson and Spearman correlations; pairwise complete observations.",
  "P values adjusted by Benjamini-Hochberg within each Scope x Method family.",
  "Plant-level mean correlations are additionally reported when Plant_ID is available.",
  "This analysis does not replace a mixed-effects model if fruit-level observations are clustered by plant."
), file.path(outdir, "README_correlation_analysis.txt"))
cat("Correlation analysis completed:", normalizePath(outdir), "\n")
