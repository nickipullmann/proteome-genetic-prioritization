# =============================================================================
# steiger_v3.R  (final version, 2026-12-02; unchanged in content since 2026-12-01)
# Steiger directionality test for a list of genes, using the instruments each gene
# has in its final model (instruments removed as outliers are left out).
# Variance explained = sum of squared standardized effects over the gene's instruments.
# Z = (atanh(r_expression) - atanh(r_T2D)) / sqrt(1/(N_expression - 3) + 1/(N_T2D - 3)),
# with median sample sizes, two-sided P.
# Usage: Rscript twmr/steiger_v3.R <estimates.tsv from MR_v5.R> <gene list> <out.tsv> <genes dir> [<genes dir> ...]
# =============================================================================
a <- commandArgs(trailingOnly = TRUE)
v3 <- read.delim(a[1], stringsAsFactors = FALSE); genes <- readLines(a[2]); genes <- genes[nzchar(genes)]; dirs <- a[-(1:3)]
res <- list()
for (g in genes) {
  d <- dirs[file.exists(file.path(dirs, paste0(g, ".matrix")))][1]
  fc <- read.table(file.path(d, paste0(g, ".matrix")), header = TRUE, sep = " ", check.names = FALSE)
  nf <- read.table(file.path(d, paste0(g, ".n")), header = TRUE, sep = " ", check.names = FALSE)
  rem <- as.character(v3$snps_removed[v3$gene == g]); rem <- if (length(rem) == 0 || is.na(rem) || rem == "") character(0) else strsplit(rem, ";")[[1]]
  use <- fc[, 2] != 0 & !(fc[, 1] %in% rem)
  r2e <- sum(fc[use, 2]^2); r2t <- sum(fc[use, ncol(fc)]^2)
  Ne <- median(nf[use, 2]); Nt <- median(nf[use, ncol(nf)])
  z <- (atanh(sqrt(r2e)) - atanh(sqrt(r2t))) / sqrt(1/(Ne - 3) + 1/(Nt - 3)); p <- 2 * pnorm(abs(z), lower.tail = FALSE)
  res[[g]] <- data.frame(gene = g, n_instruments = sum(use), r2_expression = r2e, r2_T2D = r2t, ratio = r2e / r2t,
                         N_expression_median = Ne, N_T2D_median = Nt, steiger_Z = z, steiger_P = p,
                         direction_supported = ifelse(r2e > r2t & p < 0.05, "yes", "no"))
}
r <- do.call(rbind, res); write.table(r, a[3], sep = "\t", quote = FALSE, row.names = FALSE)
cat("genes:", nrow(r), "| direction supported:", sum(r$direction_supported == "yes"), "| minimum ratio:", signif(min(r$ratio), 3), "\n")
