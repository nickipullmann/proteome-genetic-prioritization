# =============================================================================
# check_gene_mr.R  (final version, 2026-12-02)
# Independent check of one gene's TWMR result with a standard, separately written MR package
# (MendelianRandomization, Burgess & Yavorska). It reads the gene's model files and re-estimates
# the effect with the package's own methods. Nothing here uses the TWMR estimator code.
# Usage: Rscript twmr/check_gene_mr.R <genes dir> <Ensembl ID> <estimates file> <out.tsv>
# =============================================================================
suppressPackageStartupMessages(library(MendelianRandomization))
a <- commandArgs(trailingOnly = TRUE); d <- a[1]; g <- a[2]
est <- read.delim(a[3], stringsAsFactors = FALSE); e <- est[est$gene == g, ]
fc <- read.table(file.path(d, paste0(g, ".matrix")), header = TRUE, sep = " ", check.names = FALSE)
nf <- read.table(file.path(d, paste0(g, ".n")), header = TRUE, sep = " ", check.names = FALSE)
C <- as.matrix(read.table(file.path(d, paste0(g, ".ld")), header = FALSE, sep = " ")); C <- C[, 1:nrow(C), drop = FALSE]
rem <- if (is.na(e$snps_removed) || e$snps_removed == "") character(0) else strsplit(e$snps_removed, ";")[[1]]
keep <- !(fc[, 1] %in% rem)
snps <- as.character(fc[keep, 1]); k <- ncol(fc) - 2
B <- as.matrix(fc[keep, 2:(k + 1), drop = FALSE]); N <- as.matrix(nf[keep, 2:(k + 1), drop = FALSE])
by <- fc[keep, k + 2]; byse <- 1 / sqrt(nf[keep, k + 2]); C <- C[keep, keep, drop = FALSE]
colnames(C) <- rownames(C) <- snps
res <- data.frame(method = sprintf("TWMR (our pipeline): %d instruments, %d genes", e$Nsnps, e$Ngene), instruments = e$Nsnps,
                  estimate = e$alpha, SE = e$SE, P = e$P, note = "", stringsAsFactors = FALSE)
add <- function(method, n, f) {
  r <- tryCatch(f(), error = function(x) list(est = NA, se = NA, p = NA, note = paste("error:", conditionMessage(x))))
  res[nrow(res) + 1, ] <<- list(method, n, r$est, r$se, r$p, if (is.null(r$note)) "" else r$note)
}
# --- the gene alone, using only its own instruments
f1 <- B[, 1] != 0; C1 <- C[f1, f1, drop = FALSE]
o1 <- mr_input(bx = B[f1, 1], bxse = 1 / sqrt(N[f1, 1]), by = by[f1], byse = byse[f1], correlation = C1, snps = snps[f1])
add("Single gene, inverse-variance weighted, LD-aware (fixed effects)", sum(f1), function() { m <- mr_ivw(o1, model = "fixed", correl = TRUE); list(est = m@Estimate, se = m@StdError, p = m@Pvalue) })
add("Single gene, inverse-variance weighted, LD-aware (random effects)", sum(f1), function() { m <- mr_ivw(o1, model = "random", correl = TRUE); list(est = m@Estimate, se = m@StdError, p = m@Pvalue, note = sprintf("heterogeneity Q = %.1f, P = %.3g", m@Heter.Stat[1], m@Heter.Stat[2])) })
add("Single gene, MR-Egger, LD-aware (slope)", sum(f1), function() { m <- mr_egger(o1, correl = TRUE); list(est = m@Estimate, se = m@StdError.Est, p = m@Pvalue.Est, note = sprintf("intercept = %.3g, P = %.3g (tests directional pleiotropy)", m@Intercept, m@Pvalue.Int)) })
o1i <- mr_input(bx = B[f1, 1], bxse = 1 / sqrt(N[f1, 1]), by = by[f1], byse = byse[f1], snps = snps[f1])
add("Single gene, weighted median (treats instruments as independent)", sum(f1), function() { set.seed(1); m <- mr_median(o1i, weighting = "weighted", iterations = 10000); list(est = m@Estimate, se = m@StdError, p = m@Pvalue) })
# --- the gene together with its neighboring genes (same model as TWMR)
if (k > 1) {
  om <- mr_mvinput(bx = B, bxse = 1 / sqrt(N), by = by, byse = byse, correlation = C, exposure = colnames(B), snps = snps)
  add("With neighboring genes, multivariable inverse-variance weighted, LD-aware (fixed effects)", nrow(B), function() { m <- mr_mvivw(om, model = "fixed", correl = TRUE); list(est = m@Estimate[1], se = m@StdError[1], p = m@Pvalue[1]) })
  add("With neighboring genes, multivariable inverse-variance weighted, LD-aware (random effects)", nrow(B), function() { m <- mr_mvivw(om, model = "random", correl = TRUE); list(est = m@Estimate[1], se = m@StdError[1], p = m@Pvalue[1]) })
}
write.table(res, a[4], sep = "\t", quote = FALSE, row.names = FALSE)
cat("Gene:", g, "| package version:", as.character(packageVersion("MendelianRandomization")), "\n\n")
res$estimate <- signif(res$estimate, 3); res$SE <- signif(res$SE, 3); res$P <- signif(res$P, 3)
print(res, row.names = FALSE, right = FALSE)
