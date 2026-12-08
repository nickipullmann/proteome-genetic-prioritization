# =============================================================================
# instrument_strength.R  (2026-12-07)
#
# Usage: Rscript twmr/instrument_strength.R <run folder> [<MVMR library path>]
#   e.g. Rscript twmr/instrument_strength.R runs/t2d_final_20261202_r2
# Writes <run folder>/results/supp_instrument_strength.csv. Reads the per-gene model files
# (<gene>.matrix, .n, .ld) and results/{significant_genes.txt, estimates.tsv, gene_table.tsv};
# nothing in the run folder is changed.
#
# Final instrument set: as in MR_v5.R, i.e. the model file minus genes with no instrument,
# minus the SNPs in snps_removed (outlier removal), minus genes left without an instrument,
# minus the genes in genes_collinear. The resulting numbers of SNPs and genes are checked
# against Nsnps and Ngene in estimates.tsv.
#
# (1) Per-instrument F for the focal gene, over the SNPs with a non-zero effect on it.
#     The matrix holds standardized effects b = z / sqrt(N + z^2), so z^2 = N b^2 / (1 - b^2);
#     F = z^2, with N the SNP's eQTLGen sample size from the .n file.
# (2) Conditional F (Sanderson et al. 2021, Stat Med 40:2440; as in MVMR::strength_mvmr) for the
#     focal gene j in its multi-gene model, over all L SNPs in the model:
#       delta = OLS regression of b_j on the other genes' b (no intercept), as in strength_mvmr;
#       d = b_j - B_-j delta;  V = S_j C S_j + sum_k delta_k^2 S_k C S_k,  S_k = diag(se_k);
#       F_cond = d' V^-1 d / (L - (K - 1)).
#     C is the LD matrix of the instruments (.ld). With C = I this is exactly strength_mvmr.
#     se_k = sqrt((1 - b^2) / N) (the SE of a standardized effect; 1/sqrt(N) where b = 0).
#     Covariance between a SNP's effects on different genes is taken as 0 (strength_mvmr's
#     default, gencov = 0; also the assumption of the TWMR standard error in MR_v5.R).
#     For single-gene models there is nothing to condition on: conditional_F is the mean
#     per-instrument F (column 1), as Sanderson's statistic without LD reduces to it.
#     delta is not re-chosen to minimize the LD-aware Q: as delta grows, V grows with it and Q
#     tends to the strength of a weak neighboring gene, so the minimum is not a measure for gene j.
# Cross-check: if a library with the MVMR package is given, strength_mvmr is compared with this
#     implementation run with C = I, on the first two multi-gene models.
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: Rscript instrument_strength.R <run folder> [<MVMR library path>]")
run <- args[1]; mvmr_lib <- if (length(args) >= 2) args[2] else NA
gdir <- file.path(run, "genes"); rdir <- file.path(run, "results")

sig <- readLines(file.path(rdir, "significant_genes.txt")); sig <- sig[nzchar(sig)]
est <- read.delim(file.path(rdir, "estimates.tsv"), colClasses = "character")
tab <- read.delim(file.path(rdir, "gene_table.tsv"), colClasses = "character")
splt <- function(x) if (is.na(x) || !nzchar(x)) character(0) else strsplit(x, ";")[[1]]

# Final instrument set of one gene (mirrors run_gene in MR_v5.R)
load_model <- function(gene) {
  fc <- read.table(file.path(gdir, paste0(gene, ".matrix")), header = TRUE, sep = " ", check.names = FALSE)
  nf <- read.table(file.path(gdir, paste0(gene, ".n")), header = TRUE, sep = " ", check.names = FALSE)
  stopifnot(identical(as.character(fc[, 1]), as.character(nf[, 1])))
  snps <- as.character(fc[, 1])
  B <- as.matrix(fc[, 2:(ncol(fc) - 1), drop = FALSE]); N <- as.matrix(nf[, 2:(ncol(nf) - 1), drop = FALSE])
  stopifnot(identical(colnames(B), colnames(N)), colnames(B)[1] == gene)
  C <- as.matrix(read.table(file.path(gdir, paste0(gene, ".ld")), header = FALSE, sep = " "))
  C <- C[, seq_len(nrow(C)), drop = FALSE]; stopifnot(nrow(C) == nrow(B))
  e <- est[est$gene == gene, ]; stopifnot(nrow(e) == 1)
  dropcols <- function(keep) { B <<- B[, keep, drop = FALSE]; N <<- N[, keep, drop = FALSE] }
  dropcols(colSums(abs(B)) != 0)
  dropcols(!colnames(B) %in% splt(e$genes_dropped))
  rm_snp <- splt(e$snps_removed); stopifnot(all(rm_snp %in% snps))
  r <- !snps %in% rm_snp & rowSums(abs(B)) != 0
  B <- B[r, , drop = FALSE]; N <- N[r, , drop = FALSE]; C <- C[r, r, drop = FALSE]; snps <- snps[r]
  dropcols(colSums(abs(B)) != 0)
  dropcols(!colnames(B) %in% splt(e$genes_collinear))
  stopifnot(colnames(B)[1] == gene)
  if (nrow(B) != as.integer(e$Nsnps) || ncol(B) != as.integer(e$Ngene))
    stop(sprintf("%s: final set %d SNPs x %d genes, estimates.tsv says %s x %s", gene, nrow(B), ncol(B), e$Nsnps, e$Ngene))
  rownames(B) <- snps
  list(B = B, N = N, SE = sqrt((1 - B^2) / N), C = C)
}

# Conditional F for column j (delta by OLS, as in strength_mvmr).
cond_F <- function(B, SE, C, j = 1) {
  L <- nrow(B); K <- ncol(B)
  if (K < 2) stop("conditional F needs at least two exposures")
  y <- B[, j]; X <- B[, -j, drop = FALSE]
  Q <- function(dl) {
    V <- (SE[, j] %o% SE[, j]) * C
    for (k in seq_len(K - 1)) V <- V + dl[k]^2 * (SE[, -j, drop = FALSE][, k] %o% SE[, -j, drop = FALSE][, k]) * C
    d <- y - as.vector(X %*% dl)
    as.numeric(crossprod(d, solve(V, d)))
  }
  dl <- as.vector(coef(lm(y ~ -1 + X)))
  Q(dl) / (L - (K - 1))
}

res <- do.call(rbind, lapply(sig, function(g) {
  m <- load_model(g)
  foc <- m$B[, 1] != 0
  Fi <- (m$N[foc, 1] * m$B[foc, 1]^2) / (1 - m$B[foc, 1]^2)
  K <- ncol(m$B)
  cf <- if (K == 1) mean(Fi) else cond_F(m$B, m$SE, m$C)
  tg <- tab[tab$gene == g, ]
  data.frame(gene = g, symbol = tg$symbol, direction = tg$direction, n_instruments = sum(foc),
             n_genes_in_model = K, mean_F = mean(Fi), median_F = median(Fi), min_F = min(Fi),
             n_F_below_10 = sum(Fi < 10), conditional_F = cf,
             n_snps_in_model = nrow(m$B), stringsAsFactors = FALSE)
}))

out_cols <- c("gene", "symbol", "direction", "n_instruments", "n_genes_in_model", "mean_F", "median_F",
              "min_F", "n_F_below_10", "conditional_F")
out <- res[, out_cols]
for (cc in c("mean_F", "median_F", "min_F", "conditional_F")) out[[cc]] <- signif(out[[cc]], 4)
write.csv(out, file.path(rdir, "supp_instrument_strength.csv"), row.names = FALSE, quote = FALSE)

options(width = 200)
cat("Instrument strength for", nrow(res), "significant genes\n")
print(transform(res, mean_F = round(mean_F, 1), median_F = round(median_F, 1), min_F = round(min_F, 1),
                conditional_F = round(conditional_F, 1)), row.names = FALSE)
cat("\nSingle-gene models (conditional_F = mean per-instrument F):", paste(res$symbol[res$n_genes_in_model == 1], collapse = ", "), "\n")
weak <- res[res$conditional_F < 10, ]
cat("Conditional F < 10:", if (nrow(weak)) paste(weak$symbol, collapse = ", ") else "none", "\n")

# Cross-check against MVMR::strength_mvmr (no LD), on the first two multi-gene models
if (!is.na(mvmr_lib)) {
  .libPaths(c(mvmr_lib, .libPaths())); suppressPackageStartupMessages(library(MVMR))
  cat("\nCross-check with MVMR", as.character(packageVersion("MVMR")), "strength_mvmr (C = I, all exposures):\n")
  for (g in head(res$gene[res$n_genes_in_model > 1], 2)) {
    m <- load_model(g); K <- ncol(m$B)
    fm <- format_mvmr(BXGs = m$B, BYG = rep(0, nrow(m$B)), seBXGs = m$SE, seBYG = rep(1, nrow(m$B)), RSID = rownames(m$B))
    invisible(capture.output(x <- suppressWarnings(strength_mvmr(fm, gencov = 0))))
    pk <- as.numeric(x[1, ])
    own <- sapply(seq_len(K), function(j) cond_F(m$B, m$SE, diag(nrow(m$B)), j))
    cat(sprintf("  %s (%d genes): max relative difference %.2e\n", g, K, max(abs(pk - own) / abs(pk))))
    print(rbind(MVMR = pk, own = own))
  }
}
