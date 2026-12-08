# =============================================================================
# MR_v5.R  (TWMR estimator; final version, 2026-12-02)
#
# Usage: Rscript twmr/MR_v5.R <LD panel N> <out.tsv> <genes dir> [<genes dir> ...]
#        optional environment settings: TWMR_JOBS (cores, default 8), TWMR_HET_REPS (default 500)
# Reads <gene>.matrix, <gene>.n, <gene>.ld written by twmr_v3.py. Nothing in those folders is changed.
#
# Estimate: Porcu et al. 2019, equation 2, alpha = (E'C^-1 E)^-1 E'C^-1 G, no regularization;
#   standard error by the delta method. (alpha_reg, SE_reg, P_reg: with the regularization of
#   Porcu's released code, for reference only.)
# Genes that cannot be told apart with the instruments at hand: if the focal gene is involved
#   it is untestable; otherwise the redundant neighboring genes are removed (focal estimate unchanged).
# Heterogeneity: Cochran's Q around the estimate. When P < 1e-4 the instrument with the largest
#   standardized deviation is removed and the gene re-estimated, up to 3 times; genes still
#   heterogeneous are discarded (Porcu et al.).
# NEW in version 5: the heterogeneity P value is calibrated for the size of the LD panel.
#   With a small panel (503 people) the LD matrix is noisy, and in models with many instruments
#   the standard chi-square P value flags far too often (validation: het_calib, 2026-12-02).
#   For each gene, Q is therefore simulated under no heterogeneity: effects are drawn around the
#   fitted model with the gene's LD matrix as the truth, and each replicate is analyzed with an LD
#   matrix re-estimated from <LD panel N> simulated people. A scaled chi-square is fitted to the
#   simulated Q values (matching mean and variance) and gives P_het (calibrated).
#   P_het_standard is the uncalibrated chi-square P value, kept for reference.
# =============================================================================
R2_GENE <- 0.4; MIN_SHARED <- 3; P_HET_CUT <- 1e-4; MAX_ITER <- 3
# Models built by twmr_v3.py already went through the gene-correlation filter, so it is off here.
GENE_FILTER <- identical(Sys.getenv("TWMR_GENE_FILTER", "off"), "on")
HET_REPS <- as.integer(Sys.getenv("TWMR_HET_REPS", "500")); PANEL_N <- NA
alpha_only <- function(beta, gamma, C) { Ci <- solve(C); as.vector(solve(t(beta) %*% Ci %*% beta, t(beta) %*% Ci %*% gamma)) }
# Calibrated heterogeneity P value (see header). Returns c(P, scale, df) of the fitted scaled chi-square.
het_cal <- function(beta, gamma, C, Neq, Ngw, alpha, Q, reps = HET_REPS, panel = PANEL_N) {
  n <- nrow(beta); k <- ncol(beta); if (n - k <= 0 || is.na(Q)) return(c(NA, NA, NA))
  L <- tryCatch(t(chol(C)), error = function(e) { ev <- eigen(C, symmetric = TRUE); ev$vectors %*% diag(sqrt(pmax(ev$values, 1e-8)), n) })
  mask <- beta != 0; mu <- as.vector(beta %*% alpha)
  qs <- vapply(seq_len(reps), function(r) tryCatch({
    Bh <- beta + (L %*% matrix(rnorm(n * k), n, k)) / sqrt(Neq); Bh[!mask] <- 0
    gh <- mu + as.vector(L %*% rnorm(n)) / sqrt(Ngw)
    Ch <- cor(matrix(rnorm(panel * n), panel, n) %*% t(L))
    het(Bh, gh, Ch, Neq, Ngw, alpha_only(Bh, gh, Ch))$Q }, error = function(e) NA_real_), numeric(1))
  qs <- qs[is.finite(qs)]; if (length(qs) < reps / 2) return(c(NA, NA, NA))
  m <- mean(qs); v <- var(qs); sc <- v / (2 * m); df <- 2 * m^2 / v
  c(pchisq(Q / sc, df, lower.tail = FALSE), sc, df)
}

fit <- function(beta, gamma, C, Neq, Ngw, RefN = NA) {
  n <- nrow(beta); k <- ncol(beta)
  Ci <- solve(C); S <- t(beta) %*% Ci %*% beta
  H <- if (is.na(RefN)) S else (1 - 1/sqrt(RefN)) * S + (1/sqrt(RefN)) * diag(k)
  Gi <- solve(H)
  alpha <- as.vector(Gi %*% (t(beta) %*% Ci %*% gamma))
  dg <- Gi %*% t(beta) %*% Ci
  dG <- (Gi %x% (t(gamma) %*% Ci %*% ((beta %*% Gi %*% t(beta)) %*% Ci + diag(n)))) +
        ((-t(gamma) %*% Ci %*% beta %*% Gi) %x% (Gi %*% t(beta) %*% Ci))
  J <- cbind(dG, dg)
  SEs <- c(1/sqrt(as.vector(Neq)), 1/sqrt(Ngw))
  Sigma <- (SEs %*% t(SEs)) * (diag(k + 1) %x% C)
  se <- sqrt((J %*% Sigma %*% t(J))[1, 1])
  list(alpha = alpha, se = se, p = 2 * pnorm(abs(alpha[1] / se), lower.tail = FALSE))
}
het <- function(beta, gamma, C, Neq, Ngw, alpha) {
  n <- nrow(beta); k <- ncol(beta)
  dn <- function(v) diag(as.numeric(v), nrow = length(v))
  d <- as.vector(gamma - beta %*% alpha)
  Vd <- dn(1/sqrt(Ngw)) %*% C %*% dn(1/sqrt(Ngw))
  for (j in seq_len(k)) Vd <- Vd + alpha[j]^2 * dn(1/sqrt(Neq[, j])) %*% C %*% dn(1/sqrt(Neq[, j]))
  Q <- as.numeric(t(d) %*% solve(Vd) %*% d); df <- n - k
  list(Q = Q, df = df, p = if (df > 0) pchisq(Q, df, lower.tail = FALSE) else NA, z = d / sqrt(diag(Vd)))
}
gene_r2 <- function(beta, Neq, a, b) {
  sh <- beta[, a] != 0 & beta[, b] != 0
  if (sum(sh) < MIN_SHARED) return(NA)
  r <- suppressWarnings(cor(beta[sh, a] * sqrt(Neq[sh, a]), beta[sh, b] * sqrt(Neq[sh, b])))
  if (is.na(r)) NA else r^2
}

run_gene <- function(dir, gene, RefN) {
  out <- list(gene = gene, alpha = NA, SE = NA, P = NA, Nsnps = NA, Ngene = NA, Q = NA, df = NA, P_het = NA, P_het_standard = NA,
              alpha_reg = NA, SE_reg = NA, P_reg = NA, Nsnps_start = NA, Ngene_start = NA,
              genes_dropped = "", genes_collinear = "", snps_removed = "", Q_start = NA, P_het_start = NA, P_het_standard_start = NA, status = "ok")
  fc <- read.table(file.path(dir, paste0(gene, ".matrix")), header = TRUE, sep = " ", check.names = FALSE)
  nf <- read.table(file.path(dir, paste0(gene, ".n")), header = TRUE, sep = " ", check.names = FALSE)
  if (!identical(as.character(fc[, 1]), as.character(nf[, 1]))) { out$status <- "error: .matrix and .n SNP order differ"; return(out) }
  snps <- as.character(fc[, 1]); gn <- colnames(fc)[2:(ncol(fc) - 1)]
  beta <- as.matrix(fc[, 2:(ncol(fc) - 1), drop = FALSE]); Neq <- as.matrix(nf[, 2:(ncol(nf) - 1), drop = FALSE])
  gamma <- as.numeric(fc[, ncol(fc)]); Ngw <- as.numeric(nf[, ncol(nf)])
  C <- read.table(file.path(dir, paste0(gene, ".ld")), header = FALSE, sep = " ")
  C <- as.matrix(C[, 1:nrow(C), drop = FALSE])
  if (nrow(C) != nrow(beta)) { out$status <- "error: LD matrix size"; return(out) }
  if (all(beta[, 1] == 0)) { out$status <- "untestable: focal gene has no instrument"; return(out) }
  keep <- colSums(abs(beta)) != 0
  beta <- beta[, keep, drop = FALSE]; Neq <- Neq[, keep, drop = FALSE]; gn <- gn[keep]
  out$Nsnps_start <- nrow(beta); out$Ngene_start <- ncol(beta)

  # 1. gene-correlation filter (the focal gene, column 1, is always kept)
  kept <- 1; dropped <- character(0)
  for (j in seq_len(ncol(beta))[-1]) {
    if (!GENE_FILTER) { kept <- c(kept, j); next }
    r <- sapply(kept, function(a) gene_r2(beta, Neq, a, j))
    if (any(r >= R2_GENE, na.rm = TRUE)) dropped <- c(dropped, gn[j]) else kept <- c(kept, j)
  }
  beta <- beta[, kept, drop = FALSE]; Neq <- Neq[, kept, drop = FALSE]; gn <- gn[kept]
  out$genes_dropped <- paste(dropped, collapse = ";")
  rows <- rowSums(abs(beta)) != 0          # instruments that served only the removed genes
  sub <- function(r) { beta <<- beta[r, , drop = FALSE]; Neq <<- Neq[r, , drop = FALSE]; gamma <<- gamma[r]; Ngw <<- Ngw[r]; C <<- C[r, r, drop = FALSE]; snps <<- snps[r] }
  sub(rows)

  removed <- character(0); collinear <- character(0)
  for (it in 0:MAX_ITER) {
    kc <- colSums(abs(beta)) != 0
    if (!kc[1]) { out$status <- "untestable: focal gene lost its instruments"; break }
    beta <- beta[, kc, drop = FALSE]; Neq <- Neq[, kc, drop = FALSE]; gn <- gn[kc]
    # Genes whose effects cannot be told apart with the instruments at hand (for example two
    # neighboring genes whose only instrument is the same SNP) make the model unsolvable.
    # If the focal gene is one of them, it is untestable. Otherwise the redundant neighboring
    # genes are removed; this leaves the focal gene's estimate unchanged, because the remaining
    # genes explain exactly the same part of the instruments' effects.
    if (ncol(beta) > 1) {
      q <- qr(beta); rk_all <- q$rank
      if (rk_all < ncol(beta)) {
        if (qr(beta[, -1, drop = FALSE])$rank == rk_all) { out$Nsnps <- nrow(beta); out$Ngene <- ncol(beta); out$status <- "untestable: focal gene cannot be separated from a neighboring gene"; out$alpha <- NA; out$SE <- NA; out$P <- NA; out$Q <- NA; out$df <- NA; out$P_het <- NA; out$P_het_standard <- NA; break }
        red <- q$pivot[(rk_all + 1):ncol(beta)]
        collinear <- c(collinear, gn[red])
        beta <- beta[, -red, drop = FALSE]; Neq <- Neq[, -red, drop = FALSE]; gn <- gn[-red]
      }
    }
    n <- nrow(beta); k <- ncol(beta)
    out$Nsnps <- n; out$Ngene <- k
    if (n < k) { out$status <- "untestable: fewer instruments than genes"; out$alpha <- NA; out$SE <- NA; out$P <- NA; out$Q <- NA; out$df <- NA; out$P_het <- NA; out$P_het_standard <- NA; break }
    f <- tryCatch(fit(beta, gamma, C, Neq, Ngw), error = function(e) NULL)
    if (is.null(f) || !is.finite(f$se)) { out$status <- "error: model could not be solved"; break }
    h <- het(beta, gamma, C, Neq, Ngw, f$alpha)
    pstd <- h$p; h$p <- het_cal(beta, gamma, C, Neq, Ngw, f$alpha, h$Q)[1]
    out$alpha <- f$alpha[1]; out$SE <- f$se; out$P <- f$p; out$Q <- h$Q; out$df <- h$df; out$P_het <- h$p; out$P_het_standard <- pstd
    if (it == 0) { out$Q_start <- h$Q; out$P_het_start <- h$p; out$P_het_standard_start <- pstd }
    if (is.na(h$p) || h$p >= P_HET_CUT) break
    if (it == MAX_ITER) { out$status <- "heterogeneity persists after outlier removal"; break }
    worst <- which.max(abs(h$z)); removed <- c(removed, snps[worst]); sub(-worst)
  }
  out$snps_removed <- paste(removed, collapse = ";")
  out$genes_collinear <- paste(unique(collinear), collapse = ";")
  if (!is.na(out$alpha)) {
    fr <- tryCatch(fit(beta, gamma, C, Neq, Ngw, RefN), error = function(e) NULL)
    if (!is.null(fr)) { out$alpha_reg <- fr$alpha[1]; out$SE_reg <- fr$se; out$P_reg <- fr$p }
  }
  out
}

if (sys.nframe() == 0) {
  a <- commandArgs(trailingOnly = TRUE)
  if (length(a) < 3) stop("usage: Rscript MR_v5.R <LD panel N> <out.tsv> <genes dir> [<genes dir> ...]")
  RefN <- as.numeric(a[1]); PANEL_N <- as.integer(a[1]); jobs <- as.integer(Sys.getenv("TWMR_JOBS", "8"))
  todo <- do.call(rbind, lapply(a[-(1:2)], function(d) { g <- sub("\\.matrix$", "", list.files(d, pattern = "\\.matrix$")); data.frame(d = rep(d, length(g)), g = g, stringsAsFactors = FALSE) }))
  seed_of <- function(g) sum(utf8ToInt(g) * seq_along(utf8ToInt(g))) %% 2147483647        # same random numbers for a gene on every run
  one <- function(i) { g <- todo$g[i]; set.seed(seed_of(g))
    as.data.frame(tryCatch(run_gene(todo$d[i], g, RefN), error = function(e) list(gene = g, status = paste("error:", conditionMessage(e)))), stringsAsFactors = FALSE) }
  cat("genes:", nrow(todo), "| cores:", jobs, "| simulations per heterogeneity test:", HET_REPS, "\n")
  ord <- sample(nrow(todo)); chunks <- split(ord, ceiling(seq_along(ord) / 200)); res <- list(); t0 <- Sys.time()
  for (ci in seq_along(chunks)) {
    r <- parallel::mclapply(chunks[[ci]], one, mc.cores = jobs, mc.preschedule = FALSE)
    bad <- vapply(r, function(x) !is.data.frame(x), logical(1)); if (any(bad)) r[bad] <- lapply(chunks[[ci]][bad], one)
    res <- c(res, r); cat(sprintf("[%s] %d of %d genes (%.0f min)\n", format(Sys.time(), "%H:%M:%S"), length(res), nrow(todo), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  cols <- names(res[[which.max(vapply(res, ncol, integer(1)))]])
  res <- lapply(res, function(x) { for (cc in setdiff(cols, names(x))) x[[cc]] <- NA; x[, cols] })
  r <- do.call(rbind, res); r <- r[order(r$gene), ]; write.table(r, a[2], sep = "\t", quote = FALSE, row.names = FALSE)
  cat("genes:", nrow(r), "\n"); print(table(r$status))
}
