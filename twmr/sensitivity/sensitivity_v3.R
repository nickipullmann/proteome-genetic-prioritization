# =============================================================================
# sensitivity_v3.R  (2026-12-02)
# Estimates for one sensitivity variant. Uses the functions of MR_v5.R unchanged.
# To save time, the calibrated heterogeneity simulation is run only for genes that could reach
# significance: genes whose P value is below 1e-3 with 0, 1, 2 or 3 outlying instruments removed.
# Usage: Rscript twmr/sensitivity/sensitivity_v3.R <LD panel N> <genes dir> <out.tsv>     (TWMR_JOBS = cores)
# =============================================================================
a <- commandArgs(trailingOnly = TRUE)
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(here, "..", "MR_v5.R"))
PANEL_N <- as.integer(a[1]); RefN <- as.numeric(a[1]); d <- a[2]; jobs <- as.integer(Sys.getenv("TWMR_JOBS", "8"))
genes <- sub("\\.matrix$", "", list.files(d, pattern = "\\.matrix$"))
het_cal_real <- het_cal
screen <- function(g) {                                   # smallest P over 0..3 forced removals, no simulation
  best <- NA
  for (m in 0:3) {
    calls <- 0
    het_cal <<- function(...) { calls <<- calls + 1; c(if (calls <= m) 0 else 1, NA, NA) }
    r <- tryCatch(run_gene(d, g, RefN), error = function(e) NULL)
    if (!is.null(r) && !is.na(r$P)) best <- min(best, r$P, na.rm = TRUE)
  }
  best
}
t0 <- Sys.time()
pmin_ <- unlist(parallel::mclapply(genes, screen, mc.cores = jobs, mc.preschedule = TRUE))
cand <- genes[!is.na(pmin_) & pmin_ < 1e-3]
cat(sprintf("models: %d | candidates (P < 1e-3 at some stage): %d | screen %.1f min\n", length(genes), length(cand), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
het_cal <- het_cal_real
seed_of <- function(g) sum(utf8ToInt(g) * seq_along(utf8ToInt(g))) %% 2147483647
one <- function(g) { set.seed(seed_of(g)); het_cal <<- het_cal_real
  as.data.frame(tryCatch(run_gene(d, g, RefN), error = function(e) list(gene = g, status = paste("error:", conditionMessage(e)))), stringsAsFactors = FALSE) }
res <- parallel::mclapply(cand, one, mc.cores = jobs, mc.preschedule = FALSE)
bad <- vapply(res, function(x) !is.data.frame(x), logical(1)); if (any(bad)) res[bad] <- lapply(cand[bad], one)
cols <- names(res[[which.max(vapply(res, ncol, integer(1)))]])
res <- lapply(res, function(x) { for (cc in setdiff(cols, names(x))) x[[cc]] <- NA; x[, cols] })
r <- do.call(rbind, res); r <- r[order(r$gene), ]; write.table(r, a[3], sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("written: %s (%d genes, %.1f min total)\n", a[3], nrow(r), as.numeric(difftime(Sys.time(), t0, units = "mins")))); print(table(r$status))
