# GSE165816 foot skin: (1) specificity of the HSD17B12 DFU-vs-healthy decrease against expression-
# matched genes; (2) HSD17B12 comparison adjusted for 10x chemistry (V2 vs V3).
#
# Whole-skin pseudobulk (all deposited cells, as in GSE165816_footskin_pseudobulk_HSD17B12_ARG1.R):
# per sample then per donor; CPM over all genes of the union matrix.
#
# (1) Specificity. Eligible genes: present as a row in all 33 foot-skin matrices (like HSD17B12) and with
#     healthy-donor median CPM within 0.8-1.25x that of HSD17B12. 200 drawn at random (seed 1).
#     Per gene: log2FC = mean_donors log2(CPM+1) [group] - mean_donors log2(CPM+1) [Healthy], for
#     DFU healer and DFU non-healer. HSD17B12's percentile = % of the 200 genes with log2FC <= HSD17B12's
#     (low = more negative than most). Also reported against all eligible genes.
# (2) Chemistry. Per sample from GSE165816_footskin_chemistry.R. Donor covariate v3 = share of the
#     donor's UMIs from V3 samples (0, 1, or in between for the two donors with one sample of each).
#     Model per gene: lm(log2(CPM+1) ~ group + v3), healthy = reference. Adjusted log2FC = group
#     coefficient. Also: V3-only and V2-only stratified comparisons, and the within-donor V2-vs-V3
#     difference for H_06 (G10 V2 / G24 V3) and DFU-H_01 (G4 V2 / G23 V3).
#
# Usage: Rscript GSE165816_footskin_HSD17B12_specificity_chemistry.R   (after the chemistry and
#        step-1 clustering scripts)

suppressPackageStartupMessages({ library(data.table); library(Matrix); library(SeuratObject); library(ggplot2) })
set.seed(1)
GENE <- "HSD17B12"; N_RAND <- 200; BAND <- c(0.8, 1.25)
groups <- c("Healthy", "Diabetic (no DFU)", "DFU healer", "DFU non-healer")

chem <- fread("GSE165816_footskin_chemistry_per_sample.csv")
stopifnot(all(chem$chemistry %in% c("V2", "V3")))
samp <- fread("GSE165816_sample_table.csv")[tissue == "Foot skin"]

# ---- per-sample pseudobulk, all genes --------------------------------------
obj <- readRDS(file.path("GSE165816_data", "footskin_seurat_step1.rds"))
counts <- LayerData(obj, assay = "RNA", layer = "counts")
sid <- factor(obj$sample_id, levels = samp$sample_id)
ind <- sparseMatrix(i = seq_along(sid), j = as.integer(sid), x = 1, dims = c(length(sid), nlevels(sid)),
                    dimnames = list(NULL, levels(sid)))
S <- as.matrix(counts %*% ind)          # genes x samples
rm(counts, obj); invisible(gc())

# genes present as a row in every sample's matrix
present <- Reduce(intersect, lapply(samp$file, function(f)
  fread(cmd = paste("gzip -dc", shQuote(file.path("GSE165816_data", "raw_counts", f))), skip = 1,
        header = FALSE, select = 1, showProgress = FALSE)[[1]]))
stopifnot(GENE %in% present)

# ---- donor pseudobulk + chemistry covariate ---------------------------------
sm <- merge(samp[, .(sample_id, donor, group)], chem[, .(sample_id, chemistry)], by = "sample_id")
sm <- sm[match(colnames(S), sample_id)]
dons <- unique(sm[, .(donor, group)])[, group := factor(group, groups)][order(group, donor)]
D <- sapply(dons$donor, function(d) rowSums(S[, sm$donor == d, drop = FALSE]))
lib <- colSums(D)
CPM <- t(t(D) / lib * 1e6)
v3 <- sapply(dons$donor, function(d) { k <- sm$donor == d; sum(colSums(S[, k, drop = FALSE])[sm$chemistry[k] == "V3"]) / sum(S[, k]) })
dons[, v3_share := round(v3, 3)]
L <- log2(CPM + 1)
grp <- dons$group

# ---- per-gene donor-level fold changes (raw and chemistry-adjusted) --------
gene_fc <- function(genes) {
  X <- L[genes, , drop = FALSE]
  mH <- rowMeans(X[, grp == "Healthy", drop = FALSE])
  raw <- data.table(gene = genes,
    healthy_median_CPM = apply(CPM[genes, grp == "Healthy", drop = FALSE], 1, median),
    log2FC_healer = rowMeans(X[, grp == "DFU healer", drop = FALSE]) - mH,
    log2FC_nonhealer = rowMeans(X[, grp == "DFU non-healer", drop = FALSE]) - mH)
  des <- model.matrix(~ grp + v3)
  fit <- lm.fit(des, t(X))
  co <- fit$coefficients
  raw[, `:=`(adj_log2FC_healer = co["grpDFU healer", ], adj_log2FC_nonhealer = co["grpDFU non-healer", ],
             chem_effect_V3_vs_V2 = co["v3", ])]
  raw
}

ref <- median(CPM[GENE, grp == "Healthy"])
hmed <- apply(CPM[present, grp == "Healthy", drop = FALSE], 1, median)
eligible <- setdiff(present[hmed >= BAND[1] * ref & hmed <= BAND[2] * ref], GENE)
cat("HSD17B12 healthy median CPM:", round(ref, 1), "| eligible matched genes:", length(eligible), "\n")
rand <- sample(eligible, min(N_RAND, length(eligible)))

fc_all  <- gene_fc(c(GENE, eligible))
fc_all[, in_random_200 := gene %in% rand]
fc_all[, is_target := gene == GENE]
fwrite(fc_all[order(-is_target, -in_random_200, gene)], "GSE165816_footskin_HSD17B12_matched_genes_foldchanges.csv")

tg <- fc_all[gene == GENE]
pct <- function(x, v) round(100 * mean(x <= v), 1)
spec <- rbindlist(lapply(c("log2FC_healer", "log2FC_nonhealer", "adj_log2FC_healer", "adj_log2FC_nonhealer"), function(m) {
  r <- fc_all[in_random_200 == TRUE][[m]]; a <- fc_all[gene != GENE][[m]]
  data.table(measure = m, HSD17B12 = round(tg[[m]], 3),
             random200_median = round(median(r), 3), random200_IQR = paste(round(quantile(r, c(.25, .75)), 3), collapse = " to "),
             HSD17B12_percentile_random200 = pct(r, tg[[m]]),
             n_random200_more_negative = sum(r < tg[[m]]),
             all_matched_n = length(a), all_matched_median = round(median(a), 3),
             HSD17B12_percentile_all_matched = pct(a, tg[[m]]))
}))
fwrite(spec, "GSE165816_footskin_HSD17B12_specificity_summary.csv")

# ---- HSD17B12: chemistry-adjusted and stratified comparisons ---------------
y <- L[GENE, ]
dd <- data.table(donor = dons$donor, group = grp, v3_share = v3, CPM = CPM[GENE, ], log2CPM1 = y)
fit <- lm(log2CPM1 ~ group + v3_share, data = dd)
cf <- coef(summary(fit)); ci <- confint(fit)
adj <- data.table(term = rownames(cf), estimate_log2 = cf[, 1], se = cf[, 2], p = cf[, 4],
                  ci_low = ci[, 1], ci_high = ci[, 2])
fit0 <- lm(log2CPM1 ~ group, data = dd)
cf0 <- coef(summary(fit0)); ci0 <- confint(fit0)
unadj <- data.table(term = rownames(cf0), estimate_log2 = cf0[, 1], se = cf0[, 2], p = cf0[, 4], ci_low = ci0[, 1], ci_high = ci0[, 2])
# healer vs non-healer contrast in both models
contr <- function(f) { b <- coef(f); V <- vcov(f); k <- c("groupDFU non-healer", "groupDFU healer")
  est <- b[k[1]] - b[k[2]]; se <- sqrt(V[k[1], k[1]] + V[k[2], k[2]] - 2 * V[k[1], k[2]])
  data.table(term = "DFU non-healer vs DFU healer", estimate_log2 = est, se = se,
             p = 2 * pt(-abs(est / se), df.residual(f)), ci_low = est - qt(.975, df.residual(f)) * se,
             ci_high = est + qt(.975, df.residual(f)) * se) }
models <- rbind(cbind(model = "unadjusted: ~ group", rbind(unadj, contr(fit0))),
                cbind(model = "adjusted: ~ group + V3 share", rbind(adj, contr(fit))))
models[, fold_change := round(2^estimate_log2, 3)]
fwrite(models, "GSE165816_footskin_HSD17B12_chemistry_models.csv")

# stratified: donor pseudobulk from samples of one chemistry only (Wilcoxon vs healthy)
strat <- rbindlist(lapply(c("V3", "V2"), function(ch) {
  k <- sm$chemistry == ch
  ds <- unique(sm[k, .(donor, group)])[, group := factor(group, groups)]
  cp <- sapply(ds$donor, function(d) { kk <- k & sm$donor == d; sum(S[GENE, kk]) / sum(S[, kk]) * 1e6 })
  ds[, CPM := cp]
  rbindlist(lapply(groups[-1], function(g) {
    a <- ds[group == g, CPM]; b <- ds[group == "Healthy", CPM]
    data.table(chemistry = ch, comparison = paste(g, "vs Healthy"), n_group = length(a), n_healthy = length(b),
               median_group = if (length(a)) median(a) else NA, median_healthy = if (length(b)) median(b) else NA,
               p_wilcox = if (length(a) >= 2 && length(b) >= 2) wilcox.test(a, b, exact = TRUE)$p.value else NA_real_)
  }))[, donors := list(list(ds))]
}))
strat_out <- strat[, !"donors"]
fwrite(strat_out, "GSE165816_footskin_HSD17B12_by_chemistry_stratified.csv")
strat_donors <- rbindlist(lapply(c("V3", "V2"), function(ch) {
  k <- sm$chemistry == ch
  sm[k, .(CPM = sum(S[GENE, sample_id]) / sum(S[, sample_id]) * 1e6, samples = paste(sample_id, collapse = "+")), by = .(donor, group)][, chemistry := ch]
}))
fwrite(strat_donors, "GSE165816_footskin_HSD17B12_by_chemistry_per_donor.csv")

# within-donor V2 vs V3 (same person, same biopsy procedure)
pairs <- sm[donor %in% sm[, .(n = uniqueN(chemistry)), by = donor][n == 2, donor]]
Sc <- t(t(S) / colSums(S) * 1e6)
within <- pairs[, .(sample_id, chemistry, CPM_HSD17B12 = Sc[GENE, sample_id]), by = .(donor, group)]
wd <- rbindlist(lapply(unique(pairs$donor), function(d) {
  s2 <- pairs[donor == d & chemistry == "V2", sample_id]; s3 <- pairs[donor == d & chemistry == "V3", sample_id]
  g <- c(GENE, eligible)
  r <- log2(Sc[g, s3] + 1) - log2(Sc[g, s2] + 1)
  data.table(donor = d, V2_sample = s2, V3_sample = s3, HSD17B12_log2_V3_minus_V2 = round(r[1], 3),
             matched_genes_median = round(median(r[-1]), 3),
             HSD17B12_percentile_among_matched = pct(r[-1], r[1]))
}))
fwrite(within, "GSE165816_footskin_HSD17B12_within_donor_chemistry.csv")

# ---- figures ----------------------------------------------------------------
pd <- melt(fc_all[in_random_200 == TRUE], id.vars = "gene",
           measure.vars = c("log2FC_healer", "log2FC_nonhealer", "adj_log2FC_healer", "adj_log2FC_nonhealer"))
lab <- c(log2FC_healer = "Healer vs healthy", log2FC_nonhealer = "Non-healer vs healthy",
         adj_log2FC_healer = "Healer vs healthy\n(chemistry-adjusted)", adj_log2FC_nonhealer = "Non-healer vs healthy\n(chemistry-adjusted)")
pd[, variable := factor(lab[as.character(variable)], lab)]
tl <- melt(tg, id.vars = "gene", measure.vars = names(lab))[, variable := factor(lab[as.character(variable)], lab)]
tl <- merge(tl, spec[, .(variable = factor(lab[measure], lab), pc = HSD17B12_percentile_random200)], by = "variable")
p <- ggplot(pd, aes(value)) + geom_histogram(bins = 30, fill = "grey70", colour = "grey40") +
  geom_vline(data = tl, aes(xintercept = value), colour = "#E45756", linewidth = 1) +
  geom_text(data = tl, aes(x = value, y = Inf, label = paste0("HSD17B12\npercentile ", pc)), vjust = 1.3, hjust = 1.05, colour = "#E45756", size = 3) +
  geom_vline(xintercept = 0, linetype = 2) + facet_wrap(~ variable, nrow = 1) +
  labs(title = paste0("HSD17B12 vs ", length(rand), " expression-matched genes (foot skin pseudobulk, donor level)"),
       subtitle = sprintf("Matched: present in all 33 samples; healthy median CPM %.0f-%.0f (HSD17B12 = %.0f)", BAND[1] * ref, BAND[2] * ref, ref),
       x = "log2 fold change vs healthy (mean of donor log2(CPM+1))", y = "genes") +
  theme_bw(base_size = 10)
ggsave("GSE165816_footskin_HSD17B12_specificity.png", p, width = 12, height = 4, dpi = 170)

pal <- c("Healthy" = "#4C78A8", "Diabetic (no DFU)" = "#B279A2", "DFU healer" = "#54A24B", "DFU non-healer" = "#E45756")
sd2 <- copy(strat_donors)[, group := factor(group, groups)]
p2 <- ggplot(sd2, aes(group, log2(CPM + 1), fill = group)) + geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.12, height = 0, shape = 21, size = 2) + facet_wrap(~ chemistry, labeller = label_both) +
  scale_fill_manual(values = pal, guide = "none") +
  scale_x_discrete(labels = c("Healthy", "Diabetic\nno DFU", "DFU\nhealer", "DFU\nnon-healer")) +
  labs(title = "HSD17B12 foot-skin pseudobulk, split by 10x chemistry (donor level)", x = NULL, y = "log2(CPM + 1)") +
  theme_bw(base_size = 10)
ggsave("GSE165816_footskin_HSD17B12_by_chemistry.png", p2, width = 9, height = 4.5, dpi = 170)

# ---- console --------------------------------------------------------------
options(width = 220)
cat("\nDonor chemistry (V3 share of UMIs):\n"); print(dons)
cat("\nSpecificity:\n"); print(spec)
cat("\nHSD17B12 models (log2 scale):\n"); print(models[term != "(Intercept)", .(model, term, est = round(estimate_log2, 3), FC = fold_change, ci = paste(round(ci_low, 2), round(ci_high, 2)), p = signif(p, 3))])
cat("\nStratified by chemistry:\n"); print(strat_out)
cat("\nWithin-donor V3 vs V2:\n"); print(within); print(wd)
cat("\nMatched genes: chemistry effect (V3 vs V2) median:", round(median(fc_all[gene != GENE, chem_effect_V3_vs_V2]), 3),
    "| HSD17B12:", round(tg$chem_effect_V3_vs_V2, 3), "| HSD17B12 percentile:", pct(fc_all[gene != GENE, chem_effect_V3_vs_V2], tg$chem_effect_V3_vs_V2), "\n")
