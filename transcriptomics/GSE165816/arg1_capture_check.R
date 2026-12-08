# GSE165816 foot skin: is the ARG1 blank a capture problem?
# ARG1 in human skin is made mainly by granular (differentiated) keratinocytes (Liu 2025 Cell Stem Cell
# atlas, Gra-I cluster). If ARG1 is low because few such cells were captured, donors with more
# differentiated keratinocytes should have more ARG1, and ARG1 counts should sit in those cells.
#
# Input: GSE165816_data/footskin_seurat_step1.rds (all 94,325 deposited foot-skin cells, 26 donors)
#        GSE165816_footskin_cluster_labels_FINAL.csv (my cluster labels from the HSD17B12 analysis)
# Steps:
#   1. Keratinocyte clusters (4 = differentiated KC, 7 = basal KC; my labels) subset; AddModuleScore with
#      KRT1, KRT10, LOR, FLG, IVL (seed 1, default 100 control genes per bin, binned within keratinocytes).
#      Threshold = lowest point of the score density between its two peaks (bimodal); cells above it are
#      "differentiated". Stricter secondary call: differentiated AND LOR or FLG detected (>= 1 UMI),
#      as granular-layer markers.
#   2. Per donor (samples pooled): total cells, differentiated KC count and % of all cells, total ARG1
#      counts, ARG1 counts in differentiated KC.
#   3. Rank of H_06 on differentiated KC count and %.
#   4. Spearman correlation across 26 donors: differentiated KC count vs ARG1 counts (also % vs ARG1).
#   5. ARG1 counts by cell type (major type and subtype). Cluster 12 (low quality) is kept as its own row
#      so that all 2,291 ARG1 UMIs are accounted for.
#
#   Ties: Spearman p uses the asymptotic approximation (exact = FALSE); 18 donors have 0 ARG1.
#
# Usage (from the transcriptomics folder): Rscript arg1_capture_check_20261207/arg1_capture_check.R

suppressPackageStartupMessages({ library(Seurat); library(data.table); library(ggplot2) })
out <- "arg1_capture_check_20261207"
MARKERS <- c("KRT1", "KRT10", "LOR", "FLG", "IVL")
KC_CLUSTERS <- c(4, 7)
groups <- c("Healthy", "Diabetic (no DFU)", "DFU healer", "DFU non-healer")

obj <- readRDS(file.path("GSE165816_data", "footskin_seurat_step1.rds"))
lab <- fread("GSE165816_footskin_cluster_labels_FINAL.csv")
lab[major_type == "EXCLUDE", major_type := "Excluded (low quality)"]
counts <- LayerData(obj, assay = "RNA", layer = "counts")
stopifnot(all(MARKERS %in% rownames(counts)), "ARG1" %in% rownames(counts))

cells <- data.table(cell = colnames(obj), donor = obj$donor, group = obj$group,
                    cluster = as.integer(as.character(obj$seurat_clusters)),
                    ARG1 = as.numeric(counts["ARG1", ]),
                    LOR_FLG = as.numeric(counts["LOR", ] > 0 | counts["FLG", ] > 0))
cells <- merge(cells, lab[, .(cluster, major_type, subtype)], by = "cluster", sort = FALSE)

# ---- 1. differentiation score within keratinocytes -------------------------
kc <- subset(obj, cells = cells[cluster %in% KC_CLUSTERS, cell])
kc <- AddModuleScore(kc, features = list(MARKERS), name = "diffKC", seed = 1)
sc <- data.table(cell = colnames(kc), score = kc$diffKC1)
d <- density(sc$score)
peaks <- which(diff(sign(diff(d$y))) == -2) + 1
top2 <- sort(peaks[order(-d$y[peaks])][1:2])
win <- top2[1]:top2[2]
THRESH <- d$x[win[which.min(d$y[win])]]
sc[, differentiated := score > THRESH]
cells <- merge(cells, sc, by = "cell", all.x = TRUE)
cells[is.na(differentiated), differentiated := FALSE]
cells[, granular := differentiated & LOR_FLG == 1]

det <- data.table(gene = MARKERS, pct_KC_detected = sapply(MARKERS, function(g)
  round(100 * mean(counts[g, sc$cell] > 0), 1)),
  pct_diff_detected = sapply(MARKERS, function(g) round(100 * mean(counts[g, sc[differentiated == TRUE, cell]] > 0), 1)))
fwrite(det, file.path(out, "marker_detection_in_keratinocytes.csv"))
fwrite(cells[cluster %in% KC_CLUSTERS, .(cell, donor, cluster, subtype, score, differentiated, granular, ARG1)],
       file.path(out, "keratinocyte_scores_per_cell.csv"))

p <- ggplot(sc, aes(score)) + geom_histogram(bins = 80, fill = "grey60") +
  geom_vline(xintercept = THRESH, linetype = 2) +
  labs(x = "Differentiation score (KRT1, KRT10, LOR, FLG, IVL)", y = "Keratinocytes",
       title = sprintf("Keratinocytes (clusters 4 + 7); threshold %.2f = dip between peaks", THRESH)) +
  theme_classic(base_size = 10)
ggsave(file.path(out, "kc_differentiation_score_histogram.png"), p, width = 6, height = 3.5, dpi = 200)

# ---- 2. per donor ------------------------------------------------------------
don <- cells[, .(total_cells = .N, diff_KC = sum(differentiated), granular_KC = sum(granular),
                 ARG1_total = sum(ARG1), ARG1_in_diff_KC = sum(ARG1[differentiated]),
                 ARG1_in_granular_KC = sum(ARG1[granular])), by = .(donor, group)]
don[, `:=`(pct_diff_KC = round(100 * diff_KC / total_cells, 2),
           pct_ARG1_in_diff_KC = fifelse(ARG1_total > 0, round(100 * ARG1_in_diff_KC / ARG1_total, 1), NA_real_))]
# ---- 3. ranks (1 = most) ------------------------------------------------------
don[, `:=`(rank_diff_KC_count = frank(-diff_KC, ties.method = "min"),
           rank_diff_KC_pct = frank(-pct_diff_KC, ties.method = "min"),
           rank_granular_KC_count = frank(-granular_KC, ties.method = "min"),
           rank_ARG1 = frank(-ARG1_total, ties.method = "min"))]
don <- don[order(factor(group, groups), donor)]
setcolorder(don, c("donor", "group", "total_cells", "diff_KC", "pct_diff_KC", "granular_KC", "ARG1_total",
                   "ARG1_in_diff_KC", "pct_ARG1_in_diff_KC", "ARG1_in_granular_KC"))
fwrite(don, file.path(out, "per_donor_diffKC_ARG1.csv"))

# ---- 4. Spearman --------------------------------------------------------------
sp <- function(x, y, lab) { t <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  data.table(comparison = lab, n_donors = length(x), rho = round(unname(t$estimate), 3), p = signif(t$p.value, 2)) }
cor_tab <- rbind(sp(don$diff_KC, don$ARG1_total, "differentiated KC count vs ARG1 counts (primary)"),
                 sp(don$pct_diff_KC, don$ARG1_total, "differentiated KC % vs ARG1 counts"),
                 sp(don[donor != "H_06", diff_KC], don[donor != "H_06", ARG1_total], "differentiated KC count vs ARG1 counts, without H_06"),
                 sp(don$granular_KC, don$ARG1_total, "granular (LOR/FLG+) KC count vs ARG1 counts"),
                 sp(don[donor != "H_06", granular_KC], don[donor != "H_06", ARG1_total], "granular (LOR/FLG+) KC count vs ARG1 counts, without H_06"))
fwrite(cor_tab, file.path(out, "spearman_diffKC_vs_ARG1.csv"))

# ---- 5. ARG1 by cell type -----------------------------------------------------
tot <- sum(cells$ARG1)
by_type <- cells[, .(cells = .N, ARG1_counts = sum(ARG1), cells_with_ARG1 = sum(ARG1 > 0)), by = major_type][
  , pct_of_all_ARG1 := round(100 * ARG1_counts / tot, 1)][order(-ARG1_counts)]
by_sub <- cells[, .(cells = .N, ARG1_counts = sum(ARG1), cells_with_ARG1 = sum(ARG1 > 0)), by = .(cluster, major_type, subtype)][
  , pct_of_all_ARG1 := round(100 * ARG1_counts / tot, 1)][order(-ARG1_counts)]
kc_state <- cells[cluster %in% KC_CLUSTERS, .(cells = .N, ARG1_counts = sum(ARG1), cells_with_ARG1 = sum(ARG1 > 0)),
                  by = .(state = fifelse(granular, "differentiated, LOR/FLG+", fifelse(differentiated, "differentiated, LOR/FLG-", "not differentiated")))][
  , pct_of_all_ARG1 := round(100 * ARG1_counts / tot, 1)]
fwrite(by_type, file.path(out, "ARG1_by_major_type.csv"))
fwrite(by_sub, file.path(out, "ARG1_by_cluster.csv"))
fwrite(kc_state, file.path(out, "ARG1_by_keratinocyte_state.csv"))

# H_06 split by sample and cell type
h6 <- merge(cells[donor == "H_06"], data.table(cell = colnames(obj), sample = obj$sample_id), by = "cell")
h6_tab <- h6[, .(cells = .N, diff_KC = sum(differentiated), ARG1 = sum(ARG1), ARG1_in_diff_KC = sum(ARG1[differentiated])), by = sample]
fwrite(h6_tab, file.path(out, "H06_by_sample.csv"))

# ---- print --------------------------------------------------------------------
options(width = 200)
cat(sprintf("Threshold: %.3f; KC cells %d; differentiated %d (%.1f%%); granular (LOR/FLG+) %d\n",
            THRESH, nrow(sc), sum(sc$differentiated), 100 * mean(sc$differentiated), sum(cells$granular)))
print(det); print(don); print(cor_tab); print(by_type); print(head(by_sub, 8)); print(kc_state); print(h6_tab)
writeLines(c(sprintf("threshold=%.4f", THRESH), capture.output(sessionInfo())), file.path(out, "run_info.txt"))
