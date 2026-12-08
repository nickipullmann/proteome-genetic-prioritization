# GSE165816 foot skin - STEP 2: per-donor cell-type proportions and within-cell-type HSD17B12
# pseudobulk; healthy vs diabetic (no DFU) vs DFU healer vs DFU non-healer, one value per donor.
# Question: is lower HSD17B12 in DFU foot skin due to lower expression within cells, or cell mix?
#
# Labels: clusters from STEP 1 (GSE165816_footskin_celltypes_step1_cluster.R), labelled as reviewed
# (GSE165816_footskin_cluster_labels_PROPOSED.csv) with clusters 10 and 21 moved to "Sweat gland"
# and cluster 12 (low quality) excluded from everything.
#
# Per donor (cells pooled over that donor's foot-skin samples):
#   proportion_t = cells of type t / all retained cells
#   CPM_t        = HSD17B12 UMIs in type t / all UMIs in type t * 1e6   (only if >= 20 cells of type t)
# Tests (per cell type): Kruskal-Wallis (4 groups) + 6 pairwise Wilcoxon rank-sum; key comparison
#   DFU non-healer vs DFU healer. BH correction across cell types within each comparison.
# Decomposition: donor bulk CPM = sum_t s_t * CPM_t, s_t = type t's share of the donor's UMIs.
#   expression-only = sum_t s_ref_t * CPM_t(donor)  (healthy-median composition)
#   composition-only = sum_t s_t(donor) * CPM_ref_t  (healthy-median within-type CPM)
#   Missing CPM_t (< 20 cells) is filled with the healthy median CPM_ref_t.
# Sensitivity: same, excluding samples G1A, G2A, G3A (older gene annotation); donors DM_01 and
#   DM_05 drop out. Clustering/labels are not redone.
#
# Usage: Rscript GSE165816_footskin_celltypes_step2_HSD17B12.R   (run from this folder)

suppressPackageStartupMessages({ library(data.table); library(Matrix); library(SeuratObject); library(ggplot2) })

GENE <- "HSD17B12"; MIN_CELLS <- 20
groups <- c("Healthy", "Diabetic (no DFU)", "DFU healer", "DFU non-healer")
pal <- c("Healthy" = "#4C78A8", "Diabetic (no DFU)" = "#B279A2", "DFU healer" = "#54A24B", "DFU non-healer" = "#E45756")
OLD_ANNOT <- c("G1A", "G2A", "G3A")

lab <- fread("GSE165816_footskin_cluster_labels_PROPOSED.csv")
lab[cluster %in% c(10, 21), major_type := "Sweat gland"]
type_order <- c("Fibroblast", "Pericyte/SMC", "Vascular endothelial", "Lymphatic endothelial", "Keratinocyte",
                "Sweat gland", "Proliferating", "T/NK", "Myeloid", "B/plasma", "Mast", "Melanocyte", "Schwann")
stopifnot(setequal(setdiff(lab$major_type, "EXCLUDE"), type_order))
fwrite(lab, "GSE165816_footskin_cluster_labels_FINAL.csv")

obj <- readRDS(file.path("GSE165816_data", "footskin_seurat_step1.rds"))
counts <- LayerData(obj, assay = "RNA", layer = "counts")
stopifnot(GENE %in% rownames(counts))
cells <- data.table(cell = colnames(obj), sample_id = obj$sample_id, donor = obj$donor,
                    group = obj$group, cluster = as.integer(as.character(obj$seurat_clusters)),
                    umi = colSums(counts), gene_umi = as.numeric(counts[GENE, ]))
rm(counts); invisible(gc())
cells <- merge(cells, lab[, .(cluster, major_type)], by = "cluster")
cat("Cells excluded (cluster 12, low quality):", cells[major_type == "EXCLUDE", .N], "\n")
cells <- cells[major_type != "EXCLUDE"]
cells[, `:=`(group = factor(group, groups), major_type = factor(major_type, type_order))]

pw_test <- function(d, col) {   # d: one row per donor with group + column `col`
  v <- d[[col]]; g <- d$group; keep <- !is.na(v); v <- v[keep]; g <- droplevels(factor(g[keep], groups))
  kw <- if (nlevels(g) > 1) kruskal.test(v, g)$p.value else NA_real_
  rbindlist(lapply(combn(groups, 2, simplify = FALSE), function(p) {
    a <- v[g == p[2]]; b <- v[g == p[1]]
    data.table(comparison = paste(p[2], "vs", p[1]), n1 = length(a), n2 = length(b),
               median1 = if (length(a)) median(a) else NA_real_, median2 = if (length(b)) median(b) else NA_real_,
               p_wilcox = if (length(a) >= 2 && length(b) >= 2) suppressWarnings(wilcox.test(a, b, exact = TRUE)$p.value) else NA_real_,
               kruskal_p_4groups = kw)
  }))
}

run <- function(cells, tag) {
  # ---- per donor x type -----------------------------------------------------
  dt <- cells[, .(n_cells = .N, umi = sum(umi), gene_umi = sum(gene_umi)), by = .(donor, group, major_type)]
  grid <- CJ(donor = unique(cells$donor), major_type = factor(type_order, type_order))
  grid <- merge(grid, unique(cells[, .(donor, group)]), by = "donor")
  dt <- merge(grid, dt, by = c("donor", "group", "major_type"), all.x = TRUE)
  dt[is.na(n_cells), `:=`(n_cells = 0L, umi = 0, gene_umi = 0)]
  dt[, `:=`(donor_cells = sum(n_cells), donor_umi = sum(umi)), by = donor]
  dt[, proportion := n_cells / donor_cells]
  dt[, umi_share := umi / donor_umi]
  dt[, CPM := fifelse(n_cells >= MIN_CELLS, gene_umi / umi * 1e6, NA_real_)]
  setorder(dt, major_type, group, donor)

  # ---- stats ----------------------------------------------------------------
  st <- rbindlist(lapply(type_order, function(t) rbind(
    cbind(major_type = t, measure = "proportion", pw_test(dt[major_type == t], "proportion")),
    cbind(major_type = t, measure = paste0(GENE, "_CPM"), pw_test(dt[major_type == t], "CPM")))))
  st[, p_adj_BH_across_types := p.adjust(p_wilcox, "BH"), by = .(measure, comparison)]
  st[, key := comparison == "DFU non-healer vs DFU healer"]

  # ---- decomposition --------------------------------------------------------
  ref <- dt[group == "Healthy", .(CPM_ref = median(CPM, na.rm = TRUE), share_ref = median(umi_share)), by = major_type]
  ref[, share_ref := share_ref / sum(share_ref)]
  dd <- merge(dt, ref, by = "major_type")
  dd[, CPM_f := fifelse(is.na(CPM), CPM_ref, CPM)]
  dec <- dd[, .(observed = sum(gene_umi) / sum(umi) * 1e6,
                expression_only = sum(share_ref * CPM_f),
                composition_only = sum(umi_share * CPM_ref),
                n_types_filled = sum(is.na(CPM) & n_cells > 0)), by = .(donor, group)]
  dec_long <- melt(dec, id.vars = c("donor", "group"), measure.vars = c("observed", "expression_only", "composition_only"),
                   variable.name = "measure", value.name = "value")
  dec_st <- rbindlist(lapply(c("observed", "expression_only", "composition_only"), function(m)
    cbind(measure = m, pw_test(dec_long[measure == m], "value"))))
  dec_st[, key := comparison == "DFU non-healer vs DFU healer"]

  fwrite(dt,     paste0("GSE165816_footskin_celltype_per_donor", tag, ".csv"))
  fwrite(st,     paste0("GSE165816_footskin_celltype_stats", tag, ".csv"))
  fwrite(dec,    paste0("GSE165816_footskin_HSD17B12_decomposition_per_donor", tag, ".csv"))
  fwrite(dec_st, paste0("GSE165816_footskin_HSD17B12_decomposition_stats", tag, ".csv"))
  list(dt = dt, st = st, dec = dec, dec_long = dec_long, dec_st = dec_st, ref = ref)
}

main <- run(cells, "")
sens <- run(cells[!sample_id %in% OLD_ANNOT], "_excl_G1A_G2A_G3A")

# ---- figures (main analysis) -----------------------------------------------
nlab <- function(d) d[, .(n = uniqueN(donor[!is.na(value)])), by = .(major_type, group)]
d1 <- copy(main$dt)[, value := proportion * 100]
p1 <- ggplot(d1, aes(group, value, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) + geom_jitter(width = 0.15, size = 1.2, shape = 21) +
  facet_wrap(~ major_type, scales = "free_y", ncol = 5) + scale_fill_manual(values = pal) +
  labs(title = "GSE165816 foot skin: cell-type proportions per donor", x = NULL, y = "% of donor's cells", fill = NULL) +
  theme_bw(base_size = 9) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "bottom")
ggsave("GSE165816_footskin_celltype_proportions.png", p1, width = 11, height = 7.5, dpi = 170)

d2 <- copy(main$dt)[, value := log2(CPM + 1)]
d2n <- d2[!is.na(value), .N, by = .(major_type, group)]
d2[, major_type_lab := factor(paste0(major_type, " (n donors: ",
      sapply(major_type, function(t) paste(sapply(groups, function(g) { x <- d2n[major_type == t & group == g, N]; if (length(x)) x else 0L }), collapse = "/")), ")"))]
d2[, major_type_lab := factor(major_type_lab, unique(d2[order(major_type)]$major_type_lab))]
p2 <- ggplot(d2[!is.na(value)], aes(group, value, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) + geom_jitter(width = 0.15, size = 1.2, shape = 21) +
  facet_wrap(~ major_type_lab, scales = "free_y", ncol = 5) + scale_fill_manual(values = pal) +
  labs(title = paste0(GENE, " pseudobulk within cell type (donors with >= ", MIN_CELLS, " cells)"),
       subtitle = "n donors: healthy / diabetic / healer / non-healer",
       x = NULL, y = "log2(CPM + 1)", fill = NULL) +
  theme_bw(base_size = 9) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "bottom")
ggsave("GSE165816_footskin_HSD17B12_by_celltype.png", p2, width = 11, height = 7.5, dpi = 170)

d3 <- copy(main$dec_long)
d3[, measure := factor(measure, c("observed", "expression_only", "composition_only"),
                       c("Observed (bulk)", "Expression only\n(healthy cell mix)", "Cell mix only\n(healthy expression)"))]
p3 <- ggplot(d3, aes(group, value, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) + geom_jitter(width = 0.15, size = 1.6, shape = 21) +
  facet_wrap(~ measure, nrow = 1) + scale_fill_manual(values = pal) +
  labs(title = paste0(GENE, " in foot skin: expression vs cell-mix contributions"), x = NULL, y = "HSD17B12 CPM", fill = NULL) +
  theme_bw(base_size = 10) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "bottom")
ggsave("GSE165816_footskin_HSD17B12_decomposition.png", p3, width = 10, height = 4.8, dpi = 170)

# ---- console summary -------------------------------------------------------
options(width = 250)
cat("\nDonors with >=", MIN_CELLS, "cells per type (H / DM / DFU-H / DFU-NH):\n")
print(dcast(main$dt[n_cells >= MIN_CELLS, .N, by = .(major_type, group)], major_type ~ group, value.var = "N", fill = 0))
show <- function(st, m) st[measure == m & comparison %in% c("DFU non-healer vs DFU healer", "DFU healer vs Healthy", "DFU non-healer vs Healthy"),
  .(major_type, comparison, n1, n2, med1 = signif(median1, 3), med2 = signif(median2, 3), p = signif(p_wilcox, 2),
    p_adj = signif(p_adj_BH_across_types, 2), KW = signif(kruskal_p_4groups, 2))]
cat("\nProportions:\n"); print(show(main$st, "proportion"))
cat("\nHSD17B12 CPM within type:\n"); print(show(main$st, "HSD17B12_CPM"))
cat("\nDecomposition:\n"); print(main$dec_st[, .(measure, comparison, n1, n2, med1 = signif(median1, 3), med2 = signif(median2, 3), p = signif(p_wilcox, 2), KW = signif(kruskal_p_4groups, 2))])

# ---- sensitivity comparison ------------------------------------------------
cmp <- function(a, b, keys) {
  m <- merge(a, b, by = keys, suffixes = c("_main", "_sens"))
  m[, `:=`(sig_main = !is.na(p_wilcox_main) & p_wilcox_main < 0.05, sig_sens = !is.na(p_wilcox_sens) & p_wilcox_sens < 0.05)]
  m
}
c1 <- cmp(main$st, sens$st, c("major_type", "measure", "comparison"))
c1[, `:=`(adj_main = !is.na(p_adj_BH_across_types_main) & p_adj_BH_across_types_main < 0.05,
          adj_sens = !is.na(p_adj_BH_across_types_sens) & p_adj_BH_across_types_sens < 0.05)]
c2 <- cmp(main$dec_st, sens$dec_st, c("measure", "comparison"))
fwrite(c1, "GSE165816_footskin_celltype_stats_sensitivity_comparison.csv")
fwrite(c2, "GSE165816_footskin_HSD17B12_decomposition_sensitivity_comparison.csv")
cat("\nSENSITIVITY (excl. G1A/G2A/G3A): cell-type tests whose nominal p<0.05 status changed:\n")
print(c1[sig_main != sig_sens, .(major_type, measure, comparison, n1_main, n1_sens, n2_main, n2_sens, p_main = signif(p_wilcox_main, 2), p_sens = signif(p_wilcox_sens, 2))])
cat("Cell-type tests whose BH-adjusted p<0.05 status changed:\n")
print(c1[adj_main != adj_sens, .(major_type, measure, comparison, padj_main = signif(p_adj_BH_across_types_main, 2), padj_sens = signif(p_adj_BH_across_types_sens, 2))])
cat("Decomposition tests whose p<0.05 status changed:\n")
print(c2[sig_main != sig_sens, .(measure, comparison, p_main = signif(p_wilcox_main, 2), p_sens = signif(p_wilcox_sens, 2))])
cat("Key (healer vs non-healer) tests, main vs sensitivity:\n")
print(c1[key_main == TRUE, .(major_type, measure, p_main = signif(p_wilcox_main, 2), p_sens = signif(p_wilcox_sens, 2))])
