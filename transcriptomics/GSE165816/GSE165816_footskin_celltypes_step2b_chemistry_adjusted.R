# GSE165816 foot skin - STEP 2b: STEP 2 (cell-type proportions, within-type HSD17B12, decomposition)
# re-run with adjustment for 10x chemistry (V2 vs V3).
#
# Same cells, labels and per-donor quantities as GSE165816_footskin_celltypes_step2_HSD17B12.R
# (cluster 12 excluded; clusters 10 + 21 = Sweat gland; HSD17B12 CPM only if >= 20 cells of a type).
# Chemistry per sample from GSE165816_footskin_chemistry.R.
# Models, one row per donor, healthy = reference:
#   HSD17B12 within type t : log2(CPM_t + 1)        ~ group + v3_t   (v3_t = V3 share of the donor's UMIs in type t)
#   proportion of type t   : asin(sqrt(proportion)) ~ group + v3     (v3 = V3 share of the donor's cells)
#   decomposition (observed / expression-only / composition-only CPM): log2(x + 1) ~ group + v3 (UMI share)
# Reported: coefficient (log2 FC or transformed difference), 95% CI, p for each group vs healthy and the
# DFU non-healer vs DFU healer contrast; BH across cell types within each comparison and measure.
# Unadjusted results for the same models are reported alongside for comparison.
#
# Usage: Rscript GSE165816_footskin_celltypes_step2b_chemistry_adjusted.R

suppressPackageStartupMessages({ library(data.table); library(Matrix); library(SeuratObject); library(ggplot2) })

GENE <- "HSD17B12"; MIN_CELLS <- 20
groups <- c("Healthy", "Diabetic (no DFU)", "DFU healer", "DFU non-healer")
lab <- fread("GSE165816_footskin_cluster_labels_FINAL.csv")
type_order <- c("Fibroblast", "Pericyte/SMC", "Vascular endothelial", "Lymphatic endothelial", "Keratinocyte",
                "Sweat gland", "Proliferating", "T/NK", "Myeloid", "B/plasma", "Mast", "Melanocyte", "Schwann")
chem <- fread("GSE165816_footskin_chemistry_per_sample.csv")

obj <- readRDS(file.path("GSE165816_data", "footskin_seurat_step1.rds"))
counts <- LayerData(obj, assay = "RNA", layer = "counts")
cells <- data.table(sample_id = obj$sample_id, donor = obj$donor, group = obj$group,
                    cluster = as.integer(as.character(obj$seurat_clusters)),
                    umi = colSums(counts), gene_umi = as.numeric(counts[GENE, ]))
rm(counts, obj); invisible(gc())
cells <- merge(cells, lab[, .(cluster, major_type)], by = "cluster")[major_type != "EXCLUDE"]
cells <- merge(cells, chem[, .(sample_id, chemistry)], by = "sample_id")
cells[, is_v3 := chemistry == "V3"]

dt <- cells[, .(n_cells = .N, umi = sum(umi), gene_umi = sum(gene_umi), umi_v3 = sum(umi[is_v3]), cells_v3 = sum(is_v3)),
            by = .(donor, group, major_type)]
grid <- merge(CJ(donor = unique(cells$donor), major_type = type_order), unique(cells[, .(donor, group)]), by = "donor")
dt <- merge(grid, dt, by = c("donor", "group", "major_type"), all.x = TRUE)
for (v in c("n_cells", "umi", "gene_umi", "umi_v3", "cells_v3")) set(dt, which(is.na(dt[[v]])), v, 0)
dt[, `:=`(donor_cells = sum(n_cells), donor_cells_v3 = sum(cells_v3), donor_umi = sum(umi), donor_umi_v3 = sum(umi_v3)), by = donor]
dt[, `:=`(proportion = n_cells / donor_cells, v3_cells = donor_cells_v3 / donor_cells,
          CPM = fifelse(n_cells >= MIN_CELLS, gene_umi / umi * 1e6, NA_real_),
          v3_type = fifelse(umi > 0, umi_v3 / umi, NA_real_), umi_share = umi / donor_umi)]
dt[, `:=`(group = factor(group, groups), major_type = factor(major_type, type_order))]

fit_one <- function(y, g, cov) {   # returns group-vs-healthy and NH-vs-H contrasts, adjusted and not
  ok <- !is.na(y); y <- y[ok]; g <- droplevels(factor(g[ok], groups)); cov <- cov[ok]
  out <- list()
  for (adjusted in c(FALSE, TRUE)) {
    if (nlevels(g) < 2 || !"Healthy" %in% levels(g)) next
    d <- data.frame(y = y, g = relevel(g, "Healthy"), cov = cov)
    f <- if (adjusted && length(unique(cov)) > 1) lm(y ~ g + cov, d) else lm(y ~ g, d)
    if (df.residual(f) < 2) next
    b <- coef(f); V <- vcov(f); dfr <- df.residual(f); tq <- qt(.975, dfr)
    terms <- grep("^g", names(b), value = TRUE)
    rows <- lapply(terms, function(k) data.table(comparison = paste(sub("^g", "", k), "vs Healthy"), est = b[k], se = sqrt(V[k, k])))
    k1 <- "gDFU non-healer"; k2 <- "gDFU healer"
    if (all(c(k1, k2) %in% names(b)) && !anyNA(b[c(k1, k2)]))
      rows <- c(rows, list(data.table(comparison = "DFU non-healer vs DFU healer", est = b[k1] - b[k2],
                                      se = sqrt(V[k1, k1] + V[k2, k2] - 2 * V[k1, k2]))))
    r <- rbindlist(rows)[!is.na(est)]
    r[, `:=`(p = 2 * pt(-abs(est / se), dfr), ci_low = est - tq * se, ci_high = est + tq * se, df = dfr,
             model = if (adjusted) "adjusted" else "unadjusted",
             cov_in_model = adjusted && length(unique(cov)) > 1)]
    out[[length(out) + 1]] <- r
  }
  rbindlist(out)
}

st <- rbindlist(lapply(type_order, function(t) {
  d <- dt[major_type == t]
  n_ok <- d[!is.na(CPM), .N, by = group]
  rbind(cbind(major_type = t, measure = "HSD17B12 log2(CPM+1)", fit_one(log2(d$CPM + 1), d$group, d$v3_type)),
        cbind(major_type = t, measure = "proportion asin(sqrt)", fit_one(asin(sqrt(d$proportion)), d$group, d$v3_cells)),
        fill = TRUE)
}), fill = TRUE)
st[, p_adj_BH_across_types := p.adjust(p, "BH"), by = .(measure, model, comparison)]
st[, n_donors := NA_integer_]
fwrite(st, "GSE165816_footskin_celltype_stats_chemistry_adjusted.csv")

# decomposition, as in step 2, then adjusted models
ref <- dt[group == "Healthy", .(CPM_ref = median(CPM, na.rm = TRUE), share_ref = median(umi_share)), by = major_type]
ref[, share_ref := share_ref / sum(share_ref)]
dd <- merge(dt, ref, by = "major_type")[, CPM_f := fifelse(is.na(CPM), CPM_ref, CPM)]
dec <- dd[, .(observed = sum(gene_umi) / sum(umi) * 1e6, expression_only = sum(share_ref * CPM_f),
              composition_only = sum(umi_share * CPM_ref), v3 = donor_umi_v3[1] / donor_umi[1]), by = .(donor, group)]
dec_st <- rbindlist(lapply(c("observed", "expression_only", "composition_only"), function(m)
  cbind(measure = m, fit_one(log2(dec[[m]] + 1), dec$group, dec$v3))))
fwrite(dec, "GSE165816_footskin_HSD17B12_decomposition_per_donor_chemistry.csv")
fwrite(dec_st, "GSE165816_footskin_HSD17B12_decomposition_stats_chemistry_adjusted.csv")

# figure: within-type HSD17B12 fold change vs healthy, unadjusted vs adjusted
fp <- st[measure == "HSD17B12 log2(CPM+1)" & comparison %in% c("DFU healer vs Healthy", "DFU non-healer vs Healthy")]
fp[, major_type := factor(major_type, rev(type_order))]
p <- ggplot(fp, aes(est, major_type, colour = model)) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_pointrange(aes(xmin = ci_low, xmax = ci_high), position = position_dodge(width = 0.6), size = 0.3) +
  facet_wrap(~ comparison) + scale_colour_manual(values = c(unadjusted = "grey55", adjusted = "#E45756")) +
  coord_cartesian(xlim = c(-3, 3)) +
  labs(title = "HSD17B12 within cell type: log2 fold change vs healthy (95% CI), one value per donor",
       subtitle = "adjusted = ~ group + V3 share of the donor's UMIs in that cell type; types with too few donors omitted",
       x = "log2 fold change vs healthy", y = NULL, colour = NULL) + theme_bw(base_size = 10)
ggsave("GSE165816_footskin_HSD17B12_by_celltype_chemistry_adjusted.png", p, width = 10, height = 5.5, dpi = 170)

options(width = 220)
show <- function(m) st[measure == m & comparison %in% c("DFU healer vs Healthy", "DFU non-healer vs Healthy", "DFU non-healer vs DFU healer"),
  .(major_type, comparison, model, FC = round(2^est, 2), est = round(est, 3), ci = paste(round(ci_low, 2), round(ci_high, 2)),
    p = signif(p, 2), p_adj = signif(p_adj_BH_across_types, 2), df)][order(factor(major_type, type_order), comparison, -rank(model))]
cat("\nHSD17B12 within type:\n"); print(show("HSD17B12 log2(CPM+1)"))
cat("\nProportions (asin sqrt):\n"); print(show("proportion asin(sqrt)")[p < 0.1 | p_adj < 0.1])
cat("\nDecomposition:\n"); print(dec_st[, .(measure, comparison, model, FC = round(2^est, 3), ci = paste(round(ci_low, 2), round(ci_high, 2)), p = signif(p, 2))])
cat("\nAdjusted, p_adj < 0.05:\n"); print(st[model == "adjusted" & p_adj_BH_across_types < 0.05, .(major_type, measure, comparison, est = round(est, 3), p = signif(p, 2), p_adj = signif(p_adj_BH_across_types, 2))])
