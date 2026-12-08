# GSE165816 (Theocharidis et al., Nat Commun 2022): per-donor pseudobulk of FOOT SKIN scRNA-seq,
# HSD17B12 and ARG1 across Healthy / Diabetic (no DFU) / DFU healer / DFU non-healer.
#
# Pseudobulk: per donor, sum raw UMI counts over all cells in all of that donor's foot-skin
# samples (3 DFU donors and 5 control donors have two samples), then CPM = gene / library * 1e6,
# with library = total counts over all genes in the matrix. One value per donor.
#
# Gene matching. The GEO count matrices (gene x cell CSV, one per sample) carry GENE SYMBOLS ONLY:
# GEO has no Cell Ranger features.tsv, so matching on Ensembl ID is not possible. Instead:
#   * each target is defined by Ensembl ID + official Ensembl/HGNC symbol
#     (ARG1 = ENSG00000118520, HSD17B12 = ENSG00000149084; checked against Ensembl REST lookup/symbol);
#   * the matrices use Seurat-style make.unique names for symbols shared by >1 Ensembl gene
#     (e.g. RGS5.1, TBCE.1). The script stops if any "ARG1.n"/"HSD17B12.n" row exists, i.e. it requires
#     the symbol to correspond to a single Ensembl gene in the reference used.
# Missing genes. Each matrix lists only a subset of genes (14k-21k of ~33k). The per-gene number of
# expressing cells piles up at >=3 with a small tail at 0-2 (and some all-zero rows), i.e. a
# "detected in >=3 cells" gene filter (Seurat min.cells = 3) applied BEFORE cell QC. So a gene absent
# from a matrix was detected in <=2 barcodes of that sample pre-QC. Primary analysis: absent = 0.
# Sensitivity: absent = 2 counts per sample (rough upper bound), reported for healer vs non-healer.
#
# Inputs: GSE165816_sample_table.csv (from GSE165816_sample_table.R; donor mapping from the
#         paper's Supplementary Dataset 4) and GSE165816_data/GSE165816_RAW.tar.
# Usage:  Rscript GSE165816_footskin_pseudobulk_HSD17B12_ARG1.R   (run from this folder)

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

dd      <- "GSE165816_data"
raw_dir <- file.path(dd, "raw_counts")
tar_f   <- file.path(dd, "GSE165816_RAW.tar")
targets <- data.table(symbol = c("HSD17B12", "ARG1"), ensembl = c("ENSG00000149084", "ENSG00000118520"))
groups  <- c("Healthy", "Diabetic (no DFU)", "DFU healer", "DFU non-healer")

samp <- fread("GSE165816_sample_table.csv")[tissue == "Foot skin"]
stopifnot(nrow(samp) == 33)

if (!file.exists(tar_f)) download.file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165816/suppl/GSE165816_RAW.tar", tar_f, mode = "wb")
dir.create(raw_dir, showWarnings = FALSE)
need <- samp$file[!file.exists(file.path(raw_dir, samp$file))]
if (length(need)) untar(tar_f, files = need, exdir = raw_dir)

# ---- 1. Per-sample gene totals --------------------------------------------
per_sample <- rbindlist(lapply(seq_len(nrow(samp)), function(i) {
  f <- file.path(raw_dir, samp$file[i])
  # Header (barcodes) has one field fewer than data rows; fread's auto-detection would skip it and
  # use the first GENE row as header (dropping that gene). Read header and body separately.
  bc <- strsplit(readLines(gzcon(file(f, "rb")), n = 1), ",", fixed = TRUE)[[1]]
  m  <- fread(cmd = paste("gzip -dc", shQuote(f)), skip = 1, header = FALSE, showProgress = FALSE)
  stopifnot(ncol(m) == length(bc) + 1)
  gene <- m[[1]]; m[, 1 := NULL]
  if (anyDuplicated(gene)) stop("duplicated gene symbols in ", f)
  mm <- as.matrix(m)
  if (any(mm != round(mm))) stop("non-integer counts in ", f)
  rs <- rowSums(mm)
  for (s in targets$symbol)
    if (any(grepl(paste0("^", s, "\\.[0-9]+$"), gene))) stop("make.unique variant of ", s, " in ", f)
  data.table(gsm = samp$gsm[i], n_cells = ncol(mm), lib_size = sum(rs), n_genes = length(gene),
             n_zero_rows = sum(rs == 0),
             HSD17B12 = if ("HSD17B12" %in% gene) rs[gene == "HSD17B12"] else 0,
             ARG1     = if ("ARG1"     %in% gene) rs[gene == "ARG1"]     else 0,
             ARG1_in_matrix = "ARG1" %in% gene, HSD17B12_in_matrix = "HSD17B12" %in% gene)
}))
per_sample <- merge(samp[, .(gsm, sample_id, donor, group)], per_sample, by = "gsm")
fwrite(per_sample, "GSE165816_footskin_per_sample_counts.csv")

# ---- 2. Per-donor pseudobulk ----------------------------------------------
donor <- per_sample[, .(samples = paste(sort(sample_id), collapse = "+"), n_samples = .N,
                        n_cells = sum(n_cells), lib_size = sum(lib_size),
                        HSD17B12_counts = sum(HSD17B12), ARG1_counts = sum(ARG1),
                        ARG1_absent_in = sum(!ARG1_in_matrix),
                        ARG1_counts_sens = sum(ARG1 + 2 * !ARG1_in_matrix)),
                    by = .(donor, group)]
stopifnot(all(per_sample$HSD17B12_in_matrix))
donor[, HSD17B12_CPM := HSD17B12_counts / lib_size * 1e6]
donor[, ARG1_CPM     := ARG1_counts     / lib_size * 1e6]
donor[, group := factor(group, groups)]
setorder(donor, group, donor)
fwrite(donor, "GSE165816_footskin_pseudobulk_per_donor.csv")

long <- melt(donor, id.vars = c("donor", "group", "n_cells"),
             measure.vars = c("HSD17B12_CPM", "ARG1_CPM"), variable.name = "symbol", value.name = "CPM")
long[, symbol := sub("_CPM$", "", symbol)]
long <- merge(long, targets, by = "symbol")
long[, log2_CPM1 := log2(CPM + 1)]

# ---- 3. Statistics (one value per donor) ----------------------------------
# Primary (pre-specified): DFU healer vs DFU non-healer, two-sided exact Wilcoxon rank-sum.
# Secondary: Kruskal-Wallis across 4 groups, all 6 pairwise Wilcoxon tests, BH within gene.
pairs <- combn(groups, 2, simplify = FALSE)
stats <- rbindlist(lapply(targets$symbol, function(g) {
  d  <- long[symbol == g]
  kw <- kruskal.test(CPM ~ group, data = d)$p.value
  pw <- rbindlist(lapply(pairs, function(p) {
    a <- d[group == p[2], CPM]; b <- d[group == p[1], CPM]
    data.table(comparison = paste(p[2], "vs", p[1]), n1 = length(a), n2 = length(b),
               median1 = median(a), median2 = median(b),
               log2FC_median = log2((median(a) + 1) / (median(b) + 1)),
               p_wilcox = suppressWarnings(wilcox.test(a, b, exact = TRUE)$p.value))
  }))
  pw[, p_adj_BH_6pairs := p.adjust(p_wilcox, "BH")]
  pw[, primary := comparison == "DFU non-healer vs DFU healer"]
  cbind(symbol = g, ensembl = targets[symbol == g, ensembl], kruskal_p_4groups = kw, pw)
}))
# Sensitivity for ARG1: absent-from-matrix = 2 counts per sample instead of 0
h  <- donor[group == "DFU healer",     ARG1_counts_sens / lib_size * 1e6]
nh <- donor[group == "DFU non-healer", ARG1_counts_sens / lib_size * 1e6]
stats <- rbind(stats, data.table(symbol = "ARG1", ensembl = "ENSG00000118520",
  kruskal_p_4groups = NA_real_, comparison = "DFU non-healer vs DFU healer [sensitivity: absent = 2 counts]",
  n1 = length(nh), n2 = length(h), median1 = median(nh), median2 = median(h),
  log2FC_median = log2((median(nh) + 1) / (median(h) + 1)),
  p_wilcox = wilcox.test(nh, h, exact = TRUE)$p.value, p_adj_BH_6pairs = NA_real_, primary = FALSE))
setorder(stats, symbol, -primary)
fwrite(stats, "GSE165816_footskin_pseudobulk_stats.csv")

options(width = 200)
cat("\nDonors per group:\n"); print(donor[, .(n_donors = .N, n_samples = sum(n_samples), cells = sum(n_cells)), by = group])
cat("\nPer donor:\n"); print(donor[, .(donor, group, samples, n_cells, lib_size, HSD17B12_counts, HSD17B12_CPM, ARG1_counts, ARG1_CPM)])
cat("\nStats:\n"); print(stats)

# ---- 4. Boxplots, one per gene --------------------------------------------
pal  <- c("Healthy" = "#4C78A8", "Diabetic (no DFU)" = "#B279A2", "DFU healer" = "#54A24B", "DFU non-healer" = "#E45756")
labs <- setNames(paste0(c("Healthy", "Diabetic\nno DFU", "DFU\nhealer", "DFU\nnon-healer"),
                        "\n(n=", as.integer(table(donor$group)[groups]), ")"), groups)
for (g in targets$symbol) {
  d <- long[symbol == g]; s <- stats[symbol == g & primary == TRUE]
  p <- ggplot(d, aes(group, log2_CPM1, fill = group)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.6, width = 0.6) +
    geom_jitter(width = 0.12, height = 0, size = 2.2, shape = 21, colour = "black") +
    scale_fill_manual(values = pal, guide = "none") +
    scale_x_discrete(labels = labs) +
    labs(title = paste0(g, " (", d$ensembl[1], ") - GSE165816 foot skin, pseudobulk"),
         subtitle = sprintf("Healer vs non-healer Wilcoxon p = %.3g  |  Kruskal-Wallis (4 groups) p = %.3g",
                            s$p_wilcox, s$kruskal_p_4groups),
         x = NULL, y = "log2(CPM + 1), one point per donor") +
    theme_bw(base_size = 11)
  ggsave(paste0("GSE165816_footskin_", g, "_boxplot.png"), p, width = 7.5, height = 5, dpi = 200)
}
