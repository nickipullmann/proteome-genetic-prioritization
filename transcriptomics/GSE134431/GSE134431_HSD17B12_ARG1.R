# GSE134431 (Sawaya et al., Nat Commun 2020): bulk RNA-seq of diabetic foot ulcers
# Compare HSD17B12 and ARG1 expression across:
#   DFS          = diabetic foot skin (non-ulcerated)       n = 8
#   DFU_Healer   = DFU that went on to heal                 n = 7
#   DFU_Nonhealer= DFU that did not heal                    n = 6
#
# Data: the GEO series matrix carries sample annotation only (empty data table);
# expression comes from the supplementary Partek RPKM table
# (GSE134431_181016_diabetic_rna-seq_results.gene.rpkm.xlsx).
#
# Gene matching: the RPKM table is keyed by HGNC symbol only and has NO Ensembl IDs,
# so matching on Ensembl ID is not possible with this data. Instead, each target is
# defined by its Ensembl ID + symbol + full gene name, and the row is accepted only
# when the symbol AND the IPA "Entrez Gene Name" match. This matters for ARG1:
# Ensembl's symbol lookup for "ARG1" also returns ENSG00000142910 (TINAGL1, alias
# "ARG1"); the gene-name check guarantees we use arginase 1 (ENSG00000118520).
#
# Usage: Rscript GSE134431_HSD17B12_ARG1.R   (run from this folder)

suppressPackageStartupMessages({
  library(readxl)
  library(data.table)
  library(ggplot2)
})

data_dir <- "GSE134431_data"
dir.create(data_dir, showWarnings = FALSE)
base <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE134nnn/GSE134431"
f_mat  <- file.path(data_dir, "GSE134431_series_matrix.txt.gz")
f_rpkm <- file.path(data_dir, "GSE134431_181016_diabetic_rna-seq_results.gene.rpkm.xlsx")
if (!file.exists(f_mat))  download.file(paste0(base, "/matrix/GSE134431_series_matrix.txt.gz"), f_mat, mode = "wb")
if (!file.exists(f_rpkm)) download.file(paste0(base, "/suppl/", basename(f_rpkm)), f_rpkm, mode = "wb")

targets <- data.table(
  symbol    = c("HSD17B12", "ARG1"),
  ensembl   = c("ENSG00000149084", "ENSG00000118520"),
  gene_name = c("hydroxysteroid 17-beta dehydrogenase 12", "arginase 1")
)

# ---- 1. Sample annotation from the series matrix ---------------------------
lines <- readLines(gzfile(f_mat))
get_field <- function(prefix) {
  hits <- grep(paste0("^", prefix, "\t"), lines, value = TRUE)
  lapply(hits, function(l) gsub('^"|"$', "", strsplit(l, "\t")[[1]][-1]))
}
title <- get_field("!Sample_title")[[1]]
gsm   <- get_field("!Sample_geo_accession")[[1]]
chars <- get_field("!Sample_characteristics_ch1")
ch    <- do.call(cbind, chars)
tissue <- sub("^ulcer_or_skin: ", "", apply(ch, 1, function(r) grep("ulcer_or_skin", r, value = TRUE)[1]))
healer <- sub("^healer_or_nonhealer: ", "",
              apply(ch, 1, function(r) { h <- grep("healer_or_nonhealer", r, value = TRUE); if (length(h)) h[1] else NA }))

pheno <- data.table(gsm, title, tissue, healer)
pheno[, group := fifelse(tissue == "Skin", "DFS",
                 fifelse(healer == "Healer", "DFU_Healer",
                 fifelse(healer == "Nonhealer", "DFU_Nonhealer", NA_character_)))]
stopifnot(!anyNA(pheno$group))
# Donor key shared between the GEO title and the RPKM column header,
# e.g. "Diabetic Foot Skin Donor #11" -> "DFS11"; "DFU Patient UM#7W4" -> "UM#7W4"; "P2#01"
pheno[, donor := fifelse(tissue == "Skin", paste0("DFS", sub(".*#", "", title)),
                       sub("^DFU Patient ", "", title))]

# ---- 2. Expression (RPKM) --------------------------------------------------
raw <- as.data.table(suppressMessages(read_excel(f_rpkm, sheet = 1, col_names = FALSE)))
hdr_sample <- unlist(raw[2]); hdr_sub <- unlist(raw[3])   # row1 = "RPKM (Partek)" banner
body <- raw[-(1:3)]
symbol_col <- 1
gname_col  <- which(hdr_sub == "Entrez Gene Name")
samp_cols  <- which(grepl("^Sample\\d+_", hdr_sample))
col_key    <- sub("^Sample\\d+_", "", hdr_sample[samp_cols])
stopifnot(length(samp_cols) == nrow(pheno), setequal(col_key, pheno$donor))

# ---- 3. Pick target rows (symbol + gene-name verification) -----------------
long <- rbindlist(lapply(seq_len(nrow(targets)), function(i) {
  t <- targets[i]
  norm <- function(s) gsub("[^a-z0-9]", "", tolower(s))   # IPA uses older names, e.g. "hydroxysteroid (17-beta) ..."
  r <- which(body[[symbol_col]] == t$symbol & norm(body[[gname_col]]) == norm(t$gene_name))
  if (length(r) != 1) stop("Expected exactly one row for ", t$symbol, " (", t$ensembl, "), found ", length(r))
  data.table(symbol = t$symbol, ensembl = t$ensembl, donor = col_key,
             rpkm = as.numeric(unlist(body[r, samp_cols, with = FALSE])))
}))
long <- merge(long, pheno[, .(donor, gsm, title, group)], by = "donor")
long[, log2_rpkm := log2(rpkm + 1)]
long[, group := factor(group, levels = c("DFS", "DFU_Healer", "DFU_Nonhealer"))]
setorder(long, symbol, group, gsm)

# ---- 4. Statistics ---------------------------------------------------------
# Small n, non-normal RPKM -> Kruskal-Wallis + pairwise Wilcoxon (BH within gene)
summ <- long[, .(n = .N, mean_rpkm = mean(rpkm), median_rpkm = median(rpkm),
                 sd_rpkm = sd(rpkm), mean_log2_rpkm1 = mean(log2_rpkm)),
             by = .(symbol, ensembl, group)]
stats <- rbindlist(lapply(split(long, long$symbol), function(d) {
  kw <- kruskal.test(rpkm ~ group, data = d)$p.value
  prs <- list(c("DFU_Healer", "DFS"), c("DFU_Nonhealer", "DFS"), c("DFU_Nonhealer", "DFU_Healer"))
  pw <- rbindlist(lapply(prs, function(p) {
    a <- d[group == p[1], rpkm]; b <- d[group == p[2], rpkm]
    data.table(comparison = paste(p[1], "vs", p[2]),
               log2FC = log2(mean(a + 1) / mean(b + 1)),   # on mean(RPKM+1)
               p_wilcox = suppressWarnings(wilcox.test(a, b, exact = TRUE)$p.value))
  }))
  pw[, p_adj_BH := p.adjust(p_wilcox, "BH")]
  cbind(symbol = d$symbol[1], ensembl = d$ensembl[1], kruskal_p = kw, pw)
}))

fwrite(summ,  "GSE134431_HSD17B12_ARG1_group_summary.csv")
fwrite(stats, "GSE134431_HSD17B12_ARG1_stats.csv")
fwrite(long[, .(gsm, title, group, symbol, ensembl, rpkm, log2_rpkm)],
       "GSE134431_HSD17B12_ARG1_per_sample.csv")
print(summ); print(stats)

# ---- 5. Boxplots (one per gene) --------------------------------------------
pal <- c(DFS = "#4C78A8", DFU_Healer = "#54A24B", DFU_Nonhealer = "#E45756")
for (g in targets$symbol) {
  d <- long[symbol == g]
  kw <- stats[symbol == g, kruskal_p[1]]
  p <- ggplot(d, aes(group, log2_rpkm, fill = group)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.6, width = 0.6) +
    geom_jitter(width = 0.12, size = 2, shape = 21, colour = "black") +
    scale_fill_manual(values = pal, guide = "none") +
    scale_x_discrete(labels = c(DFS = "Diabetic foot skin\n(n=8)",
                                DFU_Healer = "DFU healer\n(n=7)",
                                DFU_Nonhealer = "DFU non-healer\n(n=6)")) +
    labs(title = paste0(g, " (", d$ensembl[1], ") - GSE134431"),
         subtitle = sprintf("Kruskal-Wallis p = %.3g", kw),
         x = NULL, y = "log2(RPKM + 1)") +
    theme_bw(base_size = 12)
  ggsave(paste0("GSE134431_", g, "_boxplot.png"), p, width = 5, height = 4.5, dpi = 200)
}
