# GSE165816 foot skin - STEP 1: cluster all foot-skin cells and build a marker table for labelling.
# (Authors' per-cell labels are not public: GEO has counts only; the paper's source data give only
#  per-group cell-type counts without barcodes; the Diacomp portal is an interactive Shiny viewer
#  without downloads.)
#
# Pipeline (Seurat 5 + Harmony): all 33 foot-skin samples, cells as deposited (no extra QC) ->
# LogNormalize -> 2000 HVG (vst) -> PCA (30 PCs) -> Harmony on sample (each 10x sample = batch) ->
# kNN graph -> Louvain (resolution 0.5) -> UMAP.
# Output: per-cluster table of canonical markers (mean log-normalised expression, % cells expressing),
# top discriminating genes, QC metrics (UMIs, genes, % mito), and donor/group composition.
# Labels are assigned in STEP 2 after review of the marker table.
#
# Inputs:  GSE165816_sample_table.csv, GSE165816_data/raw_counts/*.csv.gz (see pseudobulk script)
# Outputs: GSE165816_data/footskin_seurat_step1.rds (Seurat object; large, kept with the data)
#          GSE165816_footskin_cluster_markers_canonical.csv
#          GSE165816_footskin_cluster_top_genes.csv
#          GSE165816_footskin_cluster_summary.csv
#          GSE165816_footskin_umap_clusters.png
# Usage:   Rscript GSE165816_footskin_celltypes_step1_cluster.R

suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(Seurat); library(harmony); library(ggplot2)
})
set.seed(1)
options(future.globals.maxSize = 8 * 1024^3)

samp <- fread("GSE165816_sample_table.csv")[tissue == "Foot skin"]
raw_dir <- file.path("GSE165816_data", "raw_counts")
stopifnot(nrow(samp) == 33, all(file.exists(file.path(raw_dir, samp$file))))

rds_f <- file.path("GSE165816_data", "footskin_seurat_step1.rds")
if (file.exists(rds_f) && Sys.getenv("RERUN") != "1") {   # reuse saved clustering; RERUN=1 to rebuild
  obj <- readRDS(rds_f)
} else {
# ---- 1. Read all foot-skin matrices into one sparse matrix (union of genes; absent = 0) -------
# The CSV header (barcodes) has one field fewer than the data rows (gene symbol + counts); fread's
# auto-detection would skip it and take the first gene row as header. Read header and body separately.
read_counts <- function(f) {
  bc <- strsplit(readLines(gzcon(file(f, "rb")), n = 1), ",", fixed = TRUE)[[1]]
  m  <- fread(cmd = paste("gzip -dc", shQuote(f)), skip = 1, header = FALSE, showProgress = FALSE)
  stopifnot(ncol(m) == length(bc) + 1)
  g <- m[[1]]; m[, 1 := NULL]
  x <- as(as.matrix(m), "CsparseMatrix"); dimnames(x) <- list(g, bc)
  x
}
mats <- lapply(seq_len(nrow(samp)), function(i) {
  x <- read_counts(file.path(raw_dir, samp$file[i]))
  colnames(x) <- paste0(samp$sample_id[i], "_", colnames(x))
  x
})
genes <- sort(unique(unlist(lapply(mats, rownames))))
off <- c(0, cumsum(sapply(mats, ncol)))
trip <- rbindlist(lapply(seq_along(mats), function(k) {
  s <- summary(mats[[k]])
  data.table(i = match(rownames(mats[[k]]), genes)[s$i], j = s$j + off[k], x = s$x)
}))
M <- sparseMatrix(i = trip$i, j = trip$j, x = trip$x, dims = c(length(genes), off[length(off)]),
                  dimnames = list(genes, unlist(lapply(mats, colnames))))
stopifnot(!anyDuplicated(colnames(M)))
rm(mats, trip); invisible(gc())
cat("Combined matrix:", nrow(M), "genes x", ncol(M), "cells\n")

meta <- data.frame(row.names = colnames(M), sample_id = sub("_[ACGT]+(-1)?$", "", colnames(M)))
meta <- cbind(meta, samp[match(meta$sample_id, samp$sample_id), .(gsm, donor, group)])
stopifnot(!anyNA(meta$donor))

obj <- CreateSeuratObject(counts = M, meta.data = meta, min.cells = 0, min.features = 0)
rm(M); invisible(gc())
obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")

# ---- 2. Normalise, reduce, integrate, cluster ------------------------------
obj <- NormalizeData(obj, verbose = FALSE)
obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
obj <- ScaleData(obj, verbose = FALSE)
obj <- RunPCA(obj, npcs = 30, verbose = FALSE)
obj <- RunHarmony(obj, group.by.vars = "sample_id", dims.use = 1:30, verbose = FALSE)
obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:30, verbose = FALSE)
obj <- FindClusters(obj, resolution = 0.5, verbose = FALSE)
obj <- RunUMAP(obj, reduction = "harmony", dims = 1:30, verbose = FALSE)
saveRDS(obj, rds_f)
}

# ---- 3. Marker table -------------------------------------------------------
canonical <- list(
  "Fibroblast"            = c("COL1A1", "COL1A2", "DCN", "LUM", "PDGFRA"),
  "Smooth muscle/pericyte"= c("ACTA2", "TAGLN", "MYH11", "RGS5"),
  "Vascular endothelial"  = c("PECAM1", "VWF", "CDH5", "SELE"),
  "Lymphatic endothelial" = c("LYVE1", "PROX1", "CCL21", "TFF3"),
  "Basal keratinocyte"    = c("KRT5", "KRT14", "KRT15"),
  "Differentiated KC"     = c("KRT1", "KRT10", "KRT2"),
  "Sweat/secretory gland" = c("DCD", "SCGB2A2", "MUCL1", "KRT7", "KRT19"),
  "Melanocyte"            = c("PMEL", "MLANA", "TYRP1", "DCT"),
  "Schwann/neural"        = c("S100B", "MPZ", "PLP1", "CDH19"),
  "T cell"                = c("CD3D", "CD3E", "CD2", "IL7R"),
  "NK"                    = c("NKG7", "GNLY", "KLRD1"),
  "B cell"                = c("MS4A1", "CD79A", "CD19"),
  "Plasma cell"           = c("JCHAIN", "MZB1", "IGKC"),
  "Monocyte/macrophage"   = c("CD14", "CD68", "LYZ", "C1QA", "AIF1", "CD163"),
  "Dendritic/Langerhans"  = c("CD1C", "CLEC10A", "CD1A", "CD207"),
  "Mast cell"             = c("TPSAB1", "CPA3", "KIT"),
  "Neutrophil"            = c("FCGR3B", "CSF3R", "S100A8"),
  "Erythrocyte"           = c("HBB", "HBA1"),
  "Proliferating"         = c("MKI67", "TOP2A")
)
mk <- unlist(canonical); mk <- mk[mk %in% rownames(obj)]
cl <- obj$seurat_clusters
X  <- LayerData(obj, assay = "RNA", layer = "data")
ind <- sparseMatrix(i = seq_along(cl), j = as.integer(cl), x = 1, dims = c(length(cl), nlevels(cl)))
ncl <- colSums(ind)

mean_by <- function(Xs) as.matrix(Xs %*% ind) / rep(ncl, each = nrow(Xs))
pct_by  <- function(Xs) as.matrix((Xs > 0) %*% ind) / rep(ncl, each = nrow(Xs)) * 100

Xm <- X[mk, , drop = FALSE]
can <- data.table(cell_type = rep(names(canonical), lengths(canonical))[unlist(canonical) %in% mk], gene = mk)
mean_m <- mean_by(Xm); pct_m <- pct_by(Xm)
can_long <- rbindlist(lapply(seq_len(nlevels(cl)), function(k)
  data.table(cluster = levels(cl)[k], cell_type = can$cell_type, gene = can$gene,
             mean_lognorm = round(mean_m[, k], 2), pct_expr = round(pct_m[, k], 1))))
fwrite(can_long, "GSE165816_footskin_cluster_markers_canonical.csv")

# Top discriminating genes per cluster: pct in cluster - pct elsewhere, require mean log FC > 0.5
pct_all  <- pct_by(X); mean_all <- mean_by(X)
tot_expr <- rowSums(X > 0); tot_sum <- rowSums(X)
top <- rbindlist(lapply(seq_len(nlevels(cl)), function(k) {
  n_in <- ncl[k]; n_out <- sum(ncl) - n_in
  pin  <- pct_all[, k]
  pout <- (tot_expr - pin / 100 * n_in) / n_out * 100
  mout <- (tot_sum - mean_all[, k] * n_in) / n_out
  lfc  <- (mean_all[, k] - mout) / log(2)   # data layer is natural-log(1 + CP10k)
  d <- data.table(cluster = levels(cl)[k], gene = rownames(X), pct_in = pin, pct_out = pout, log2FC = lfc)
  d <- d[log2FC > 0.5 & pct_in >= 20][order(-(pct_in - pct_out))][1:min(.N, 12)]
  d[, `:=`(pct_in = round(pct_in, 1), pct_out = round(pct_out, 1), log2FC = round(log2FC, 2))]
}))
fwrite(top, "GSE165816_footskin_cluster_top_genes.csv")

# Cluster summary: size, QC, donors, group mix, and best-scoring canonical type
md <- as.data.table(obj@meta.data, keep.rownames = "cell")
score <- sapply(names(canonical), function(ct) {
  g <- intersect(canonical[[ct]], mk); colMeans(pct_m[g, , drop = FALSE] / 100 * pmin(mean_m[g, , drop = FALSE], 3) / 3)
})
if (is.null(dim(score))) score <- matrix(score, nrow = 1, dimnames = list(NULL, names(canonical)))
best <- apply(score, 1, function(s) { o <- order(-s); paste0(names(s)[o[1]], " (", round(s[o[1]], 2), "); 2nd: ", names(s)[o[2]], " (", round(s[o[2]], 2), ")") })
summ <- md[, .(n_cells = .N, n_donors = uniqueN(donor), max_donor_frac = round(max(table(donor)) / .N, 2),
               median_UMI = as.numeric(median(nCount_RNA)), median_genes = as.numeric(median(nFeature_RNA)),
               median_pct_mt = round(median(percent.mt), 1),
               pct_Healthy = round(100 * mean(group == "Healthy")), pct_Diabetic = round(100 * mean(group == "Diabetic (no DFU)")),
               pct_Healer = round(100 * mean(group == "DFU healer")), pct_NonHealer = round(100 * mean(group == "DFU non-healer"))),
           by = .(cluster = seurat_clusters)][order(as.integer(as.character(cluster)))]
summ[, suggested := best[as.integer(as.character(cluster)) + 1]]
summ[, top_genes := sapply(as.character(cluster), function(k) paste(head(top[cluster == k, gene], 8), collapse = ", "))]
fwrite(summ, "GSE165816_footskin_cluster_summary.csv")

options(width = 250)
print(summ[, .(cluster, n_cells, n_donors, max_donor_frac, median_UMI, median_genes, median_pct_mt, suggested)])
print(summ[, .(cluster, top_genes)])

p <- DimPlot(obj, reduction = "umap", label = TRUE, raster = TRUE) + NoLegend() +
  ggtitle("GSE165816 foot skin - Louvain clusters (res 0.5, Harmony on sample)")
ggsave("GSE165816_footskin_umap_clusters.png", p, width = 7.5, height = 7, dpi = 150)
