# GSE165816 foot skin: infer 10x chemistry (3' V2 vs V3) per sample from cell-barcode whitelists.
# V2 = 737K-august-2016 (737,280 barcodes), V3 = 3M-february-2018 (6,794,880 barcodes); copies from
# the kallisto|bustools project (github.com/BUStools/getting_started releases), validated by count
# and format. The lists share 77,142 barcodes, so a V2 sample has ~100% in V2 / ~10% in V3 and a
# V3 sample ~100% in V3 / ~1% in V2.
# Output: GSE165816_footskin_chemistry_per_sample.csv, GSE165816_footskin_chemistry_by_group.csv
suppressPackageStartupMessages(library(data.table))
wl <- file.path("GSE165816_data", "tenx_whitelists")
v2 <- fread(file.path(wl, "10xv2_737K-august-2016.txt"), header = FALSE)$V1
v3 <- fread(file.path(wl, "10xv3_3M-february-2018.txt"), header = FALSE)$V1
stopifnot(length(v2) == 737280, length(v3) == 6794880)
samp <- fread("GSE165816_sample_table.csv")[tissue == "Foot skin"]
res <- rbindlist(lapply(seq_len(nrow(samp)), function(i) {
  f <- file.path("GSE165816_data", "raw_counts", samp$file[i])
  bc <- sub("-1$", "", strsplit(readLines(gzcon(file(f, "rb")), n = 1), ",", fixed = TRUE)[[1]])
  p2 <- mean(bc %chin% v2); p3 <- mean(bc %chin% v3)
  data.table(gsm = samp$gsm[i], sample_id = samp$sample_id[i], donor = samp$donor[i], group = samp$group[i],
             n_cells = length(bc), pct_in_V2 = round(100 * p2, 1), pct_in_V3 = round(100 * p3, 1),
             chemistry = fifelse(p2 > 0.95 & p3 < 0.3, "V2", fifelse(p3 > 0.95 & p2 < 0.05, "V3", "ambiguous")))
}))
res[, group := factor(group, c("Healthy", "Diabetic (no DFU)", "DFU healer", "DFU non-healer"))]
setorder(res, group, donor, sample_id)
fwrite(res, "GSE165816_footskin_chemistry_per_sample.csv")
options(width = 200); print(res)
cat("\nSamples:\n"); print(dcast(res[, .N, by = .(group, chemistry)], group ~ chemistry, value.var = "N", fill = 0))
don <- res[, .(chemistry = paste(sort(unique(chemistry)), collapse = "+")), by = .(donor, group)]
cat("\nDonors:\n"); bt <- dcast(don[, .N, by = .(group, chemistry)], group ~ chemistry, value.var = "N", fill = 0); print(bt)
fwrite(bt, "GSE165816_footskin_chemistry_by_group.csv")
if (all(don$chemistry %in% c("V2", "V3"))) {
  tab <- table(don$group, don$chemistry); cat("\nFisher exact test, group x chemistry (donors): p =", signif(fisher.test(tab)$p.value, 3), "\n")
  tab2 <- table(don[group %in% c("DFU healer", "DFU non-healer")]$group, don[group %in% c("DFU healer", "DFU non-healer")]$chemistry)
  cat("Healer vs non-healer only: p =", signif(fisher.test(tab2)$p.value, 3), "\n")
}
