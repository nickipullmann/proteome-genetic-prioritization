# GSE134431: list every DFU sample with donor ID, biopsy week and healing group,
# and count donors with both W0 and W4 biopsies.
# Week comes from the GEO sample title (e.g. "DFU Patient UM#15W0"); the series matrix
# has no separate time-point field. "P2#" titles carry no week -> NA.
# Usage: Rscript GSE134431_ulcer_timepoints.R   (run from this folder, after GSE134431_HSD17B12_ARG1.R)

suppressPackageStartupMessages(library(data.table))

f_mat <- file.path("GSE134431_data", "GSE134431_series_matrix.txt.gz")
lines <- readLines(gzfile(f_mat))
get_field <- function(prefix) {
  hits <- grep(paste0("^", prefix, "\t"), lines, value = TRUE)
  lapply(hits, function(l) gsub('^"|"$', "", strsplit(l, "\t")[[1]][-1]))
}
title <- get_field("!Sample_title")[[1]]
gsm   <- get_field("!Sample_geo_accession")[[1]]
ch    <- do.call(cbind, get_field("!Sample_characteristics_ch1"))
tissue <- sub("^ulcer_or_skin: ", "", apply(ch, 1, function(r) grep("ulcer_or_skin", r, value = TRUE)[1]))
healer <- sub("^healer_or_nonhealer: ", "",
              apply(ch, 1, function(r) { h <- grep("healer_or_nonhealer", r, value = TRUE); if (length(h)) h[1] else NA }))

ulcers <- data.table(gsm, title, tissue, healer)[tissue == "Ulcer"]
ulcers[, sample_id := sub("^DFU Patient ", "", title)]
ulcers[, week  := fifelse(grepl("W\\d+$", sample_id), sub(".*W(\\d+)$", "W\\1", sample_id), NA_character_)]
ulcers[, donor := sub("W\\d+$", "", sample_id)]
ulcers[, group := fifelse(healer == "Healer", "DFU_Healer", "DFU_Nonhealer")]
setorder(ulcers, group, week, donor)

out <- ulcers[, .(gsm, donor, week, group, title)]
print(out, row.names = FALSE)
fwrite(out, "GSE134431_ulcer_samples_timepoints.csv")

per_donor <- ulcers[, .(weeks = paste(sort(unique(na.omit(week))), collapse = "+"), n_samples = .N), by = donor]
cat("\nDonors with ulcer samples:", nrow(per_donor),
    "| with >1 sample:", per_donor[n_samples > 1, .N],
    "| with both W0 and W4:", per_donor[weeks == "W0+W4", .N], "\n")
cat("\nSamples by group x week (NA = week not given in title):\n")
print(dcast(ulcers[, .N, by = .(group, week)], group ~ week, value.var = "N", fill = 0))
