# GSE165816 (Theocharidis et al., Nat Commun 2022; PMID 35013299): scRNA-seq of DFUs.
# Metadata only, no expression analysis. Builds a sample table with tissue, group, file size
# and donor, using:
#   - GEO series matrix (tissue, disease) + GEO filelist.txt (per-sample count CSV sizes)
#   - Supplementary Dataset 4 of the paper (clinical table; maps GSM "G" IDs to patients)
#     https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-021-27801-8/MediaObjects/41467_2021_27801_MOESM4_ESM.xlsx
# Donor IDs (e.g. DFU-H_02) are assigned here from the row order in Dataset 4; the paper gives none.
# Usage: Rscript GSE165816_sample_table.R   (run from this folder)

suppressPackageStartupMessages({ library(data.table); library(readxl) })

dd <- "GSE165816_data"; dir.create(dd, showWarnings = FALSE)
geo <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165816"
f_mat  <- file.path(dd, "GSE165816_series_matrix.txt.gz")
f_list <- file.path(dd, "filelist.txt")
f_clin <- file.path(dd, "Theocharidis2022_SupplementaryDataset4_clinical.xlsx")
if (!file.exists(f_mat))  download.file(paste0(geo, "/matrix/GSE165816_series_matrix.txt.gz"), f_mat, mode = "wb")
if (!file.exists(f_list)) download.file(paste0(geo, "/suppl/filelist.txt"), f_list, mode = "wb")
if (!file.exists(f_clin)) download.file("https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-021-27801-8/MediaObjects/41467_2021_27801_MOESM4_ESM.xlsx", f_clin, mode = "wb")

# ---- GEO annotation ----
l <- readLines(gzfile(f_mat))
fld <- function(line) gsub('^"|"$', "", strsplit(line, "\t")[[1]][-1])
ch  <- grep("^!Sample_characteristics_ch1", l, value = TRUE)
d <- data.table(gsm    = fld(grep("^!Sample_geo_accession", l, value = TRUE)),
                title  = fld(grep("^!Sample_title", l, value = TRUE)),
                tissue = sub("^tissue: ", "", fld(ch[1])),
                group  = sub("^disease: ", "", fld(ch[2])))
d[, sample_id := sub(":.*", "", title)]
d[, group := c("Non-diabetic" = "Healthy", "Non-DFU Diabetic" = "Diabetic (no DFU)",
               "DFU-healer" = "DFU healer", "DFU-nonhealer" = "DFU non-healer")[group]]
stopifnot(!anyNA(d$group))

fl <- fread(f_list)[Type == "CSV", .(gsm = sub("_.*", "", Name), file = Name, size_MB = round(Size / 1e6, 1))]
d <- merge(d, fl, by = "gsm")

# ---- Donor mapping from Supplementary Dataset 4 ----
clin <- as.data.table(read_excel(f_clin))
setnames(clin, 1, "clin_group")
id_cols <- grep("sample ID in GSE165816", names(clin), value = TRUE)
clin[, donor := paste0(clin_group, "_", sprintf("%02d", seq_len(.N))), by = clin_group]
map <- melt(clin[, c("donor", "clin_group", id_cols), with = FALSE],
            id.vars = c("donor", "clin_group"), variable.name = "col", value.name = "cell")
map <- map[grepl("\\(", cell), .(sample_id = trimws(unlist(strsplit(sub(".*\\((.*)\\).*", "\\1", cell), "&")))),
           by = .(donor, clin_group)]
stopifnot(!anyDuplicated(map$sample_id), setequal(map$sample_id, d$sample_id))
d <- merge(d, map, by = "sample_id")
# Dataset 4 group must agree with GEO group
chk <- c("H" = "Healthy", "DM" = "Diabetic (no DFU)", "DFU-H" = "DFU healer", "DFU-NH" = "DFU non-healer")
stopifnot(all(chk[d$clin_group] == d$group))

d[, tissue := factor(tissue, c("Foot skin", "Forearm skin", "PBMCs"))]
d[, group  := factor(group, c("Healthy", "Diabetic (no DFU)", "DFU healer", "DFU non-healer"))]
d[, n_samples_same_donor_tissue := .N, by = .(donor, tissue)]
setorder(d, tissue, group, donor, gsm)
out <- d[, .(gsm, sample_id, donor, tissue, group, n_samples_same_donor_tissue, file, size_MB)]
fwrite(out, "GSE165816_sample_table.csv")

options(width = 200)
print(out, nrows = 100)
cat("\nSamples:\n");  print(dcast(d[, .N, by = .(tissue, group)], tissue ~ group, value.var = "N", fill = 0))
cat("\nDonors:\n");   print(dcast(unique(d[, .(donor, tissue, group)])[, .N, by = .(tissue, group)], tissue ~ group, value.var = "N", fill = 0))
cat("\nTotal donors:", uniqueN(d$donor), "| total count-matrix size:", round(sum(d$size_MB)), "MB (gz)\n")
