#!/bin/bash
# =============================================================================
# coloc_v3.sh  (final version, 2026-12-02; analysis unchanged since 2026-12-01, output path is now an argument)
# Colocalization (coloc.abf, default priors) of blood eQTL and T2D signals for a list of genes.
# The T2D side is taken from the FULL GWAS file; SNPs are matched by chromosome, position and alleles.
# Usage: bash twmr/coloc_v3.sh <pipeline dir> <full T2D file> <gene list (Ensembl IDs)> <out.tsv>
# Needs in <pipeline dir>/data: cis-eQTLs_full_20180905.txt.gz and the eQTLGen allele-frequency file.
#   verdict: colocalized (PP.H4 > 0.8), distinct variants (PP.H3 > 0.8), inconclusive
# =============================================================================
set -euo pipefail
[ $# -eq 4 ] || { echo "usage: bash coloc_v3.sh <pipeline dir> <full T2D file> <gene list> <out.tsv>"; exit 1; }
P="$1"; T2D="$2"; GENES="$3"; OUTFILE="$4"
D="$P/data"; mkdir -p "$(dirname "$OUTFILE")"; W="$(cd "$(dirname "$OUTFILE")" && pwd)/coloc_work"; mkdir -p "$W"
EQ="$D/cis-eQTLs_full_20180905.txt.gz"
AF="$D/2018-07-18_SNP_AF_for_AlleleB_combined_allele_counts_and_MAF_pos_added.txt.gz"
for f in "$EQ" "$AF" "$T2D" "$GENES"; do [ -s "$f" ] || { echo "ERROR: missing $f"; exit 1; }; done
echo "== genes: $(grep -c . "$GENES")"
echo "== 1. eQTLGen: all SNPs tested for these genes (one pass over the full file; the slow step)"
gzcat "$EQ" | awk -F'\t' 'NR==FNR{g[$1];next} FNR==1{for(i=1;i<=NF;i++) c[$i]=i; print; next} ($c["Gene"] in g)' "$GENES" - > "$W/eqtl.tsv"
echo "   rows: $(( $(wc -l < "$W/eqtl.tsv") - 1 ))"
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) c[$i]=i; next} {print $c["SNP"]}' "$W/eqtl.tsv" | sort -u > "$W/snps.txt"
echo "== 2. allele frequencies and T2D rows for those SNPs"
gzcat "$AF" | awk -F'\t' 'NR==FNR{s[$1];next} FNR==1{for(i=1;i<=NF;i++) c[$i]=i; print; next} ($c["SNP"] in s)' "$W/snps.txt" - > "$W/af.tsv"
awk 'NR==FNR{if(FNR==1){for(i=1;i<=NF;i++) c[$i]=i; next} k[$c["SNPChr"]":"$c["SNPPos"]]; next}
     FNR==1{for(i=1;i<=NF;i++) d[$i]=i; if(!("Chromsome" in d) || !("Position" in d)){print "ERROR: no Chromsome/Position column" > "/dev/stderr"; exit 1}; print; next}
     (($d["Chromsome"]":"$d["Position"]) in k)' FS='\t' "$W/eqtl.tsv" FS='[ \t]+' OFS='\t' "$T2D" | tr ' ' '\t' > "$W/t2d_full.tsv"
echo "   AF rows: $(( $(wc -l < "$W/af.tsv") - 1 )), T2D rows: $(( $(wc -l < "$W/t2d_full.tsv") - 1 ))"
echo "== 3. coloc per gene"
WDIR="$W" OUT="$OUTFILE" Rscript - << 'RS'
suppressPackageStartupMessages(library(coloc))
e <- Sys.getenv(c("WDIR", "OUT"))
rd <- function(f) read.delim(file.path(e[["WDIR"]], f), stringsAsFactors = FALSE, check.names = FALSE)
eq <- rd("eqtl.tsv"); af <- rd("af.tsv"); t2 <- rd("t2d_full.tsv")
af <- af[!duplicated(af$SNP), c("SNP", "AlleleA", "AlleleB", "AlleleB_all")]
eq <- merge(eq, af, by = "SNP")
eq$p <- ifelse(eq$AssessedAllele == eq$AlleleB, eq$AlleleB_all, ifelse(eq$AssessedAllele == eq$AlleleA, 1 - eq$AlleleB_all, NA))
eq <- eq[!is.na(eq$p) & eq$p > 0.001 & eq$p < 0.999, ]
eq$se <- 1 / sqrt(2 * eq$p * (1 - eq$p) * (eq$NrSamples + eq$Zscore^2)); eq$beta <- eq$Zscore * eq$se
up <- function(x) toupper(as.character(x))
key <- function(chr, pos, a, b) { a <- up(a); b <- up(b); paste(chr, pos, pmin(a, b), pmax(a, b)) }
eq$key <- key(eq$SNPChr, eq$SNPPos, eq$AssessedAllele, eq$OtherAllele)
for (k in c("Beta", "SE", "EAF", "Ncases", "Ncontrols", "Neff")) t2[[k]] <- suppressWarnings(as.numeric(t2[[k]]))
t2$key <- key(t2$Chromsome, t2$Position, t2$EffectAllele, t2$NonEffectAllele)
t2 <- t2[!duplicated(t2$key) & is.finite(t2$Beta) & is.finite(t2$SE) & t2$SE > 0 & t2$EAF > 0 & t2$EAF < 1, ]
s_cc <- median(t2$Ncases / (t2$Ncases + t2$Ncontrols), na.rm = TRUE)
cat(sprintf("   T2D case fraction used: %.3f\n", s_cc))
res <- list()
for (g in unique(eq$Gene)) {
  x0 <- eq[eq$Gene == g, ]; x0 <- x0[!duplicated(x0$key), ]; sym <- x0$GeneSymbol[1]
  y <- t2[t2$key %in% x0$key, ]; x <- x0[x0$key %in% y$key, ]; y <- y[match(x$key, y$key), ]
  if (nrow(x) < 50) { res[[g]] <- data.frame(gene = g, symbol = sym, tested = nrow(x0), n_snps = nrow(x), PP.H0 = NA, PP.H1 = NA, PP.H2 = NA, PP.H3 = NA, PP.H4 = NA, lead_eQTL = NA, lead_T2D = NA, verdict = "too few SNPs"); next }
  d1 <- list(snp = x$key, beta = x$beta, varbeta = x$se^2, MAF = pmin(x$p, 1 - x$p), N = median(x$NrSamples), type = "quant", sdY = 1)
  d2 <- list(snp = y$key, beta = y$Beta, varbeta = y$SE^2, MAF = pmin(y$EAF, 1 - y$EAF), N = median(y$Neff), type = "cc", s = s_cc)
  r <- suppressWarnings(suppressMessages({ sink(tempfile()); o <- coloc.abf(d1, d2)$summary; sink(); o }))
  v <- if (r["PP.H4.abf"] > 0.8) "colocalized" else if (r["PP.H3.abf"] > 0.8) "distinct variants" else "inconclusive"
  res[[g]] <- data.frame(gene = g, symbol = sym, tested = nrow(x0), n_snps = nrow(x),
                         PP.H0 = r["PP.H0.abf"], PP.H1 = r["PP.H1.abf"], PP.H2 = r["PP.H2.abf"], PP.H3 = r["PP.H3.abf"], PP.H4 = r["PP.H4.abf"],
                         lead_eQTL = x$SNP[which.max(abs(x$Zscore))], lead_T2D = x$SNP[which.max(abs(y$Beta / y$SE))], verdict = v)
}
out <- do.call(rbind, res); rownames(out) <- NULL; out <- out[order(-out$PP.H4), ]
write.table(out, e[["OUT"]], sep = "\t", quote = FALSE, row.names = FALSE, na = "")
cat("\n"); print(table(out$verdict))
cat("\nColocalized:\n"); print(out[out$verdict == "colocalized", c("symbol", "n_snps", "PP.H3", "PP.H4")], row.names = FALSE, digits = 3)
cat("\nSaved:", e[["OUT"]], "\n")
RS
