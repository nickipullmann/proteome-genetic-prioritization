# Supplementary figure: HSD17B12 in GSE165816 foot skin (chemistry-adjusted results).
#
# Reads existing outputs only (nothing is recomputed or overwritten):
#   GSE165816_footskin_pseudobulk_per_donor.csv            - per-donor whole-skin HSD17B12 CPM (panel A dots, medians)
#   GSE165816_footskin_HSD17B12_chemistry_models.csv       - lm(log2(CPM+1) ~ group + V3 share) (panel A labels)
#   GSE165816_footskin_celltype_stats_chemistry_adjusted.csv - within-type lm(log2(CPM+1) ~ group + V3 share_t) (panel B)
# Fold change = 2^coefficient; 95% CI = 2^(CI on the log2 scale).
#
# Panel A: one dot per donor (observed CPM, jittered), line = group median; numbers above disease groups
#          = chemistry-adjusted fold change vs healthy and P.
# Panel B: chemistry-adjusted fold change vs healthy within each structural cell type, 95% CI, log x axis.
#
# Usage: Rscript supp_fig_HSD17B12.R
# Output: supp_fig_HSD17B12.pdf, supp_fig_HSD17B12.png (300 dpi), 7 x 3.5 in.

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(ragg) })

FONT <- "Arial"
groups <- c("Healthy", "Diabetic (no DFU)", "DFU healer", "DFU non-healer")
group_lab <- c("Healthy", "Diabetic\n(no ulcer)", "Healing\nDFU", "Non-healing\nDFU")
# Purples: light = healing, dark = non-healing (told apart by lightness); grey for healthy and diabetic without ulcer
col_group <- c("Healthy" = "grey45", "Diabetic (no DFU)" = "grey45", "DFU healer" = "#937BC1", "DFU non-healer" = "#4C397B")

fmt_p <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 0),
                     ifelse(p < 0.01, sprintf("%.3f", p), sprintf("%.2f", p)))

# ---- Panel A ------------------------------------------------------------------
don <- fread("GSE165816_footskin_pseudobulk_per_donor.csv")[, group := factor(group, groups)]
n_by <- don[, .N, by = group][order(group)]
x_lab <- setNames(paste0(group_lab, "\nn = ", n_by$N), as.character(n_by$group))
med <- don[, .(median = median(HSD17B12_CPM)), by = group]

mod <- fread("GSE165816_footskin_HSD17B12_chemistry_models.csv")[model == "adjusted: ~ group + V3 share" & grepl("^group", term)]
mod[, group := factor(sub("^group", "", term), groups)]
mod[, label := sprintf("%.2f\nP = %s", 2^estimate_log2, fmt_p(p))]
y_top <- max(don$HSD17B12_CPM) * 1.13

set.seed(1)
pA <- ggplot(don, aes(group, HSD17B12_CPM)) +
  geom_errorbar(data = med, aes(x = group, ymin = median, ymax = median), inherit.aes = FALSE,
                width = 0.55, linewidth = 0.6, colour = "black") +
  geom_jitter(aes(fill = group), width = 0.14, height = 0, shape = 21, size = 2.1, stroke = 0.3,
              colour = "white", show.legend = FALSE) +
  geom_text(data = mod, aes(x = group, y = y_top, label = label), inherit.aes = FALSE,
            family = FONT, size = 2.4, lineheight = 0.95) +
  annotate("text", x = 1, y = y_top, label = "1.00\n(reference)", family = FONT,
           size = 2.4, lineheight = 0.95) +
  scale_fill_manual(values = col_group) +
  scale_x_discrete(labels = x_lab) +
  scale_y_continuous(limits = c(0, y_top * 1.06), expand = expansion(mult = c(0, 0))) +
  labs(x = NULL, y = "HSD17B12 (counts per million)")

# ---- Panel B ------------------------------------------------------------------
types <- c("Fibroblast" = "Fibroblasts", "Pericyte/SMC" = "Pericytes/smooth muscle",
           "Vascular endothelial" = "Vascular endothelial cells", "Keratinocyte" = "Keratinocytes",
           "Sweat gland" = "Sweat gland")
ct <- fread("GSE165816_footskin_celltype_stats_chemistry_adjusted.csv")[
  measure == "HSD17B12 log2(CPM+1)" & model == "adjusted" &
  comparison %in% c("DFU healer vs Healthy", "DFU non-healer vs Healthy") & major_type %in% names(types)]
stopifnot(nrow(ct) == 2 * length(types), all(ct$cov_in_model))
ct[, `:=`(type = factor(types[major_type], rev(types)),
          group = factor(sub(" vs Healthy", "", comparison), c("DFU non-healer", "DFU healer")),
          fc = 2^est, lo = 2^ci_low, hi = 2^ci_high)]

pd <- position_dodge(width = 0.55)
pB <- ggplot(ct, aes(fc, type, colour = group)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.4, colour = "grey40") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, orientation = "y", linewidth = 0.6, position = pd) +
  geom_point(size = 2, position = pd) +
  scale_colour_manual(values = col_group[c("DFU healer", "DFU non-healer")],
                      breaks = c("DFU healer", "DFU non-healer"), labels = c("Healing DFU", "Non-healing DFU")) +
  scale_x_continuous(trans = "log2", breaks = c(0.4, 0.6, 0.8, 1, 1.25), labels = c("0.4", "0.6", "0.8", "1", "1.25")) +
  labs(x = "Fold change vs. healthy (95% CI)\nadjusted for sequencing chemistry", y = NULL, colour = NULL) +
  theme(legend.position = "top", legend.justification = "left", legend.margin = margin(0, 0, 0, 0),
        legend.key.width = unit(10, "pt"))

# ---- Assemble -----------------------------------------------------------------
th <- theme_classic(base_size = 8, base_family = FONT) +
  theme(panel.grid = element_blank(), plot.background = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA),
        axis.text = element_text(colour = "black", size = 7), axis.line = element_line(linewidth = 0.4),
        axis.ticks = element_line(linewidth = 0.4), plot.subtitle = element_text(size = 6.5, colour = "grey25"),
        legend.text = element_text(size = 7),
        plot.tag = element_text(face = "bold", size = 11, family = FONT))
fig <- (pA + th) + (pB + th + theme(legend.position = "top", legend.justification = "left", axis.title.x = element_text(face = "bold"))) +
  plot_layout(widths = c(1, 1.05)) + plot_annotation(tag_levels = "A", theme = theme(plot.background = element_rect(fill = "white", colour = NA)))

# PDF: base pdf() device (cairo_pdf needs X11 libraries not installed here). "Arial" is mapped to R's
# built-in ArialMT definition: text is set as ArialMT (Helvetica metrics, which Arial matches); the font is
# referenced, not embedded, so the viewer supplies Arial. To embed for journal upload: grDevices::embedFonts()
# (needs Ghostscript) or re-save from Illustrator/Acrobat.
if (!"Arial" %in% names(pdfFonts())) pdfFonts(Arial = pdfFonts()$ArialMT)
ggsave("supp_fig_HSD17B12.pdf", fig, width = 7, height = 3.5, device = pdf, useDingbats = FALSE)
ggsave("supp_fig_HSD17B12.png", fig, width = 7, height = 3.5, dpi = 300, device = agg_png, bg = "white")
print(ct[order(type, group), .(type, group, fc = round(fc, 2), lo = round(lo, 2), hi = round(hi, 2), p = signif(p, 2))])
print(mod[, .(group, label)])
