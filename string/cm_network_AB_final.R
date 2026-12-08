#!/usr/bin/env Rscript
# cm_network_AB_final.R  (2026-12-07)
#
# Print-size (7 in wide) version of cm_network_AB: panel A = CM network with module-to-module lines
# (as cm_network_connected_v3), panel B = HSD17B12 / ARG1 and their direct neighbours.
#
# Data, module assignments, colours and node layouts come unchanged from cm_network.R, which is run
# here with its own output folder redirected to a temporary directory (so this script rewrites none
# of the existing files). Only sizes are set for the 7-in print:
#   text  : module labels and HSD17B12 / ARG1 / SLC12A2 labels 7 pt bold; panel B gene labels 6 pt;
#           legend text and titles 6.5 pt; panel letters 10 pt bold
#   marks : points, triangles and link widths scaled with the panels (module-to-module lines keep
#           0.3-1.5 pt)
# Panel A's module and gene labels are re-placed for the new text size with the same rules as in
# cm_network.R. Panel B labels have leader lines only when a label sits far from its node.
#
# Output (this folder): cm_network_AB_final.png (300 dpi), cm_network_AB_final.pdf
# Usage: Rscript cm_network_AB_final.R

# Set to the folder with this script and the STRING v12.5 downloads (string_v12.5_files/); outputs are written here.
here <- "/path/to/string"
tmp <- tempfile("cm_network_run_"); dir.create(tmp)
src <- readLines(file.path(here, "cm_network.R"))
src <- sub('^here <- ".*"$', sprintf('here <- "%s"', tmp), src)    # all cm_network.R outputs -> tmp
src <- sub('^sdir <- file.path\\(here, "string_v12.5_files"\\)$',
           sprintf('sdir <- "%s"', file.path(here, "string_v12.5_files")), src)   # inputs from here
stopifnot(sum(grepl(tmp, src, fixed = TRUE)) == 1, any(grepl("^sdir <- \"/", src)))
invisible(capture.output(eval(parse(text = src), envir = globalenv())))
# Set to the folder with this script and the STRING v12.5 downloads (string_v12.5_files/); outputs are written here.
here <- "/path/to/string"
library(grid)
`%|NA|%` <- function(a, b) unname(ifelse(is.na(a), b, a))

FIG_W <- 7
PT <- function(pt) pt / .pt                  # ggplot text size (mm) for a size in pt
LW <- function(pt) pt / (.pt * 0.75)         # ggplot linewidth for a width in pt
A_W <- 3.40; B_W <- FIG_W - A_W              # panel widths (in)
TOP <- 0.24                                  # room above the panels for the letters (in)
SA <- 0.49; SB <- 0.58                      # mark scaling vs the 7-in-per-panel version

# ---------------------------------------------------------------- panel A
A_PANEL_W <- A_W - 0.06
MOD_PT <- 7; GENE_PT <- 7; LEG_PT <- 6.5
CHAR_IN <- MOD_PT / 72 * 0.63; LINE_IN <- MOD_PT / 72 * 1.25
PAD_IN <- c(0.42, 0.16)                      # room for labels around the nodes (in): x, y
spanx <- diff(range(nd$x)); spany <- diff(range(nd$y))
upi <- spanx / (A_PANEL_W - 2 * PAD_IN[1])
ex <- list(x = range(nd$x) + c(-1, 1) * PAD_IN[1] * upi, y = range(nd$y) + c(-1, 1) * PAD_IN[2] * upi)
A_PANEL_H <- diff(ex$y) / upi

nodes_in_box <- function(x, y, w, h, which = NULL, pad = 0.02 * upi) {
  d <- if (is.null(which)) nd else nd[module %in% which]
  sum(abs(d$x - x) < w / 2 + pad & abs(d$y - y) < h / 2 + pad)
}
box_clash <- function(done, lx, ly, w, h)
  if (!nrow(done)) 0 else sum(abs(done$x - lx) < (done$w + w) / 2 + 0.03 * upi &
                              abs(done$y - ly) < (done$h + h) / 2 + 0.015 * upi)
outside <- function(lx, ly, w, h)
  (lx - w / 2 < ex$x[1]) + (lx + w / 2 > ex$x[2]) + (ly - h / 2 < ex$y[1]) + (ly + h / 2 > ex$y[2])

# module labels (same rule as cm_network.R): closest spot clear of the module's own nodes in each of
# 36 directions; keep the one covering fewest other nodes, clashing with no label, inside the frame
labA0 <- data.table(module = seq_len(N_PLOT), label = mods$short, cx = cxy[, 1], cy = cxy[, 2], r = rad)
labA0[, `:=`(w = nchar(label) * CHAR_IN * upi, h = LINE_IN * upi, x = NA_real_, y = NA_real_)]
node_xy <- lapply(seq_len(N_PLOT), function(m) nd[module == m, .(x, y)])
# place module i's label given the labels already in L; angs = candidate directions from its centre
place_one <- function(L, i, angs = seq(0, 2 * pi, length.out = 49)[-49]) {
  best <- Inf; out <- atan2(L$cy[i], L$cx[i]); w <- L$w[i]; h <- L$h[i]
  own <- node_xy[[i]]; oth <- nd[module != i, .(x, y)]
  for (a in angs) {
    for (d in seq(0, 3 * upi, by = 0.015 * upi)) {
      lx <- L$cx[i] + cos(a) * d; ly <- L$cy[i] + sin(a) * d
      if (!any(abs(own$x - lx) < w / 2 + 0.02 * upi & abs(own$y - ly) < h / 2 + 0.02 * upi)) break
    }
    others <- sum(abs(oth$x - lx) < w / 2 + 0.02 * upi & abs(oth$y - ly) < h / 2 + 0.02 * upi)
    own_d <- min(sqrt((own$x - lx)^2 + (own$y - ly)^2)); oth_d <- min(sqrt((oth$x - lx)^2 + (oth$y - ly)^2))
    pen <- 100 * (box_clash(L[!is.na(x) & module != i], lx, ly, w, h) + outside(lx, ly, w, h)) +
      20 * (oth_d < own_d) + 2 * others + (1 - cos(a - out)) * 0.5 + d / upi * 4
    if (pen < best) { best <- pen; bx <- lx; by <- ly }
  }
  list(x = bx, y = by, pen = best)
}
place_modules <- function(ord) {
  L <- copy(labA0); total <- 0
  for (i in ord) { res <- place_one(L, i); L[i, `:=`(x = res$x, y = res$y)]; total <- total + res$pen }
  list(L = L, cost = total)
}
# label order matters (earlier labels take the best spots): try the size order and 40 random orders
set.seed(SEED)
orders <- c(list(order(-labA0$r)), replicate(40, sample(N_PLOT), simplify = FALSE))
runs <- lapply(orders, place_modules)
best_run <- runs[[which.min(vapply(runs, `[[`, 0, "cost"))]]
labA <- best_run$L
# requested placements (other labels stay where they are):
#   "Membrane trafficking" directly below or left of its own cluster
#   "Respiratory chain" to the left of its cluster, away from "Keratinization"
fan <- function(centre, half = 0.35) seq(centre - half, centre + half, length.out = 15)
i_mt <- match("Membrane trafficking", labA$label); i_rc <- match("Respiratory chain", labA$label)
labA[c(i_mt, i_rc), `:=`(x = NA_real_, y = NA_real_)]
# these two use their measured width (Arial Bold 7 pt); the estimate above is ~25% wide, which made
# every spot below/left of the clusters look like it crossed the frame
labA[c(i_mt, i_rc), w := systemfonts::string_width(label, family = "Arial", weight = "bold",
                                                   size = MOD_PT, res = 300) / 300 * upi]
res <- place_one(labA, i_mt, c(fan(-pi / 2), fan(pi))); labA[i_mt, `:=`(x = res$x, y = res$y)]
res <- place_one(labA, i_rc, fan(pi, 0.45));             labA[i_rc, `:=`(x = res$x, y = res$y)]
cat(sprintf("module label placement: best cost %.1f (size order %.1f)\n", best_run$cost, runs[[1]]$cost))
labA[, colour := darken(pal[module])]

hlA <- merge(HIGHLIGHT[status == "in network"], nd[, .(id, x, y)], by = "id")
hlA[, `:=`(label = gene, colour = unname(dir_cols[direction]))]
GCHAR_IN <- GENE_PT / 72 * 0.63
hlA[, `:=`(w = nchar(label) * GCHAR_IN * upi, h = LINE_IN * upi)]
placed <- labA[, .(x, y, w, h)]
for (i in seq_len(nrow(hlA))) {
  m <- as.integer(sub("M", "", hlA$module[i]))
  out <- atan2(hlA$y[i] - cxy[m, 2], hlA$x[i] - cxy[m, 1])
  best <- Inf; w <- hlA$w[i]; h <- hlA$h[i]
  for (a in seq(0, 2 * pi, length.out = 73)[-73]) {
    d <- 0.12 * upi + abs(cos(a)) * w / 2 + abs(sin(a)) * h / 2
    lx <- hlA$x[i] + cos(a) * d; ly <- hlA$y[i] + sin(a) * d
    pen <- 100 * (box_clash(placed, lx, ly, w, h) + outside(lx, ly, w, h)) +
      0.5 * nodes_in_box(lx, ly, w, h, which = setdiff(seq_len(N_PLOT), m)) + (1 - cos(a - out))
    if (pen < best) { best <- pen; bx <- lx; by <- ly; ba <- a }
  }
  hlA[i, `:=`(lx = bx, ly = by,
              sx = x + cos(ba) * 0.05 * upi, sy = y + sin(ba) * 0.05 * upi,
              ex_ = bx - cos(ba) * (abs(cos(ba)) * w / 2 + abs(sin(ba)) * h / 2),
              ey_ = by - sin(ba) * (abs(cos(ba)) * w / 2 + abs(sin(ba)) * h / 2))]
  placed <- rbind(placed, data.table(x = bx, y = by, w = w, h = h))
}

pA <- ggplot() +
  geom_segment(data = all_pairs, aes(x, y, xend = xend, yend = yend, linewidth = density),
               colour = "grey70", alpha = 0.35, lineend = "round") +
  scale_linewidth(range = LW(c(0.3, 1.5)), guide = "none") +
  geom_segment(data = ed, aes(x, y, xend = xend, yend = yend),
               colour = "grey50", linewidth = 0.06 * SA, alpha = 0.15) +
  geom_point(data = nd, aes(x, y), fill = nd$col, colour = "white",
             shape = 21, size = 0.75 * SA, stroke = 0.04 * SA) +
  geom_text(data = labA, aes(x, y, label = label), colour = labA$colour, fontface = "bold",
            size = PT(MOD_PT), family = "Arial") +
  geom_segment(data = hlA, aes(sx, sy, xend = ex_, yend = ey_), colour = "black", linewidth = 0.3) +
  geom_text_repel(data = hlA, aes(lx, ly, label = label), colour = hlA$colour, family = "Arial",
                  fontface = "bold", size = PT(GENE_PT), bg.colour = "white", bg.r = 0.15,
                  force = 0, force_pull = 0, max.iter = 0, segment.colour = NA, seed = SEED) +
  geom_point(data = hlA, aes(x, y, fill = direction, shape = direction),
             colour = "black", size = 2.3, stroke = 0.4) +
  scale_fill_manual(values = dir_cols, name = NULL, drop = FALSE) +
  scale_shape_manual(values = dir_shapes, name = NULL, drop = FALSE) +
  guides(fill = guide_legend(override.aes = list(size = 2.3))) +
  coord_equal(clip = "off") +
  scale_x_continuous(limits = ex$x, expand = expansion(0)) +
  scale_y_continuous(limits = ex$y, expand = expansion(0)) +
  theme_void(base_family = "Arial") +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        legend.position = "bottom", legend.justification = "right",
        legend.text = element_text(size = LEG_PT), legend.key.size = unit(0.13, "in"),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "pt"),
        plot.margin = margin(0, 0, 0, 0),
        panel.widths = unit(A_PANEL_W, "in"), panel.heights = unit(A_PANEL_H, "in"))

# ---------------------------------------------------------------- panel B
NB_PT <- 6; EGO_PT <- 7
pB2 <- ggplot() +
  geom_segment(data = be, aes(x, y, xend = xend, yend = yend, linewidth = score),
               colour = "grey60", alpha = 0.45) +
  scale_linewidth(range = c(0.2 - (min(be$score) - 0.7) / diff(range(be$score)) * 0.7, 0.9) * SB,
                  limits = c(0.7, max(be$score)), name = "Combined score", breaks = c(0.7, 0.8, 0.9)) +
  geom_point(data = bn[!(is_ego)], aes(x, y, fill = mod_key), shape = 21, colour = "white",
             size = 3.2 * SB, stroke = 0.3 * SB) +
  scale_fill_manual(values = mod_cols, name = "Module", drop = TRUE) +
  geom_point(data = bn[(is_ego)], aes(x, y), shape = 25, fill = dir_cols[["Protective"]],
             colour = "black", size = 2.6, stroke = 0.4) +
  geom_text_repel(data = bn, aes(x, y, label = label, fontface = ifelse(is_ego, "bold", "plain"),
                                 size = I(ifelse(is_ego, PT(EGO_PT), PT(NB_PT))),
                                 colour = I(ifelse(is_ego, dir_cols[["Protective"]], "grey15"))),
                  nudge_x = ifelse(bn$label == "HAL", -0.3,
                            c(ARG1 = -0.25, STAT6 = 0.15, ASS1 = -0.2, TGFB1 = 0.3)[bn$label] %|NA|% 0),
                  nudge_y = c(ARG1 = 0.2, STAT6 = 0.22, ASS1 = -0.18, TGFB1 = -0.12)[bn$label] %|NA|% 0,
                  family = "Arial", bg.colour = "white", bg.r = 0.12, box.padding = 0.12,
                  point.padding = 0.06, point.size = ifelse(bn$is_ego, 4, 1.8),   # labels keep clear of the triangles
                  min.segment.length = unit(0.1, "in"),       # leader only when the label is far away
                  segment.colour = "grey40", segment.size = 0.2, max.overlaps = Inf, seed = SEED,
                  force = 2, max.iter = 50000, max.time = 5,
                  show.legend = FALSE) +
  coord_equal(clip = "off") +
  guides(fill = guide_legend(override.aes = list(size = 1.9), order = 1, nrow = 2,
                             title.position = "top"),
         linewidth = guide_legend(order = 2, nrow = 1, title.position = "top")) +
  theme_void(base_family = "Arial") +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        legend.position = "bottom", legend.box = "vertical", legend.direction = "horizontal",
        legend.box.just = "left", legend.justification = "left",
        legend.spacing.y = unit(0.06, "in"), legend.box.spacing = unit(0.06, "in"),
        legend.title = element_text(size = LEG_PT, face = "bold"),
        legend.text = element_text(size = LEG_PT, margin = margin(l = 1.5, r = 3)),
        legend.key.height = unit(0.12, "in"), legend.key.width = unit(0.1, "in"),
        legend.key.spacing.x = unit(0, "pt"), legend.key.spacing.y = unit(0, "pt"),
        legend.margin = margin(0, 0, 0, 0), plot.margin = margin(0, 0, 0, 0))

# ---------------------------------------------------------------- assemble at 7 in
# panel sizes are fixed in inches (theme panel.widths / panel.heights), so each plot's full size is
# the sum of its gtable rows / columns, measured on the PNG device (Arial metrics)
B_PANEL_W <- B_W - 0.10
B_PAD_IN <- c(0.22, 0.20)                      # room for labels around panel B's nodes (in)
upiB <- diff(range(bn$x)) / (B_PANEL_W - 2 * B_PAD_IN[1])
B_PANEL_H <- diff(range(bn$y)) / upiB + 2 * B_PAD_IN[2]
pB2 <- pB2 + scale_x_continuous(limits = range(bn$x) + c(-1, 1) * B_PAD_IN[1] * upiB, expand = expansion(0)) +
  scale_y_continuous(limits = range(bn$y) + c(-1, 1) * B_PAD_IN[2] * upiB, expand = expansion(0)) +
  theme(panel.widths = unit(B_PANEL_W, "in"), panel.heights = unit(B_PANEL_H, "in"))
ragg::agg_png(tempfile(fileext = ".png"), width = FIG_W, height = 4, units = "in", res = 300)
gA <- ggplotGrob(pA); gB <- ggplotGrob(pB2)
size_in <- function(g) c(w = convertWidth(sum(g$widths), "in", TRUE), h = convertHeight(sum(g$heights), "in", TRUE))
sA <- size_in(gA); sB <- size_in(gB)
legB_w <- convertWidth(grobWidth(gB$grobs[[which(gB$layout$name == "guide-box-bottom")]]), "in", TRUE)
invisible(dev.off())
hA <- sA[["h"]]; hB <- sB[["h"]]
cat(sprintf("panel A plot %.2f x %.2f in; panel B plot %.2f x %.2f in (legend %.2f in wide)\n",
            sA[["w"]], hA, sB[["w"]], hB, legB_w))
FIG_H <- TOP + max(hA, hB) + 0.04

draw_final <- function() {
  grid.newpage()
  grid.rect(gp = gpar(fill = "white", col = NA))
  pushViewport(viewport(x = unit(0, "in"), y = unit(FIG_H - TOP, "in"), width = unit(sA[["w"]], "in"),
                        height = unit(hA, "in"), just = c("left", "top")))
  grid.draw(gA); popViewport()
  pushViewport(viewport(x = unit(A_W + 0.06, "in"), y = unit(FIG_H - TOP, "in"),
                        width = unit(sB[["w"]], "in"), height = unit(hB, "in"), just = c("left", "top")))
  grid.draw(gB); popViewport()
  # panel letters, level with each other, just above the panels
  for (L in list(c("A", 0.02), c("B", A_W + 0.06)))
    grid.text(L[1], x = unit(as.numeric(L[2]), "in"), y = unit(FIG_H - TOP + 0.03, "in"),
              just = c("left", "bottom"), gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 10))
}

ragg::agg_png(file.path(here, "cm_network_AB_final.png"), width = FIG_W, height = FIG_H, units = "in",
              res = 300, background = "white")
draw_final(); invisible(dev.off())
quartz(file = file.path(here, "cm_network_AB_final.pdf"), type = "pdf", width = FIG_W, height = FIG_H,
       family = "Arial", bg = "white")
draw_final(); invisible(dev.off())

sizes_pt <- c(`panel A module labels` = MOD_PT, `panel A gene labels` = GENE_PT,
              `panel A legend` = LEG_PT, `panel B gene labels` = NB_PT, `panel B HSD17B12/ARG1` = EGO_PT,
              `panel B legend text/titles` = LEG_PT, `panel letters` = 10)
cat(sprintf("figure: %.2f x %.2f in\n", FIG_W, FIG_H)); print(sizes_pt)
unlink(tmp, recursive = TRUE)
