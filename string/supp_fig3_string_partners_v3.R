#!/usr/bin/env Rscript
# supp_fig3_string_partners_v3.R  (2026-12-07)
#
# Supplementary Fig. 3, v3: STRING interaction partners of ARG1 and HSD17B12 (top 20 per protein
# from string_partners_top20.tsv, STRING v12.5), restyled to match panel B of cm_network_AB_final.
# ARG1 partners GATM, ACY1, HAL, TP53 and RETNLB are intentionally not shown.
#
#   layout : force-directed (Fruchterman-Reingold), one cluster per hub, side by side. Links used:
#            hub-partner, plus STRING v12.5 partner-partner links (combined score >= 0.7, local files
#            in string_v12.5_files/) among the shown partners of the same hub, so partners that
#            interact cluster together. Spoke angles are then spread halfway to even spacing so no
#            spoke runs over another partner. Distance from the hub carries no meaning.
#   partner-partner links: drawn thin and very light grey, behind the hub links.
#   labels : each partner label sits on the outer side of its node, continuing its spoke; where that
#            spot is taken it turns by up to 90 degrees (15-degree steps). Label boxes are measured
#            (Arial metrics) and the script stops if any label overlaps another label, a node or a
#            hub link. Light partner links may pass under a label; a white halo keeps it readable.
#   marks  : hubs = dark blue downward triangles with bold dark blue labels (panel B); partners =
#            small circles coloured by functional group, plain dark grey labels (panel B settings).
#   hub links: dark grey, opaque; solid if the curated-database channel is the
#            largest, dashed if text mining is (script stops on any other leading channel); width by
#            combined score on panel B's exact scale (limits 0.7-0.999, its range, breaks 0.7/0.8/0.9).
#   legends: below the plot, panel B fonts, titles to the left: Group (keys in two rows), then
#            Evidence and Combined score side by side on one row (the score legend is dropped if all
#            hub links are >= 0.9).
#   size   : 7 in wide, Arial; partner labels 6 pt, hub labels 7 pt, legend text and titles 6.5 pt.
#
# Checks before plotting: every listed partner is in that protein's top 20, and every top-20
# partner is either listed or in the omitted set.
# Output (this folder): supp_fig3_string_partners_v3.pdf, supp_fig3_string_partners_v3.png (300 dpi).
# Usage: Rscript supp_fig3_string_partners_v3.R

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrepel); library(igraph) })
# Set to the folder with this script and the STRING v12.5 downloads (string_v12.5_files/); outputs are written here.
here <- "/path/to/string"
tab <- fread(file.path(here, "string_partners_top20.tsv"))
SEED <- 1

groups <- list(
  ARG1 = list(
    "Repair (M2) macrophages"     = c("IL10", "IL4", "STAT6", "MRC1"),
    "Arginine supply, polyamines" = c("SLC7A2", "SRM", "ODC1", "AZIN2"),
    "Urea cycle, ornithine"       = c("OTC", "ASL", "OAT", "ARG2"),
    "Nitric oxide"                = c("NOS1", "NOS2", "NOS3")),
  HSD17B12 = list(
    "Very-long-chain fatty acid elongation" = c("TECR", paste0("ELOVL", 1:7), paste0("HACD", 1:4), "SCD"),
    "Sex-steroid synthesis" = c("HSD17B1", "HSD17B2", "HSD17B7", "HSD17B8", "CYP19A1", "AKR1C3", "DHRS11")))
omit <- list(ARG1 = c("GATM", "ACY1", "HAL", "TP53", "RETNLB"), HSD17B12 = character(0))
grp_cols <- c("Repair (M2) macrophages" = "#C46A6A", "Arginine supply, polyamines" = "#D89A3C",
              "Urea cycle, ornithine" = "#5E9C6E", "Nitric oxide" = "#5B86B8",
              "Very-long-chain fatty acid elongation" = "#4F8FA8", "Sex-steroid synthesis" = "#B0779E")

# ---------------------------------------------------------------- checks
for (q in names(groups)) {
  listed <- unlist(groups[[q]], use.names = FALSE)
  top <- tab[query == q, partner]
  not_in_top <- setdiff(listed, top)
  unlisted <- setdiff(top, c(listed, omit[[q]]))
  dup <- listed[duplicated(listed)]
  cat(sprintf("%s: %d listed, %d in top 20; listed but not in top 20: %s; in top 20 but not listed or omitted: %s%s\n",
              q, length(listed), length(top), if (length(not_in_top)) paste(not_in_top, collapse = ", ") else "none",
              if (length(unlisted)) paste(unlisted, collapse = ", ") else "none",
              if (length(dup)) paste0("; listed twice: ", paste(dup, collapse = ", ")) else ""))
  if (length(not_in_top) || length(dup)) stop("partner list does not match the TSV for ", q)
}
channels <- c("textmining", "experiments", "databases", "coexpression", "neighborhood", "fusion", "cooccurrence")
tab[, top_channel := channels[max.col(as.matrix(.SD), ties.method = "first")], .SDcols = channels]

# ---------------------------------------------------------------- partner-partner links (local STRING v12.5)
shown <- rbindlist(lapply(names(groups), function(q)
  data.table(hub = q, partner = unlist(groups[[q]], use.names = FALSE))))
shown <- merge(shown, tab[, .(hub = query, partner, sid = partner_string_id)], by = c("hub", "partner"))
id_file <- tempfile(fileext = ".txt"); writeLines(unique(shown$sid), id_file)
lk <- fread(cmd = sprintf("gzip -dc '%s' | awk 'NR==FNR{k[$1]; next} ($1 in k) && ($2 in k) && $3 >= 700 && $1 < $2' '%s' -",
                          file.path(here, "string_v12.5_files", "9606.protein.links.v12.5.txt.gz"), id_file),
            header = FALSE, col.names = c("s1", "s2", "score"))
pp_links <- merge(merge(lk, shown[, .(s1 = sid, hub, p1 = partner)], by = "s1", allow.cartesian = TRUE),
                  shown[, .(s2 = sid, hub2 = hub, p2 = partner)], by = "s2", allow.cartesian = TRUE)[hub == hub2]
pp_links[, score := score / 1000]
cat("partner-partner links (score >= 0.7, same hub):",
    paste(sprintf("%s %d", names(groups), sapply(names(groups), function(q) sum(pp_links$hub == q))), collapse = ", "),
    sprintf("(total %d)\n", nrow(pp_links)))
cat("  of these, between partners of different groups:",
    sum(mapply(function(q, a, b) { g <- groups[[q]]; names(g)[sapply(g, `%in%`, x = a)] != names(g)[sapply(g, `%in%`, x = b)] },
               pp_links$hub, pp_links$p1, pp_links$p2)), "\n")

# ---------------------------------------------------------------- layout
HUB_GAP <- 100 * pi / 180   # angle around each hub kept free of spokes, for the hub label
layout_hub <- function(q) {
  g <- groups[[q]]
  mem <- rbindlist(lapply(names(g), function(k) data.table(partner = g[[k]], group = k)))
  ed <- rbind(data.table(from = q, to = mem$partner, w = 1),
              pp_links[hub == q, .(from = p1, to = p2, w = score)])
  gr <- graph_from_data_frame(ed, directed = FALSE)
  set.seed(SEED)
  xy <- layout_with_fr(gr, weights = E(gr)$w, niter = 3000)
  xy <- xy / median(sqrt(rowSums(sweep(xy, 2, xy[V(gr)$name == q, ])^2))[V(gr)$name != q])   # median spoke = 1
  # keep each partner's FR distance and angular order, but move the angles halfway to even spacing
  # so no spoke runs over another partner
  h <- which(V(gr)$name == q); pp <- setdiff(seq_len(nrow(xy)), h)
  dx <- xy[pp, 1] - xy[h, 1]; dy <- xy[pp, 2] - xy[h, 2]
  rad <- sqrt(dx^2 + dy^2); ang <- atan2(dy, dx); o <- order(ang)
  # start the sweep just after the largest free gap, and keep HUB_GAP of that gap open for the hub label
  sa <- ang[o]; gaps <- diff(c(sa, sa[1] + 2 * pi)); k <- which.max(gaps)
  sw <- (c(sa, sa + 2 * pi)[(k + 1):(k + length(sa))] - sa[k %% length(sa) + 1])  # 0 .. span, in order
  span <- max(sw); target <- 2 * pi - HUB_GAP - (2 * pi - HUB_GAP) / length(sa)
  even <- seq(0, target, length.out = length(sa))
  new <- sa[k %% length(sa) + 1] + 0.5 * sw * target / span + 0.5 * even
  ang[o][(k + seq_along(sa) - 1) %% length(sa) + 1] <- new
  xy[pp, ] <- cbind(xy[h, 1] + rad * cos(ang), xy[h, 2] + rad * sin(ang))
  xy <- prcomp(xy, center = TRUE)$x            # long axis horizontal, as panel B
  nd <- data.table(label = V(gr)$name, x = xy[, 1], y = xy[, 2])
  nd[, `:=`(x = x - x[label == q], y = y - y[label == q])]   # hub at the origin
  merge(nd, mem, by.x = "label", by.y = "partner", all.x = TRUE)[, `:=`(hub = q, is_ego = label == q)][]
}
nA <- layout_hub("ARG1"); nH <- layout_hub("HSD17B12")
CLUSTER_GAP <- 0.9        # gap between the two clusters (layout units)
nH[, x := x - min(x) + max(nA$x) + CLUSTER_GAP]
bn <- rbind(nA, nH)
bn <- merge(bn, tab[, .(query, partner, score = combined, top_channel)], by.x = c("hub", "label"),
            by.y = c("query", "partner"), all.x = TRUE)
bad <- bn[!(is_ego) & !top_channel %in% c("databases", "textmining")]
if (nrow(bad)) stop("links led by another channel: ", paste(bad$label, collapse = ", "))
ev_levels <- c("Mainly curated pathway databases", "Mainly text mining (papers that mention both proteins)")
hubs <- bn[(is_ego), .(hub, hx = x, hy = y)]
be <- merge(bn[!(is_ego)], hubs, by = "hub")[, .(x = hx, y = hy, xend = x, yend = y, score,
                                                  evidence = factor(fifelse(top_channel == "databases",
                                                                            ev_levels[1], ev_levels[2]), ev_levels))]
bn[, group := factor(group, names(grp_cols))]
pe <- merge(merge(pp_links[, .(hub, p1, p2, score)], bn[, .(hub, p1 = label, x, y)], by = c("hub", "p1")),
            bn[, .(hub, p2 = label, xend = x, yend = y)], by = c("hub", "p2"))
cat(sprintf("hub-link combined score: ARG1 %.3f-%.3f, HSD17B12 %.3f-%.3f\n",
            min(bn[hub == "ARG1" & !(is_ego), score]), max(bn[hub == "ARG1" & !(is_ego), score]),
            min(bn[hub == "HSD17B12" & !(is_ego), score]), max(bn[hub == "HSD17B12" & !(is_ego), score])))
SHOW_SCORE <- min(be$score) < 0.9

# ---------------------------------------------------------------- plot (panel B style)
PT <- function(pt) pt / .pt
`%|NA|%` <- function(a, b) unname(ifelse(is.na(a), b, a))
SB <- 0.58; NB_PT <- 6; EGO_PT <- 7; LEG_PT <- 6.5
dir_blue <- "#1F4E9C"
# panel B's combined-score scale: its links span 0.714-0.999 (ARG1, HSD17B12 and their CM neighbours)
B_MIN <- 0.714; B_MAX <- 0.999
lw_range <- c(0.2 - (B_MIN - 0.7) / (B_MAX - B_MIN) * 0.7, 0.9) * SB

FIG_W <- 7
PANEL_W <- FIG_W - 0.10
HUB_GREY <- "grey35"; PP_GREY <- "grey85"
NODE_R_IN <- 3.2 * SB / 25.4 / 2 + 0.3 * SB / 25.4 / 2     # partner circle radius (in)
TRI_R_IN <- 2.6 / 25.4 / 2 + 0.02                          # hub triangle half-size (in)
LAB_GAP_IN <- 0.025                                         # gap between node edge and its label (in)

# label boxes, in inches, from Arial metrics
txt_w <- function(x, pt, wt) systemfonts::string_width(x, family = "Arial", weight = wt, size = pt, res = 300) / 300
bn[, `:=`(lw_in = ifelse(is_ego, txt_w(label, EGO_PT, "bold"), txt_w(label, NB_PT, "normal")),
          lh_in = ifelse(is_ego, EGO_PT, NB_PT) / 72 * 1.0)]
# outward direction of each partner: from its hub through the node
bn <- merge(bn, bn[(is_ego), .(hub, hx = x, hy = y)], by = "hub")
bn[, base := atan2(y - hy, x - hx)]
bn[(is_ego), base := pi / 2]
segs <- rbind(be[, .(x, y, xend, yend, hard = TRUE)], pe[, .(x, y, xend, yend, hard = FALSE)])
tt <- seq(0, 1, length.out = 200)
SP <- segs[, .(px = x + rep(tt, each = .N) * (xend - x), py = y + rep(tt, each = .N) * (yend - y),
               hard = rep(hard, length(tt)), sid = rep(seq_len(.N), length(tt)))]
box_of <- function(nx, ny, ang, off, w, h, upi) {
  ax <- nx + cos(ang) * off * upi; ay <- ny + sin(ang) * off * upi
  hj <- (1 - cos(ang)) / 2; vj <- (1 - sin(ang)) / 2
  list(ax = ax, ay = ay, hj = hj, vj = vj, xmin = ax - hj * w * upi, xmax = ax + (1 - hj) * w * upi,
       ymin = ay - vj * h * upi, ymax = ay + (1 - vj) * h * upi)
}
# conflicts of one candidate box: other placed labels, any node, hub links (hard); partner links (soft)
conflicts <- function(bx, i, placed, upi) {
  m <- 0.012 * upi                                         # clearance (in -> data)
  lab <- placed[!is.na(xmin) & seq_len(.N) != i][xmin < bx$xmax + m & xmax > bx$xmin - m &
                                                  ymin < bx$ymax + m & ymax > bx$ymin - m, label]
  r <- ifelse(bn$is_ego, TRI_R_IN, NODE_R_IN) * upi + m
  d2 <- pmax(bx$xmin - bn$x, 0, bn$x - bx$xmax)^2 + pmax(bx$ymin - bn$y, 0, bn$y - bx$ymax)^2
  nod <- setdiff(bn$label[d2 < r^2], bn$label[i])
  inb <- SP$px > bx$xmin - m & SP$px < bx$xmax + m & SP$py > bx$ymin - m & SP$py < bx$ymax + m
  list(labels = lab, nodes = nod, hub_links = length(unique(SP$sid[inb & SP$hard])),
       partner_links = length(unique(SP$sid[inb & !SP$hard])))
}
place_labels <- function(upi) {
  L <- copy(bn)[, `:=`(ax = NA_real_, ay = NA_real_, hj = NA_real_, vj = NA_real_,
                       xmin = NA_real_, xmax = NA_real_, ymin = NA_real_, ymax = NA_real_, dev = NA_real_)]
  ord <- c(which(L$is_ego), which(!L$is_ego))
  for (i in ord) {
    devs <- if (L$is_ego[i]) seq(0, 2 * pi, length.out = 49)[-49] else c(0, rbind(1:6, -(1:6))) * pi / 12
    offs <- if (L$is_ego[i]) TRI_R_IN + LAB_GAP_IN + seq(0, 0.2, by = 0.02) else NODE_R_IN + LAB_GAP_IN + c(0, 0.03, 0.06)
    best <- NULL; best_pen <- Inf
    for (o in offs) for (d in devs) {
      bx <- box_of(L$x[i], L$y[i], L$base[i] + d, o, L$lw_in[i], L$lh_in[i], upi)
      cf <- conflicts(bx, i, L, upi)
      pen <- 1000 * (length(cf$labels) + length(cf$nodes) + cf$hub_links) + 3 * cf$partner_links +
             abs(atan2(sin(d), cos(d))) + 5 * (o - offs[1])
      if (pen < best_pen) { best_pen <- pen; best <- c(bx, dev = d) }
    }
    L[i, names(best) := best]
  }
  L
}
upi <- diff(range(bn$x)) / (PANEL_W - 1)
for (it in 1:6) {
  L <- place_labels(upi)
  xl <- range(c(L$xmin, L$xmax, L$x)) + c(-1, 1) * 0.03 * upi
  upi <- diff(xl) / PANEL_W
}
L <- place_labels(upi)
xl <- range(c(L$xmin, L$xmax, L$x)) + c(-1, 1) * 0.03 * upi; upi_final <- diff(xl) / PANEL_W
yl <- range(c(L$ymin, L$ymax, L$y)) + c(-1, 1) * 0.03 * upi
PANEL_H <- diff(yl) / upi
bn <- L

# final overlap report (box clearance 0.012 in)
rep_rows <- rbindlist(lapply(seq_len(nrow(bn)), function(i) {
  cf <- conflicts(bn[i, .(xmin, xmax, ymin, ymax)], i, bn, upi)
  data.table(label = bn$label[i], labels = length(cf$labels), nodes = length(cf$nodes),
             hub_links = cf$hub_links, partner_links = cf$partner_links, dev_deg = round(bn$dev[i] * 180 / pi))
}))
cat(sprintf("overlap check: label-label %d, label-node %d, label-hub link %d; labels crossed by a light partner link: %d of %d\n",
            sum(rep_rows$labels), sum(rep_rows$nodes), sum(rep_rows$hub_links),
            sum(rep_rows$partner_links > 0), nrow(rep_rows)))
cat("labels turned away from straight-outward (deg):",
    paste(rep_rows[dev_deg != 0 & !label %in% names(groups), sprintf("%s %+d", label, dev_deg)], collapse = ", "), "\n")
if (sum(rep_rows$labels) + sum(rep_rows$nodes) + sum(rep_rows$hub_links) > 0) {
  print(rep_rows[labels + nodes + hub_links > 0]); stop("labels overlap")
}

p <- ggplot() +
  geom_segment(data = pe, aes(x, y, xend = xend, yend = yend), colour = PP_GREY, linewidth = 0.15) +
  geom_segment(data = be, aes(x, y, xend = xend, yend = yend, linewidth = score, linetype = evidence),
               colour = HUB_GREY) +
  {if (SHOW_SCORE) scale_linewidth(range = lw_range, limits = c(0.7, B_MAX), name = "Combined score",
                                   breaks = c(0.7, 0.8, 0.9))
   else scale_linewidth(range = rep(0.9 * SB, 2), guide = "none")} +
  scale_linetype_manual(values = setNames(c("solid", "22"), ev_levels), name = "Evidence", drop = FALSE) +
  geom_point(data = bn[!(is_ego)], aes(x, y, fill = group), shape = 21, colour = "white",
             size = 3.2 * SB, stroke = 0.3 * SB) +
  scale_fill_manual(values = grp_cols, name = "Group", drop = FALSE) +
  geom_point(data = bn[(is_ego)], aes(x, y), shape = 25, fill = dir_blue, colour = "black", size = 2.6, stroke = 0.4) +
  # labels at their computed positions; the white halo (as panel B) lets light partner links pass under the text
  geom_text_repel(data = bn[!(is_ego)], aes(ax, ay, label = label), hjust = bn[!(is_ego), hj], vjust = bn[!(is_ego), vj],
                  family = "Arial", size = PT(NB_PT), colour = "grey15", bg.colour = "white", bg.r = 0.12,
                  force = 0, force_pull = 0, max.iter = 0, segment.colour = NA, box.padding = 0, point.padding = 0,
                  max.overlaps = Inf, seed = SEED) +
  geom_text_repel(data = bn[(is_ego)], aes(ax, ay, label = label), hjust = bn[(is_ego), hj], vjust = bn[(is_ego), vj],
                  family = "Arial", fontface = "bold", size = PT(EGO_PT), colour = dir_blue, bg.colour = "white",
                  bg.r = 0.12, force = 0, force_pull = 0, max.iter = 0, segment.colour = NA, box.padding = 0,
                  point.padding = 0, max.overlaps = Inf, seed = SEED) +
  scale_x_continuous(limits = xl, expand = expansion(0)) +
  scale_y_continuous(limits = yl, expand = expansion(0)) +
  coord_equal(clip = "off") +
  guides(fill = guide_legend(override.aes = list(size = 1.9), order = 1, nrow = 2, title.position = "left"),
         linetype = guide_legend(order = 2, nrow = 1, title.position = "left",
                                 override.aes = list(linewidth = 0.5, colour = HUB_GREY),
                                 theme = theme(legend.key.width = unit(0.3, "in"))),
         linewidth = guide_legend(order = 3, nrow = 1, title.position = "left",
                                  override.aes = list(colour = HUB_GREY))) +
  theme_void(base_family = "Arial") +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        panel.widths = unit(PANEL_W, "in"), panel.heights = unit(PANEL_H, "in"),
        legend.position = "bottom", legend.box = "vertical", legend.direction = "horizontal",
        legend.box.just = "left", legend.justification = "left",
        legend.spacing.y = unit(0.03, "in"), legend.box.spacing = unit(0.08, "in"),
        legend.title = element_text(size = LEG_PT, face = "bold", margin = margin(r = 4)),
        legend.text = element_text(size = LEG_PT, margin = margin(l = 1.5, r = 3)),
        legend.key.height = unit(0.12, "in"), legend.key.width = unit(0.1, "in"),
        legend.key.spacing.x = unit(0, "pt"), legend.key.spacing.y = unit(0, "pt"),
        legend.margin = margin(0, 0, 0, 0), plot.margin = margin(4, 4, 4, 4))

# legends: row 1 = Group (two rows of keys); row 2 = Evidence and Combined score side by side
legend_of <- function(pl) { g <- ggplotGrob(pl); g$grobs[[which(g$layout$name == "guide-box-bottom")]] }
ragg::agg_png(tempfile(fileext = ".png"), width = FIG_W, height = 4, units = "in", res = 300)
leg1 <- legend_of(p + guides(linetype = "none", linewidth = "none"))
leg2 <- legend_of(p + guides(fill = "none") + theme(legend.box = "horizontal", legend.spacing.x = unit(0.15, "in")))
gp <- ggplotGrob(p + theme(legend.position = "none"))
hgt <- function(g) grid::convertHeight(grid::grobHeight(g), "in", TRUE)
wid <- function(g) grid::convertWidth(grid::grobWidth(g), "in", TRUE)
PLOT_H <- grid::convertHeight(sum(gp$heights), "in", TRUE); PLOT_W <- grid::convertWidth(sum(gp$widths), "in", TRUE)
H1 <- hgt(leg1); H2 <- hgt(leg2); W1 <- wid(leg1); W2 <- wid(leg2)
invisible(dev.off())
LEG_X <- 0.06; GAP1 <- 0.06; GAP2 <- 0.04
FIG_H <- PLOT_H + GAP1 + H1 + GAP2 + H2 + 0.05
FIG_WM <- max(PLOT_W, LEG_X + W1, LEG_X + W2)
draw_fig <- function() {
  grid::grid.newpage(); grid::grid.rect(gp = grid::gpar(fill = "white", col = NA))
  vp <- function(x, y, w, h) grid::viewport(x = grid::unit(x, "in"), y = grid::unit(y, "in"),
                                           width = grid::unit(w, "in"), height = grid::unit(h, "in"), just = c("left", "top"))
  grid::pushViewport(vp(0, FIG_H, PLOT_W, PLOT_H)); grid::grid.draw(gp); grid::popViewport()
  grid::pushViewport(vp(LEG_X, FIG_H - PLOT_H - GAP1, W1, H1)); grid::grid.draw(leg1); grid::popViewport()
  grid::pushViewport(vp(LEG_X, FIG_H - PLOT_H - GAP1 - H1 - GAP2, W2, H2)); grid::grid.draw(leg2); grid::popViewport()
}
cat(sprintf("figure: %.2f x %.2f in (content measures %.2f in wide)\n", FIG_W, FIG_H, FIG_WM))

ragg::agg_png(file.path(here, "supp_fig3_string_partners_v3.png"), width = FIG_W, height = FIG_H, units = "in",
              res = 300, background = "white")
draw_fig(); invisible(dev.off())
quartz(file = file.path(here, "supp_fig3_string_partners_v3.pdf"), type = "pdf", width = FIG_W, height = FIG_H,
       family = "Arial", bg = "white")
draw_fig(); invisible(dev.off())
cat("dashed (text mining leads): ", paste(bn[top_channel == "textmining", label], collapse = ", "), "\n")
