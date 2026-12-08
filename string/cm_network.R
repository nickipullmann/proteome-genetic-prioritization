#!/usr/bin/env Rscript
# cm_network.R  (2026-12-07)
#
# STRING v12.5 network of the whole CM proteome, Leiden modules, and where three genes fall:
#   HSD17B12, ARG1 (protective) and SLC12A2 (risk-increasing).
#
# Input
#   cm_symbols.txt (4,542 CM gene symbols, MR/twmr_pipeline/data)
#   STRING v12.5 human (9606) flat files in ./string_v12.5_files, downloaded 2026-12-07 from
#   https://stringdb-downloads.org (protein.info, protein.aliases, protein.links,
#   protein.enrichment.terms). No web API calls.
#
# Steps
#   1. Symbol -> STRING protein, in tiers; the first tier with a hit decides:
#        T1 preferred_name in protein.info
#        T2 official symbol aliases (Ensembl_HGNC_symbol, Ensembl_HGNC, BioMart_HUGO, UniProt_GN_Name)
#        T3 any other alias (synonyms, previous symbols, ...)
#      A symbol with >1 candidate protein in its deciding tier is resolved to the candidate named
#      by the most alias sources for that symbol, then the longest protein, then the lowest ID.
#      Symbols that land on the same protein become one node (all symbols kept in the label table).
#      HLA-H is treated as unmapped: its only match is an old alias of HFE, a different protein.
#   2. Links with combined_score >= 700 between mapped CM proteins (undirected, deduplicated).
#      Proteins left without links are removed.
#   3. Network statistics.
#   4. Leiden (igraph::cluster_leiden, modularity, resolution 1, edge weight = score/1000,
#      seed 1). Modules numbered M1, M2, ... by size. The 10 largest are named by their top
#      Reactome pathway (one-sided hypergeometric test, BH FDR within module; background = all
#      mapped CM proteins; pathways with 10-500 background members). STRING v12.5's enrichment
#      file has no KEGG terms (KEGG is not redistributed by STRING), so naming uses Reactome only.
#   5. Force-directed plot of the 10 largest modules (two-level layout, see step 5); only
#      within-module links with score >= 0.9 are drawn. Display only: stats/modules use >= 0.7.
#   Note: 32 symbols (e.g. GPX1, LDHB, MDH1, VEGFA) have no protein in STRING v12 human at all
#   (checked by symbol, UniProt accession and Ensembl gene ID); with HLA-H, 33 are unmapped.
#
# Outputs (this folder)
#   cm_network.png (300 dpi), cm_network.pdf, cm_network_stats.csv, cm_network_modules.csv,
#   cm_network_nodes.csv (every network protein: symbol(s), module, degree)
#   cm_network_connected.png/.pdf: same figure plus between-module lines (width ~ links >= 0.7,
#   pairs with >= 50 links); cm_network_connected_pairs.csv: the link count of each drawn pair
#   cm_network_connected_v2.png/.pdf: 12 strongest module pairs by links / (size A x size B);
#   cm_network_connected_v2_pairs.csv: every module pair ranked by that density
#   cm_network_connected_v3.png/.pdf: every module pair with >= 1 link, width 0.3-1.5 pt by that density
#   cm_network_AB.png/.pdf: panel A = connected_v3, panel B = HSD17B12/ARG1 + direct neighbours
#   cm_network_panelB_neighbors.csv: each neighbour, its module and link scores to HSD17B12/ARG1
#
# Usage: Rscript cm_network.R

gz <- function(f) paste("gzip -dc", shQuote(f))   # stream .gz without R.utils
suppressPackageStartupMessages({
  library(data.table); library(igraph); library(ggplot2); library(ggrepel); library(patchwork)
})

# Set to the folder with this script and the STRING v12.5 downloads (string_v12.5_files/); outputs are written here.
here <- "/path/to/string"
sdir <- file.path(here, "string_v12.5_files")
# CM protein list, one gene symbol per line (not distributed with this repository).
sym_file <- "/path/to/cm_symbols.txt"
SCORE_MIN <- 700
SEED <- 1
N_PLOT <- 10
HIGHLIGHT <- data.table(gene = c("HSD17B12", "ARG1", "SLC12A2"),
                        direction = c("Protective", "Protective", "Risk-increasing"))

# ---------------------------------------------------------------- 1. mapping
syms <- unique(trimws(readLines(sym_file)))
syms <- syms[syms != ""]

info <- fread(cmd = gz(file.path(sdir, "9606.protein.info.v12.5.txt.gz")), sep = "\t", quote = "",
              select = 1:3, col.names = c("id", "preferred_name", "size"))
al <- fread(cmd = gz(file.path(sdir, "9606.protein.aliases.v12.5.txt.gz")), sep = "\t", quote = "",
            col.names = c("id", "alias", "source"))
al <- al[alias %chin% syms]

official <- c("Ensembl_HGNC_symbol", "Ensembl_HGNC", "BioMart_HUGO", "UniProt_GN_Name")
cand <- rbind(
  info[preferred_name %chin% syms, .(symbol = preferred_name, id, tier = 1L)],
  al[source %chin% official, .(symbol = alias, id, tier = 2L)],
  al[, .(symbol = alias, id, tier = 3L)]
)
cand <- unique(cand)
# number of alias sources naming each symbol -> protein (used to break ties)
nsrc <- al[, .(n_sources = uniqueN(source)), by = .(symbol = alias, id)]
cand <- merge(cand, nsrc, by = c("symbol", "id"), all.x = TRUE)
cand[is.na(n_sources), n_sources := 0L]
cand <- merge(cand, info[, .(id, size)], by = "id")

any_multi <- cand[, .(n = uniqueN(id)), by = symbol][n > 1, symbol]  # >1 protein in any tier
cand <- cand[, .SD[tier == min(tier)], by = symbol]                  # deciding tier only
n_cand <- cand[, .(n_candidates = uniqueN(id), tier = tier[1]), by = symbol]
setorder(cand, symbol, -n_sources, -size, id)
map <- cand[, .SD[1], by = symbol][, .(symbol, id, tier)]
map <- merge(map, n_cand[, .(symbol, n_candidates)], by = "symbol")
map <- merge(map, info[, .(id, preferred_name)], by = "id")
# name collisions, treated as unmapped: HLA-H (HLA class I histocompatibility antigen, alpha chain H,
# UniProt P01893) matches only as an old alias of HFE (ENSP00000417404), whose UniProt accessions
# do not include P01893; HFE itself is in the CM list
NOT_MAPPED <- c("HLA-H")
map <- map[!symbol %chin% NOT_MAPPED]

unmapped <- setdiff(syms, map$symbol)
multi <- map[n_candidates > 1]
shared <- map[, .(n = .N), by = id][n > 1]
mapped_ids <- unique(map$id)

# per-node label: the CM symbol (if several CM symbols hit one protein, join them)
lab <- map[, .(label = paste(sort(symbol), collapse = "/")), by = id]

# ---------------------------------------------------------------- 2. links
lk <- fread(cmd = gz(file.path(sdir, "9606.protein.links.v12.5.txt.gz")), sep = " ",
            col.names = c("p1", "p2", "score"))
lk <- lk[score >= SCORE_MIN & p1 %chin% mapped_ids & p2 %chin% mapped_ids & p1 < p2]
lk <- unique(lk)

g <- graph_from_data_frame(lk, directed = FALSE, vertices = data.frame(name = mapped_ids))
g <- simplify(g, edge.attr.comb = "max")
n_standalone <- sum(degree(g) == 0)
g <- delete_vertices(g, degree(g) == 0)
V(g)$label <- lab$label[match(V(g)$name, lab$id)]

# ---------------------------------------------------------------- 3. stats
comp <- components(g)
stats <- data.table(
  step = c(rep("1_mapping", 7), "2_filtering", "2_filtering", rep("3_network", 5)),
  metric = c("cm_symbols_input", "symbols_mapped", "symbols_unmapped",
             "symbols_with_multiple_candidate_proteins_resolved",
             "symbols_sharing_a_protein_with_another_symbol", "unique_proteins_mapped",
             "symbols_mapped_via_synonym_alias_only",
             "links_combined_score_ge_0.7_between_mapped_proteins",
             "standalone_proteins_removed",
             "proteins", "links", "connected_groups", "largest_group_size", "mean_links_per_protein"),
  value = c(length(syms), nrow(map), length(unmapped), nrow(multi),
            sum(shared$n), length(mapped_ids), sum(map$tier == 3),
            ecount(g), n_standalone,
            vcount(g), ecount(g), comp$no, max(comp$csize), round(2 * ecount(g) / vcount(g), 2))
)
stats[, note := c(
  "unique non-empty symbols in cm_symbols.txt",
  "T1 preferred_name / T2 official-symbol alias / T3 other alias",
  paste0("no STRING v12.5 alias matches the symbol, or the only match is a name collision (",
         paste(NOT_MAPPED, collapse = ", "), ")"),
  paste0(">1 protein in the deciding tier; resolved to the protein named by most alias sources, ",
         "then longest protein, then lowest ID (", length(any_multi),
         " symbols had >1 candidate across all alias tiers)"),
  "these symbols collapse into one node per protein",
  "nodes before link filtering (background for enrichment)",
  "matched only through a synonym / previous symbol",
  "undirected, deduplicated",
  "mapped proteins with no link at combined score >= 0.7",
  "after removing standalone proteins", "combined score >= 0.7",
  "connected components", "proteins in the largest component", "2 x links / proteins")]
fwrite(stats, file.path(here, "cm_network_stats.csv"))

# ---------------------------------------------------------------- 4. Leiden + Reactome
set.seed(SEED)
cl <- cluster_leiden(g, objective_function = "modularity", resolution = 1,
                     weights = E(g)$score / 1000, n_iterations = -1)
memb <- membership(cl)
sizes <- sort(table(memb), decreasing = TRUE)
relabel <- setNames(seq_along(sizes), names(sizes))
V(g)$module <- unname(relabel[as.character(memb)])
modularity_q <- modularity(g, V(g)$module, weights = E(g)$score / 1000)

terms <- fread(cmd = gz(file.path(sdir, "9606.protein.enrichment.terms.v12.5.txt.gz")), sep = "\t", quote = "",
               col.names = c("id", "category", "term", "description"))
terms <- unique(terms[category == "Reactome Pathways" & id %chin% mapped_ids, .(id, term, description)])
term_n <- terms[, .(K = .N), by = .(term, description)][K >= 10 & K <= 500]
terms <- terms[term %chin% term_n$term]
N_bg <- length(mapped_ids)

enrich <- function(members) {
  hits <- terms[id %chin% members, .(k = .N), by = term]
  res <- merge(hits, term_n, by = "term")
  n <- length(members)
  res[, p := phyper(k - 1, K, N_bg - K, n, lower.tail = FALSE)]
  res[, fdr := p.adjust(p, "BH", n = nrow(term_n))]
  res[, fold := (k / n) / (K / N_bg)]
  setorder(res, p, -fold)
  res
}

mods <- rbindlist(lapply(seq_len(N_PLOT), function(m) {
  mem <- V(g)$name[V(g)$module == m]
  e <- enrich(mem)[1]
  data.table(module = paste0("M", m), size = length(mem),
             name = if (nrow(e) && e$fdr < 0.05) e$description else "No enriched pathway",
             source = "Reactome", term_id = e$term, enrichment_term = e$description,
             overlap = e$k, term_size_in_background = e$K,
             fold_enrichment = round(e$fold, 2), p_value = signif(e$p, 3), fdr = signif(e$fdr, 3))
}))
fwrite(mods, file.path(here, "cm_network_modules.csv"))

nodes <- data.table(string_id = V(g)$name, symbol = V(g)$label, module = paste0("M", V(g)$module),
                    degree = degree(g))
setorder(nodes, module, -degree)
fwrite(nodes, file.path(here, "cm_network_nodes.csv"))

# where the three genes are
HIGHLIGHT[, id := map$id[match(gene, map$symbol)]]
HIGHLIGHT[, status := fifelse(is.na(id), "not mapped to STRING",
                      fifelse(!id %chin% V(g)$name, "no high-confidence CM link (removed)", "in network"))]
HIGHLIGHT[, module := fifelse(status == "in network",
                              paste0("M", V(g)$module[match(id, V(g)$name)]), NA_character_)]
HIGHLIGHT[, module_name := mods$name[match(module, mods$module)]]
HIGHLIGHT[, degree := fifelse(status == "in network", degree(g)[match(id, V(g)$name)], NA_real_)]

# ---------------------------------------------------------------- 5. plot
# Display only: the layout and the drawn links do not change the network, modules or stats.
# Layout (force-directed, two levels, seed 1):
#   a. each of the 10 largest modules is laid out on its own with Fruchterman-Reingold
#      (its within-module links, score >= 0.7), keeping its natural shape; it is scaled so 90%
#      of its nodes lie within radius ~ sqrt(size), and the few outliers beyond 1.25x are pulled in;
#   b. module centres come from Fruchterman-Reingold on the module graph (edge weight = number
#      of links between modules), then discs are pushed apart until a fixed gap separates them.
# Drawn links: within-module links with combined score >= 0.9 only (gray, thin, opacity 0.15).
SHORT <- c("HSA-1474244" = "Extracellular matrix", "HSA-15869" = "Nucleotide metabolism",
           "HSA-199991" = "Membrane trafficking", "HSA-983169" = "Antigen presentation",
           "HSA-72706" = "Ribosome", "HSA-72163" = "mRNA splicing",
           "HSA-611105" = "Respiratory chain", "HSA-1640170" = "Cell cycle",
           "HSA-68877" = "Mitosis", "HSA-6805567" = "Keratinization")
mods[, short := SHORT[term_id]]
if (anyNA(mods$short)) stop("module names changed; update SHORT")
LINK_SHOW <- 900
GAP <- 0.45                                 # empty space between module discs (layout units)

top <- induced_subgraph(g, V(g)[module <= N_PLOT])
V(top)$idx <- seq_len(vcount(top))
nd <- data.table(id = V(top)$name, label = V(top)$label, module = V(top)$module, x = 0, y = 0)

# a. within-module layouts
rad <- numeric(N_PLOT)
for (m in seq_len(N_PLOT)) {
  sg <- induced_subgraph(top, V(top)[module == m])
  set.seed(SEED)
  xy <- layout_with_fr(sg, weights = E(sg)$score / 1000, niter = 2000)
  xy <- sweep(xy, 2, colMeans(xy))
  n <- vcount(sg)
  r <- sqrt(rowSums(xy^2))
  target <- sqrt(n) / sqrt(1205)              # typical radius ~ sqrt(size); largest module = 1
  pos <- xy / quantile(r, 0.9) * target       # natural FR shape, 90% of nodes within target
  r2 <- sqrt(rowSums(pos^2)); cap <- 1.25 * target
  pos[r2 > cap, ] <- pos[r2 > cap, ] / r2[r2 > cap] * cap   # pull in the few far outliers
  rad[m] <- max(sqrt(rowSums(pos^2)))         # module footprint used to keep modules apart
  nd[V(sg)$idx, `:=`(x = pos[, 1], y = pos[, 2])]
}

# b. module positions
mg <- contract(top, V(top)$module, vertex.attr.comb = "ignore")
E(mg)$weight <- 1
mg <- simplify(mg, remove.loops = TRUE, edge.attr.comb = "sum")
set.seed(SEED)
cxy <- layout_with_fr(mg, weights = log1p(E(mg)$weight))
cxy <- sweep(cxy, 2, colMeans(cxy)) / max(abs(cxy)) * 2
for (it in 1:2000) {                         # push overlapping discs apart (keeps the FR arrangement)
  moved <- FALSE
  for (i in 1:(N_PLOT - 1)) for (j in (i + 1):N_PLOT) {
    d <- cxy[j, ] - cxy[i, ]; dist <- sqrt(sum(d^2)); need <- rad[i] + rad[j] + GAP
    if (dist < need) {
      u <- if (dist > 0) d / dist else c(1, 0)
      shift <- (need - dist) / 2 * u
      cxy[i, ] <- cxy[i, ] - shift; cxy[j, ] <- cxy[j, ] + shift; moved <- TRUE
    }
  }
  if (!moved) break
  cxy <- cxy * 0.995 + 0                       # gentle pull inwards keeps the arrangement compact
}
cxy <- sweep(cxy, 2, colMeans(cxy))
nd[, `:=`(x = x + cxy[module, 1], y = y + cxy[module, 2])]

el <- as_edgelist(top, names = FALSE)
keep <- V(top)$module[el[, 1]] == V(top)$module[el[, 2]] & E(top)$score >= LINK_SHOW
el <- el[keep, , drop = FALSE]
ed <- data.table(x = nd$x[el[, 1]], y = nd$y[el[, 1]], xend = nd$x[el[, 2]], yend = nd$y[el[, 2]])

pal <- c("#6FA3D6", "#F0A25E", "#7DBB78", "#CC86B6", "#B89D78",
         "#73BDB8", "#D9B93F", "#9A86C9", "#DB857B", "#97B35E")
darken <- function(col, f = 0.62) rgb(t(col2rgb(col) * f), maxColorValue = 255)
nd[, col := pal[module]]

# module labels just outside each disc: try 24 positions around it and keep the one whose
# (estimated) text box overlaps no disc and no earlier label, preferring the outward side
CHAR_IN <- 2.9 * .pt / 72 * 0.54              # approx. bold Arial character width (in) at size 2.9
LINE_IN <- 2.9 * .pt / 72 * 1.20              # line height (in)
PANEL_IN <- c(6.8, 4.55)                       # usable panel (in) on the 7 x 5 canvas
# fixed plot limits: node extent + room for labels; with coord_equal this fixes data units per inch
PAD <- 0.85
ex <- list(x = range(nd$x) + c(-PAD, PAD), y = range(nd$y) + c(-PAD * 0.55, PAD * 0.55))
upi <- max(diff(ex$x) / PANEL_IN[1], diff(ex$y) / PANEL_IN[2])
# re-centre the shorter axis so the panel is filled
if (diff(ex$x) / PANEL_IN[1] < upi) ex$x <- mean(ex$x) + c(-1, 1) * upi * PANEL_IN[1] / 2
if (diff(ex$y) / PANEL_IN[2] < upi) ex$y <- mean(ex$y) + c(-1, 1) * upi * PANEL_IN[2] / 2

nodes_in_box <- function(x, y, w, h, which = NULL, pad = 0.03 * upi) {
  d <- if (is.null(which)) nd else nd[module %in% which]
  sum(abs(d$x - x) < w / 2 + pad & abs(d$y - y) < h / 2 + pad)
}
box_clash <- function(done, lx, ly, w, h)       # overlaps with labels placed earlier
  if (!nrow(done)) 0 else sum(abs(done$x - lx) < (done$w + w) / 2 + 0.03 * upi &
                              abs(done$y - ly) < (done$h + h) / 2 + 0.02 * upi)
outside <- function(lx, ly, w, h)
  (lx - w / 2 < ex$x[1]) + (lx + w / 2 > ex$x[2]) + (ly - h / 2 < ex$y[1]) + (ly + h / 2 > ex$y[2])

# module labels: 36 directions around each module; in each, the closest spot clear of the module's
# nodes; keep the one that covers fewest other nodes, hits no label, stays inside the frame,
# preferring close spots on the side facing away from the plot centre
lab_m <- data.table(module = seq_len(N_PLOT), label = mods$short, cx = cxy[, 1], cy = cxy[, 2], r = rad)
lab_m[, `:=`(w = nchar(label) * CHAR_IN * upi, h = LINE_IN * upi, x = NA_real_, y = NA_real_)]
for (i in order(-lab_m$r)) {
  best <- Inf; out <- atan2(lab_m$cy[i], lab_m$cx[i]); w <- lab_m$w[i]; h <- lab_m$h[i]
  for (a in seq(0, 2 * pi, length.out = 37)[-37]) {
    # smallest distance at which the text box clears its own module's nodes
    for (d in seq(0, 3 * upi, by = 0.02 * upi)) {
      lx <- lab_m$cx[i] + cos(a) * d; ly <- lab_m$cy[i] + sin(a) * d
      if (nodes_in_box(lx, ly, w, h, which = i) == 0) break
    }
    others <- nodes_in_box(lx, ly, w, h, which = setdiff(seq_len(N_PLOT), i))
    pen <- 10 * (box_clash(lab_m[!is.na(x)], lx, ly, w, h) + outside(lx, ly, w, h)) +
      2 * others + (1 - cos(a - out)) * 0.5 + d / upi * 0.5   # prefer close, outward spots
    if (pen < best) { best <- pen; bx <- lx; by <- ly }
  }
  lab_m[i, `:=`(x = bx, y = by)]
}
lab_m[, `:=`(colour = darken(pal[module]), fontface = "bold", size = 2.9)]

dir_cols <- c("Protective" = "#1F4E9C", "Risk-increasing" = "#C0392B")
dir_shapes <- c("Protective" = 25, "Risk-increasing" = 24)
hl <- merge(HIGHLIGHT[status == "in network"], nd[, .(id, x, y)], by = "id")
hl[, `:=`(label = gene, colour = unname(dir_cols[direction]), fontface = "bold", size = 3.1)]

# gene labels: short leader from the marker, pointing away from the module centre, avoiding
# module labels, other gene labels and the frame (white halo keeps them readable over nodes)
GCHAR_IN <- 3.1 * .pt / 72 * 0.56
hl[, `:=`(w = nchar(label) * GCHAR_IN * upi, h = LINE_IN * 1.07 * upi, lx = NA_real_, ly = NA_real_)]
placed <- lab_m[, .(x, y, w, h)]
for (i in seq_len(nrow(hl))) {
  m <- as.integer(sub("M", "", hl$module[i]))
  out <- atan2(hl$y[i] - cxy[m, 2], hl$x[i] - cxy[m, 1])
  best <- Inf; w <- hl$w[i]; h <- hl$h[i]
  for (a in seq(0, 2 * pi, length.out = 37)[-37]) {
    d <- 0.22 * upi + abs(cos(a)) * w / 2 + abs(sin(a)) * h / 2
    lx <- hl$x[i] + cos(a) * d; ly <- hl$y[i] + sin(a) * d
    pen <- 10 * (box_clash(placed, lx, ly, w, h) + outside(lx, ly, w, h)) +
      0.5 * nodes_in_box(lx, ly, w, h, which = setdiff(seq_len(N_PLOT), m)) +   # own module allowed
      (1 - cos(a - out))
    if (pen < best) { best <- pen; bx <- lx; by <- ly; ba <- a }
  }
  hl[i, `:=`(lx = bx, ly = by,
             sx = x + cos(ba) * 0.09 * upi, sy = y + sin(ba) * 0.09 * upi,     # leader: marker edge
             ex_ = bx - cos(ba) * (abs(cos(ba)) * w / 2 + abs(sin(ba)) * h / 2), # ... to label edge
             ey_ = by - sin(ba) * (abs(cos(ba)) * w / 2 + abs(sin(ba)) * h / 2))]
  placed <- rbind(placed, data.table(x = bx, y = by, w = w, h = h))
}

p <- ggplot() +
  geom_segment(data = ed, aes(x, y, xend = xend, yend = yend),
               colour = "grey50", linewidth = 0.06, alpha = 0.15) +
  geom_point(data = nd, aes(x, y), fill = nd$col, colour = "white",
             shape = 21, size = 0.75, stroke = 0.04) +
  geom_text(data = lab_m, aes(x, y, label = label), colour = lab_m$colour, fontface = "bold",
            size = 2.9, family = "Arial") +
  geom_segment(data = hl, aes(sx, sy, xend = ex_, yend = ey_), colour = "black", linewidth = 0.35) +
  geom_text_repel(data = hl, aes(lx, ly, label = label), colour = hl$colour, family = "Arial",
                  fontface = "bold", size = 3.1, bg.colour = "white", bg.r = 0.15,
                  force = 0, force_pull = 0, max.iter = 0, segment.colour = NA, seed = SEED) +
  geom_point(data = hl, aes(x, y, fill = direction, shape = direction),
             colour = "black", size = 3.8, stroke = 0.5) +
  scale_fill_manual(values = dir_cols, name = NULL, drop = FALSE) +
  scale_shape_manual(values = dir_shapes, name = NULL, drop = FALSE) +
  coord_equal(clip = "off") +
  scale_x_continuous(limits = ex$x, expand = expansion(0)) +
  scale_y_continuous(limits = ex$y, expand = expansion(0)) +
  theme_void(base_family = "Arial") +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA),
        legend.position = "bottom", legend.justification = "right",
        legend.text = element_text(size = 8.5), legend.key.size = unit(0.35, "cm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0, "pt"),
        plot.margin = margin(6, 6, 6, 6))

ggsave(file.path(here, "cm_network.png"), p, width = 7, height = 5, dpi = 300,
       device = ragg::agg_png, bg = "white")
# cairo_pdf cannot find Arial on this Mac; the Quartz PDF device embeds ArialMT
quartz(file = file.path(here, "cm_network.pdf"), type = "pdf", width = 7, height = 5,
       family = "Arial", bg = "white")
print(p); invisible(dev.off())
cat("links drawn (within module, score >= ", LINK_SHOW, "): ", nrow(ed), "\n", sep = "")

# ---- connected version: same figure plus one line per module pair, between module centres,
# width ~ number of STRING links (score >= 0.7) between the two modules; pairs with < 50 skipped
MIN_PAIR <- 50
el_all <- as_edgelist(top, names = FALSE)
m1 <- V(top)$module[el_all[, 1]]; m2 <- V(top)$module[el_all[, 2]]
pairs <- data.table(a = pmin(m1, m2), b = pmax(m1, m2))[a != b, .(n_links = .N), by = .(a, b)]
pairs <- pairs[n_links >= MIN_PAIR]
pairs[, `:=`(x = cxy[a, 1], y = cxy[a, 2], xend = cxy[b, 1], yend = cxy[b, 2])]
inter_layer <- geom_segment(data = pairs, aes(x, y, xend = xend, yend = yend, linewidth = n_links),
                            colour = "grey80", lineend = "round", alpha = 0.7)
p_conn <- p + inter_layer + scale_linewidth(range = c(0.3, 4), guide = "none")
p_conn$layers <- c(p_conn$layers[length(p_conn$layers)], p_conn$layers[-length(p_conn$layers)])  # draw first (behind)
ggsave(file.path(here, "cm_network_connected.png"), p_conn, width = 7, height = 5, dpi = 300,
       device = ragg::agg_png, bg = "white")
quartz(file = file.path(here, "cm_network_connected.pdf"), type = "pdf", width = 7, height = 5,
       family = "Arial", bg = "white")
print(p_conn); invisible(dev.off())
fwrite(pairs[order(-n_links), .(module_a = paste0("M", a), name_a = mods$short[a],
                                module_b = paste0("M", b), name_b = mods$short[b], n_links)],
       file.path(here, "cm_network_connected_pairs.csv"))
cat("module pairs drawn (>= ", MIN_PAIR, " links): ", nrow(pairs), " of ",
    choose(N_PLOT, 2), "\n", sep = "")

# ---- connected v2: the 12 strongest module pairs by link density
#   density = links between A and B (score >= 0.7) / (size A x size B), so big modules don't dominate
#   lines: gray, opacity 0.3, width ~ density, drawn first (behind nodes, labels and gene markers);
#   a white mask under each gene label keeps lines from showing through it
N_PAIRS <- 12
dens <- data.table(a = pmin(m1, m2), b = pmax(m1, m2))[a != b, .(n_links = .N), by = .(a, b)]
dens[, `:=`(size_a = mods$size[a], size_b = mods$size[b])]
dens[, density := n_links / (size_a * size_b)]
setorder(dens, -density)
top_pairs <- dens[seq_len(N_PAIRS)]
top_pairs[, `:=`(x = cxy[a, 1], y = cxy[a, 2], xend = cxy[b, 1], yend = cxy[b, 2])]
mask <- hl[, .(xmin = lx - w / 2 - 0.02 * upi, xmax = lx + w / 2 + 0.02 * upi,
               ymin = ly - h / 2 - 0.01 * upi, ymax = ly + h / 2 + 0.01 * upi)]
p_c2 <- p + geom_segment(data = top_pairs, aes(x, y, xend = xend, yend = yend, linewidth = density),
                         colour = "grey55", alpha = 0.3, lineend = "round") +
  geom_rect(data = mask, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = "white", colour = NA) +
  scale_linewidth(range = c(0.6, 4.5), guide = "none")
nl <- length(p_c2$layers)
p_c2$layers <- c(p_c2$layers[c(nl - 1, nl)], p_c2$layers[seq_len(nl - 2)])   # lines, then masks, first
ggsave(file.path(here, "cm_network_connected_v2.png"), p_c2, width = 7, height = 5, dpi = 300,
       device = ragg::agg_png, bg = "white")
quartz(file = file.path(here, "cm_network_connected_v2.pdf"), type = "pdf", width = 7, height = 5,
       family = "Arial", bg = "white")
print(p_c2); invisible(dev.off())
fwrite(dens[, .(rank = .I, drawn = .I <= N_PAIRS, module_a = paste0("M", a), name_a = mods$short[a],
                module_b = paste0("M", b), name_b = mods$short[b], n_links, size_a, size_b,
                density = signif(density, 3))],
       file.path(here, "cm_network_connected_v2_pairs.csv"))

# ---- connected v3: every module pair with >= 1 link (score >= 0.7), centre to centre,
#   width 0.3-1.5 pt scaled to links / (size A x size B); light gray, opacity 0.35; drawn first
#   (behind all points, labels and highlighted genes); no masks
PT_TO_LW <- 1 / (.pt * 0.75)        # ggplot linewidth -> lwd = linewidth * .pt; lwd 1 = 1/96 in = 0.75 pt
all_pairs <- dens[n_links >= 1]
all_pairs[, `:=`(x = cxy[a, 1], y = cxy[a, 2], xend = cxy[b, 1], yend = cxy[b, 2])]
p_c3 <- p + geom_segment(data = all_pairs, aes(x, y, xend = xend, yend = yend, linewidth = density),
                         colour = "grey70", alpha = 0.35, lineend = "round") +
  scale_linewidth(range = c(0.3, 1.5) * PT_TO_LW, guide = "none")
nl <- length(p_c3$layers)
p_c3$layers <- c(p_c3$layers[nl], p_c3$layers[-nl])
ggsave(file.path(here, "cm_network_connected_v3.png"), p_c3, width = 7, height = 5, dpi = 300,
       device = ragg::agg_png, bg = "white")
quartz(file = file.path(here, "cm_network_connected_v3.pdf"), type = "pdf", width = 7, height = 5,
       family = "Arial", bg = "white")
print(p_c3); invisible(dev.off())
cat("v3 module pairs drawn (>= 1 link): ", nrow(all_pairs), " of ", choose(N_PLOT, 2), "\n", sep = "")

# ---------------------------------------------------------------- panel B + combined A|B
# Subnetwork of HSD17B12, ARG1 and all their direct neighbours in the CM network (score >= 0.7);
# every link among these proteins is drawn (width ~ combined score). Nodes coloured by module
# with the panel A colours (modules outside the 10 largest in gray); Kamada-Kawai layout.
EGO <- c("HSD17B12", "ARG1")
ego_ids <- HIGHLIGHT[gene %in% EGO, id]
nb_ids <- setdiff(unique(unlist(lapply(ego_ids, function(v) names(neighbors(g, v))))), ego_ids)
sub <- induced_subgraph(g, c(ego_ids, nb_ids))

nb_tab <- rbindlist(lapply(nb_ids, function(v) {
  sc <- sapply(ego_ids, function(e) {
    eid <- get_edge_ids(g, c(e, v), error = FALSE)
    if (eid == 0) NA_integer_ else as.integer(E(g)$score[eid])
  })
  mod <- V(g)$module[match(v, V(g)$name)]
  data.table(neighbor = V(g)$label[match(v, V(g)$name)], string_id = v,
             module = paste0("M", mod),
             module_name = if (mod <= N_PLOT) mods$short[mod] else "outside the 10 largest modules",
             score_HSD17B12 = sc[[ego_ids[EGO == "HSD17B12"]]] / 1000,
             score_ARG1 = sc[[ego_ids[EGO == "ARG1"]]] / 1000,
             links_in_subnetwork = degree(sub)[v])
}))
nb_tab[, partner_of := fifelse(!is.na(score_HSD17B12) & !is.na(score_ARG1), "both",
                       fifelse(!is.na(score_HSD17B12), "HSD17B12", "ARG1"))]
setorder(nb_tab, partner_of, -score_HSD17B12, -score_ARG1, neighbor)
setcolorder(nb_tab, c("neighbor", "partner_of", "score_HSD17B12", "score_ARG1", "module", "module_name"))
fwrite(nb_tab, file.path(here, "cm_network_panelB_neighbors.csv"))

set.seed(SEED)
bxy <- layout_with_kk(sub)                     # Kamada-Kawai (force-directed): even spacing for small graphs
bxy <- prcomp(bxy, center = TRUE)$x            # rotate so the long axis is horizontal (fits 7 x 5)
bn <- data.table(id = V(sub)$name, label = V(sub)$label, module = V(sub)$module,
                 x = bxy[, 1], y = bxy[, 2])
bn[, mod_key := fifelse(module <= N_PLOT, mods$short[pmin(module, N_PLOT)], "Other modules")]
bn[, is_ego := id %in% ego_ids]
bel <- as_edgelist(sub, names = FALSE)
be <- data.table(x = bxy[bel[, 1], 1], y = bxy[bel[, 1], 2], xend = bxy[bel[, 2], 1],
                 yend = bxy[bel[, 2], 2], score = E(sub)$score / 1000)
mod_cols <- c(setNames(pal, mods$short), "Other modules" = "grey75")
mod_cols <- mod_cols[names(mod_cols) %in% bn$mod_key]
bn[, mod_key := factor(mod_key, levels = names(mod_cols))]

pB <- ggplot() +
  geom_segment(data = be, aes(x, y, xend = xend, yend = yend, linewidth = score),
               colour = "grey60", alpha = 0.45) +
  # scale limits start at 0.7 so the key shows 0.7; the lower width is extended to match, so each
  # link keeps the width it had with limits = data range (0.2 at the lowest score, 0.9 at the highest)
  scale_linewidth(range = c(0.2 - (min(be$score) - 0.7) / diff(range(be$score)) * 0.7, 0.9),
                  limits = c(0.7, max(be$score)), name = "Combined score", breaks = c(0.7, 0.8, 0.9)) +
  geom_point(data = bn[!(is_ego)], aes(x, y, fill = mod_key), shape = 21, colour = "white",
             size = 3.2, stroke = 0.3) +
  scale_fill_manual(values = mod_cols, name = "Module", drop = TRUE) +
  geom_point(data = bn[(is_ego)], aes(x, y), shape = 25, fill = dir_cols[["Protective"]],
             colour = "black", size = 4.6, stroke = 0.5) +
  geom_text_repel(data = bn, aes(x, y, label = label, fontface = ifelse(is_ego, "bold", "plain"),
                                 size = I(ifelse(is_ego, 3.2, 2.5)),
                                 colour = I(ifelse(is_ego, dir_cols[["Protective"]], "grey15"))),
                  nudge_x = ifelse(bn$label == "HAL", -0.3, 0),   # HAL label left of its node, clear of DSC1
                  family = "Arial", bg.colour = "white", bg.r = 0.12, box.padding = 0.22,
                  point.padding = 0.12, point.size = 3.2, min.segment.length = 0, segment.colour = "grey40",
                  segment.size = 0.25, max.overlaps = Inf, seed = SEED, show.legend = FALSE) +
  coord_equal(clip = "off") +
  guides(fill = guide_legend(override.aes = list(size = 3), order = 1, nrow = 2,
                             title.position = "top"),
         linewidth = guide_legend(order = 2, nrow = 1, title.position = "top")) +
  theme_void(base_family = "Arial") +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA),
        legend.position = "bottom", legend.box = "horizontal", legend.direction = "horizontal",
        legend.box.just = "top", legend.spacing.x = unit(0.15, "cm"),
        legend.title = element_text(size = 8, face = "bold"),
        legend.text = element_text(size = 7.5), legend.key.size = unit(0.38, "cm"),
        plot.margin = margin(6, 6, 6, 6))

# panel B is wrapped as a fixed block so its bottom legend cannot change panel A's geometry.
# A_W = 6.25 reproduces panel A exactly as drawn in the earlier 14-in side-by-side version
# (checked pixel by pixel); panel B is 6 in wide with its legends below the network.
A_W <- 6.25; B_W <- 6
tag_theme <- theme(plot.tag = element_text(family = "Arial", face = "bold", size = 14))
# Panel B's fixed aspect centres it vertically, which pulls its tag down. Its own tag is kept as an
# invisible spacer (so panel B's content does not move) and a visible "B" is drawn at the height of "A"
# (glyph top 0.18 in from the figure top, measured on the 300-dpi PNG).
hidden_tag <- theme(plot.tag = element_text(family = "Arial", face = "bold", size = 14, colour = "transparent"))
pAB <- (p_c3 + labs(tag = "A") + tag_theme) +
  wrap_elements(full = pB + labs(tag = "B") + hidden_tag) +
  plot_layout(ncol = 2, widths = c(A_W, B_W))
TAG_B_X <- 6.4017; TAG_B_TOP <- 0.18            # inches from left / from top
draw_AB <- function(h = 5) {
  print(pAB)
  grid::grid.text("B", x = unit(TAG_B_X, "in"), y = unit(h - TAG_B_TOP, "in"), just = c("left", "top"),
                  gp = grid::gpar(fontfamily = "Arial", fontface = "bold", fontsize = 14))
}
ragg::agg_png(file.path(here, "cm_network_AB.png"), width = A_W + B_W, height = 5, units = "in",
              res = 300, background = "white")
draw_AB(); invisible(dev.off())
quartz(file = file.path(here, "cm_network_AB.pdf"), type = "pdf", width = A_W + B_W, height = 5,
       family = "Arial", bg = "white")
draw_AB(); invisible(dev.off())
cat("panel B: ", vcount(sub), " proteins (", length(nb_ids), " neighbours), ", ecount(sub), " links\n", sep = "")

# ---------------------------------------------------------------- report
cat("\n== stats ==\n"); print(stats[, .(metric, value)])
cat("\nmodularity:", round(modularity_q, 3), " modules:", length(sizes), "\n")
cat("\n== modules ==\n"); print(mods[, .(module, size, name, fdr)])
cat("\n== highlighted ==\n"); print(HIGHLIGHT)
cat("\nunmapped (first 30):", head(unmapped, 30), "\n")
cat("\nmulti-candidate resolved:\n"); print(multi)
