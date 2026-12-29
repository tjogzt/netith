# ============================================================================
# figS7_causal_graph.R — Supplementary Figure 7
# Project : NetITH — spectral-entropy descriptor of transcription-factor networks
# Author  : NetITH Project Team
# Created : 2026-09-07
# Inputs  : results/depmap/ext_d1_causal_discovery.csv
# Outputs : results/figures/r/FigS7_causal_graph.{pdf,png}
#           + results/depmap/figS7_causal_layout.csv (preferred node coordinates)
#           + per-panel exports in results/figures/r/panels/
# Usage   : Rscript code/R/figures/figS7_causal_graph.R
# Note    : Node positions are read from results/depmap/figS7_causal_layout.csv when present;
#           otherwise a Fruchterman-Reingold layout (seed 49) is run and saved. All numbers
#           (edge count, AP-1 count, weights) are read from cache. The directed graph is an
#           exploratory ordering from a PC-style skeleton plus a LiNGAM-style residual-
#           independence rule (see scripts/03_drugs_ner/ext_d1_causal_validation.py), not
#           the full DirectLiNGAM algorithm.
# ============================================================================

.d <- getwd()
while (!file.exists(file.path(.d, "data", "collectri_network.csv")) && nchar(.d) > 1) .d <- dirname(.d)
PROJECT_ROOT <- .d
CODE_DIR <- file.path(PROJECT_ROOT, "code", "R")
source(file.path(CODE_DIR, "00_global_config.R"))
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(igraph); library(ggrepel) })

NAME <- "FigS7_causal_graph"
DEP <- file.path(RESULTS_DIR, "depmap")

cat("=== FigS7: exploratory directionality graph (PC skeleton + LiNGAM-style ordering) ===\n")

# ---- data: causal edges with inferred directions ----------------------------
edges <- fread(file.path(DEP, "ext_d1_causal_discovery.csv"))
stopifnot(nrow(edges) > 0, all(c("var1", "var2", "pearson_r", "direction") %in% names(edges)))
edges[, c("from", "to") := tstrsplit(direction, "\u2192", fixed = TRUE)]
edges[, `:=`(from = trimws(from), to = trimws(to))]
edges[, w := abs(pearson_r)]
edges[, ap1 := grepl("JUN|FOS|ATF", from)]      # AP-1-family source (same rule as manuscript)

# ---- network layout (Fruchterman-Reingold; project seed) ---------------------
g <- igraph::graph_from_data_frame(edges[, .(from, to, w, ap1)], directed = TRUE)
layout_csv <- file.path(DEP, "figS7_causal_layout.csv")
if (file.exists(layout_csv)) {
  lay <- data.table::fread(layout_csv)
  stopifnot(all(c("name", "x", "y") %in% names(lay)))
  stopifnot(all(igraph::V(g)$name %in% lay$name))
  nd <- data.frame(name = igraph::V(g)$name,
                   x = lay$x[match(igraph::V(g)$name, lay$name)],
                   y = lay$y[match(igraph::V(g)$name, lay$name)])
  cat("[figS7] layout read from", layout_csv, "\n")
} else {
  set.seed(SEED)
  lo <- igraph::layout_with_fr(g, niter = 1000)
  nd <- data.frame(name = igraph::V(g)$name, x = lo[, 1], y = lo[, 2])
  cat("[figS7] layout computed by FR; writing", layout_csv, "\n")
}
nd$degree <- as.integer(igraph::degree(g)[nd$name])
if (!file.exists(layout_csv)) data.table::fwrite(nd[, c("name", "x", "y", "degree")], layout_csv)
# Label nudges: JUN, Proliferation and DrugSensitivity are the three labels whose
# ggrepel start position sat on top of incoming arrows / the node edge. Nudging
# their start positions moves them into clear white space; the remaining labels
# keep the default seed-49 placement.
nd$nudge_x <- ifelse(nd$name == "JUN", 0.35,
                     ifelse(nd$name == "Proliferation", -0.55,
                            ifelse(nd$name == "DrugSensitivity", 0.62, 0)))
nd$nudge_y <- ifelse(nd$name == "JUN", 0.30,
                     ifelse(nd$name == "Proliferation", 0.25, 0))
edf <- igraph::as_data_frame(g, what = "edges")
edf <- data.table::as.data.table(edf)
edf$x <- nd$x[match(edf$from, nd$name)]
edf$y <- nd$y[match(edf$from, nd$name)]
edf$xend <- nd$x[match(edf$to, nd$name)]
edf$yend <- nd$y[match(edf$to, nd$name)]
edf <- edf[order(edf$w), ]                       # draw weak edges first
# shorten each edge at both node ends so arrowheads sit outside the node disc
span <- max(diff(range(nd$x)), diff(range(nd$y)))
rad <- 0.035 * span
edf[, `:=`(dx = xend - x, dy = yend - y)]
edf[, len := sqrt(dx^2 + dy^2)]
edf[, `:=`(xs = x + dx / len * rad, ys = y + dy / len * rad,
           xe = xend - dx / len * rad, ye = yend - dy / len * rad)]

pA <- ggplot() +
  geom_curve(data = edf, aes(xs, ys, xend = xe, yend = ye, colour = ap1, linewidth = w),
             curvature = 0.15, alpha = 0.90, lineend = "round",
             arrow = arrow(type = "closed", length = unit(0.14, "inches"), angle = 28)) +
  # AP-1-family edges (JUN/FOS/ATF sources) in COL_NER, matching the JUN/AP-1
  # emphasis colour used in Fig3F; COL_TCGA/COL_GDSC are reserved for cohorts.
  scale_colour_manual(values = c(`TRUE` = COL_NER, `FALSE` = COL_SIG),
                      name = NULL,
                      labels = c(`TRUE` = "AP-1 family edge", `FALSE` = "other edge")) +
  scale_linewidth_continuous(range = c(0.45, 2.2), name = NULL,
                             labels = function(x) sprintf("|r| = %.2f", x),
                             guide = guide_legend(override.aes = list(colour = COL_REF))) +
  geom_point(data = nd, aes(x, y, size = degree), shape = 21, fill = COL_NETITH,
             colour = COL_NETITH, alpha = 0.85) +
  scale_size_continuous(range = c(4, 10), breaks = c(2, 4, 6), name = "Node degree") +
  geom_text_repel(data = nd, aes(x, y, label = name), size = FONT_BASE/.pt,
                  fontface = "bold", seed = SEED, box.padding = 0.55,
                  point.padding = 0.55, point.size = 7.0,
                  force = 8, force_pull = 0,
                  nudge_x = nd$nudge_x, nudge_y = nd$nudge_y,
                  min.segment.length = Inf,
                  segment.colour = COL_NS, segment.size = 0.3,
                  max.overlaps = Inf) +
  coord_equal(xlim = range(nd$x) + c(-1, 1) * 0.25 * diff(range(nd$x)),
              ylim = range(nd$y) + c(-1, 1) * 0.25 * diff(range(nd$y))) +
  labs(title = sprintf("PC skeleton + LiNGAM-style ordering: %d edges\n(%d/%d with AP-1-family source)",
                      nrow(edges), sum(edges$ap1), nrow(edges))) +
  theme_void(base_size = FONT_BASE) +
  theme_fig1_legend() +
  theme(legend.position = "right", legend.direction = "vertical",
        legend.box = "vertical", legend.spacing.y = unit(0.25, "cm"),
        legend.title = element_text(size = FONT_BASE),
        legend.text = element_text(size = FONT_BASE),
        plot.title = element_text(size = FONT_TITLE, face = "bold", hjust = 0.5,
                                  lineheight = 1.25),
        plot.margin = margin(2, 2, 2, 2, "mm"))

save_fig(pA, NAME, height_mm = 140, width_mm = 174)
save_panels(list(pA), NAME)

cat(sprintf("  %d directed edges, %d nodes\n", nrow(edges), igraph::vcount(g)))
cat(sprintf("  AP-1-family edges (source in JUN/FOS/ATF): %d / %d\n",
            sum(edges$ap1), nrow(edges)))
cat(sprintf("  Edge weight |r| range: %.3f - %.3f\n", min(edges$w), max(edges$w)))
cat(sprintf("  PDF: %s\n", file.path(FIG_DIR, paste0(NAME, ".pdf"))))
