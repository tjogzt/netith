# ============================================================================
# 00_global_config.R — Global configuration: project paths, NPG palette, theme, figure helpers, seed.
# Project : NetITH — spectral-entropy descriptor of transcription-factor networks
# Author  : NetITH Project Team
# Created : 2026-09-07
# Purpose : Global configuration for the NetITH R re-analysis: project paths,
#           unified NPG colour palette, journal figure canvas constants,
#           ggplot2 theme, and random seed. Loaded by every analysis/plot script.
# Inputs  : none (pure configuration)
# Outputs : side effects only (defines constants used across the pipeline)
# Usage   : source("00_global_config.R")
# Note    : All figure text is English; all documents/interaction are Chinese.
#           R >= 4.3.0; ggplot2 >= 3.4; patchwork >= 1.2
# ============================================================================

# ---- project paths (three-tier layout: data/ code/ results/) --------------
find_project_root <- function() {
  d <- getwd()
  while (!file.exists(file.path(d, "data", "collectri_network.csv")) && nchar(d) > 1) {
    d <- dirname(d)
  }
  if (!file.exists(file.path(d, "data", "collectri_network.csv"))) stop("Project root not found")
  d
}
PROJECT_ROOT <- find_project_root()
DATA_DIR    <- Sys.getenv("NETITH_DATA_DIR", unset = file.path(PROJECT_ROOT, "data"))
CODE_DIR    <- file.path(PROJECT_ROOT, "code", "R")
RESULTS_DIR <- file.path(PROJECT_ROOT, "results")
FIG_DIR     <- file.path(RESULTS_DIR, "figures", "r")           # R-generated figures
PANEL_DIR   <- file.path(RESULTS_DIR, "figures", "r", "panels") # per-panel exports

# ---- random seed (project-wide standard, see project norms) ---------------
SEED <- 49L
set.seed(SEED)
# External data-disk mount root (the directory that CONTAINS a "data/" folder).
# Override with the NETITH_DATA_DISK environment variable. When unset, pick the
# first mount that actually contains the raw inputs, so the project can move
# between disks (e.g. "/Volumes/Mac DS" after moving data between disks).
DATA_DISK <- Sys.getenv("NETITH_DATA_DISK", unset = "")
if (!nzchar(DATA_DISK)) {
  .cand <- unique(c("/Volumes/Mac DS", Sys.glob("/Volumes/*")))
  .ok <- .cand[vapply(.cand, function(d) {
    file.exists(file.path(d, "data", "gdsc_download", "GDSC2_IC50_all.csv")) ||
      file.exists(file.path(d, "data", "PSet_CTRPv2.rds"))
  }, logical(1))]
  DATA_DISK <- if (length(.ok)) .ok[[1]] else "/Volumes/Mac DS"
  rm(.cand, .ok)
}


# ---- unified Chinese palette: 墨绿—柠金 (2026-12-26) ------------------------
# Palette B (2026-12-26): one semantic palette for all source figures and Atlas.
# 墨绿 = NetITH / structural; 柠金 = GDSC / drug; 鼠尾草绿 = TCGA / clinical;
# 赭金 = NER / AP-1; 灰绿 = neutral; 浅柠金 = background points.
COL_NETITH <- "#244E45"   # NetITH (main) - 墨绿
COL_GDSC   <- "#D8B84C"   # GDSC / drug-response datasets - 柠金
COL_TCGA   <- "#7B9D83"   # TCGA / clinical datasets - 鼠尾草绿
COL_SIG    <- "#4F7264"   # signature / comparison methods - 深鼠尾草绿 (derived)
COL_NER    <- "#A9832F"   # NER / AP-1 related - 赭金 (derived)
COL_NS     <- "#89918A"   # non-significant / neutral - 灰绿
COL_REF    <- "#6F7A73"   # reference line / secondary - 深灰绿 (derived)
COL_DARK   <- "#4F5E57"   # dark neutral outline / zero-line / emphasis - 深灰绿 (derived)
COL_GREY   <- "#EFE1A2"   # background points - 浅柠金
COL_ACCENT <- "#8A7A43"   # semantic-free emphasis - 橄榄金 (derived)
COL_BLACK  <- "#000000"

# ---- named extension colours (formerly NPG_COLORS[7]/[8] direct indices) ----
COL_PHOSPHO <- "#D8B84C"  # phospho layer (figS11)
COL_MRNASI  <- "#A9832F"  # mRNAsi stemness (figS13D)
COL_EREG    <- "#7B9D83"  # EREG persister marker + DTP-up points (figS13C/D)

NPG_COLORS <- c(COL_NETITH, COL_GDSC, COL_TCGA, COL_SIG, COL_NER, COL_NS,
                COL_MRNASI, COL_EREG, COL_SIG, COL_ACCENT)

# ---- journal canvas constants (Patterns/Cell Press full width = 174 mm) ------
# Rule: target size straight out; NEVER generate large then shrink.
MM2IN      <- 1 / 25.4
PANEL_W_FULL    <- 174 * MM2IN   # 6.8504 in full width (Cell Press maximum)
PANEL_W_HALF    <-  85 * MM2IN   # single column
PANEL_W_THIRD   <-  57 * MM2IN   # one third of double column
PANEL_W_QUARTER <-  45 * MM2IN   # one quarter of double column
FONT_BASE   <- 8.5  # base font size (pt) at final print size
FONT_TITLE  <- 9    # panel titles
FONT_LABEL  <- 10   # panel letters (A/B/C, bold)

# ---- ggplot2 publication theme -------------------------------------------------
theme_pub <- function(base_size = FONT_BASE, base_family = "Arial") {
  theme_minimal(base_size = base_size, base_family = base_family) +
    theme(
      axis.line          = element_line(linewidth = 0.5, colour = "black"),
      axis.ticks         = element_line(linewidth = 0.5, colour = "black"),
      axis.text          = element_text(size = base_size, colour = "black"),
      axis.title         = element_text(size = base_size),
      legend.text        = element_text(size = base_size),
      legend.title       = element_text(size = base_size),
      legend.key.size    = unit(0.30, "cm"),
      legend.background  = element_blank(),
      panel.grid.minor   = element_blank(),
      panel.grid.major   = element_blank(),
      panel.border       = element_blank(),
      strip.text         = element_text(size = base_size, face = "bold"),
      plot.title         = element_text(size = FONT_TITLE, face = "bold"),
      plot.margin        = margin(1.5, 1.5, 1.5, 1.5, "mm")
    )
}

# ---- Figure 1 legend style: compact vertical top legend, no title -------------
theme_fig1_legend <- function() {
  theme(
    legend.position     = "top",
    legend.title        = element_blank(),
    legend.direction    = "vertical",
    legend.box.just     = "left",
    legend.key.size     = unit(0.22, "cm"),
    legend.key.height   = unit(0.12, "cm"),
    legend.key.width    = unit(0.23, "cm"),
    legend.key.spacing.y = unit(0.08, "cm"),
    legend.margin       = margin(0, 0, 0, 0),
    legend.spacing.y    = unit(0, "cm"),
    legend.background   = element_blank()
  )
}

# ---- device helpers ------------------------------------------------------------
# Save a ggplot at real double-column size: vector PDF (cairo, embedded fonts)
# + 300-dpi PNG. width_mm defaults to 180 mm; height_mm must be supplied.
save_fig <- function(plot, name, height_mm, width_mm = 174, dir = FIG_DIR) {
  stopifnot(is.numeric(height_mm), height_mm > 0, is.numeric(width_mm), width_mm > 0)
  dir.create(dir, showWarnings = FALSE)
  w_in <- width_mm * MM2IN
  h_in <- height_mm * MM2IN
  pdf_path <- file.path(dir, paste0(name, ".pdf"))
  png_path <- file.path(dir, paste0(name, ".png"))
  grDevices::cairo_pdf(pdf_path, width = w_in, height = h_in, family = "Arial")
  print(plot)
  grDevices::dev.off()
  ggplot2::ggsave(png_path, plot = plot, width = w_in, height = h_in,
                  dpi = 300, bg = "white")
  message(sprintf("[save_fig] %s: %.1f x %.1f mm (PDF + 300-dpi PNG)", name,
                  width_mm, height_mm))
  invisible(pdf_path)
}

# Export each panel ggplot (explicit list, patchwork-internal structure is
# version-fragile) as its own PDF + 300-dpi PNG for review and reassembly.
save_panels <- function(plots, name, dir = PANEL_DIR, dpi = 300) {
  stopifnot(is.list(plots), length(plots) > 0L)
  dir.create(dir, showWarnings = FALSE)
  letters <- LETTERS[seq_along(plots)]
  for (i in seq_along(plots)) {
    stopifnot(inherits(plots[[i]], "ggplot"))
    ggplot2::ggsave(file.path(dir, sprintf("%s_panel%s.pdf", name, letters[i])),
                    plot = plots[[i]], device = cairo_pdf, width = 3.5, height = 3.5, dpi = 300)
    ggplot2::ggsave(file.path(dir, sprintf("%s_panel%s.png", name, letters[i])),
                    plot = plots[[i]], dpi = dpi, width = 3.5, height = 3.5, bg = "white")
  }
  message(sprintf("[save_panels] %s: %d panels exported", name, length(plots)))
  invisible(letters)
}

# ---- small utilities --------------------------------------------------------------
`%||%` <- function(a, b) if (is.null(a)) b else a

# Format p values: scientific below 0.001, 3 decimals otherwise
fmt_p <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1),
                            sprintf("%.3f", p))

# Spearman rho with p value (two-sided), returns named vector
spearman_test <- function(x, y, method = "spearman") {
  stopifnot(is.numeric(x), is.numeric(y), length(x) == length(y))
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3) return(c(rho = NA_real_, p = NA_real_, n = sum(ok)))
  ct <- cor.test(x[ok], y[ok], method = method, exact = FALSE)
  c(rho = unname(ct$estimate), p = unname(ct$p.value), n = sum(ok))
}
