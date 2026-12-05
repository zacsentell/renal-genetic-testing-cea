# scripts/utils_figure.R
# Purpose: Shared style for the main-text manuscript figure (Nephrology Dialysis
# Transplantation). Typography, strategy and phenotype order, colours, theme and
# export. Sizes come from config.yml (figures block); nothing is hardcoded here.

suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
  library(config)
  library(here)
})

FIG_CFG <- config::get(file = here::here("config.yml"))$figures
if (is.null(FIG_CFG)) stop("config.yml is missing the 'figures' block.")

FONT     <- FIG_CFG$font_family
BASE_PT  <- FIG_CFG$base_pt
TITLE_PT <- FIG_CFG$title_pt
SMALL_PT <- FIG_CFG$small_pt
TAG_PT   <- FIG_CFG$tag_pt
FIG_W_MM <- FIG_CFG$width_mm
FIG_MAX_H_MM <- FIG_CFG$max_height_mm
FIG_DPI  <- FIG_CFG$dpi

# Neutral inks
INK  <- "grey10"
INK2 <- "grey40"
RULE <- "grey70"

# Convert a font size in points to the size unit used by ggplot2 text geoms.
pt_size <- function(pt) pt / ggplot2::.pt

# ---------------------------------------------------------------------------
# Strategies: one short label set, in cost order, used in every panel.
# ---------------------------------------------------------------------------
STRAT_IDS    <- c("Panel", "Panel_Reflex_ES", "ES")
STRAT_LEVELS <- c("Panel", "Panel + exome reflex", "Exome-first")

strategy_short_label <- function(x) {
  x <- as.character(x)
  bad <- setdiff(unique(x), STRAT_IDS)
  if (length(bad) > 0) stop("Unknown strategy label(s): ", paste(bad, collapse = ", "))
  factor(STRAT_LEVELS[match(x, STRAT_IDS)], levels = STRAT_LEVELS)
}

# Same viridis colours as the rest of the project (option D, 0.15 to 0.85).
.vir <- scales::viridis_pal(option = "D", begin = 0.15, end = 0.85)(3)
STRAT_PAL <- setNames(substr(c(.vir[3], .vir[2], .vir[1]), 1, 7), STRAT_LEVELS)

# ---------------------------------------------------------------------------
# Phenotypes: display names keyed by the model's internal keys, ordered by
# pooled monogenic probability (highest first). Panels a and d share this order.
# ---------------------------------------------------------------------------
PHENO_KEYS <- c(cystic = "Cystic", tubulopathies = "Tubulopathies",
                glomerular = "Glomerular", tubulointerstitial = "Tubulointerstitial",
                CKDu = "CKDu")
PHENO_ORDER <- unname(PHENO_KEYS)

# ---------------------------------------------------------------------------
# ggplot theme for half-column data panels.
# ---------------------------------------------------------------------------
theme_ndt <- function() {
  theme_classic(base_size = BASE_PT, base_family = FONT) +
    theme(
      text          = element_text(family = FONT, colour = INK),
      # Title sits to the right of the panel tag, on the same line.
      plot.title    = element_text(size = TITLE_PT, face = "bold", hjust = 0,
                                   margin = margin(0, 0, 1.4, 4.5, unit = "mm")),
      plot.title.position = "plot",
      plot.subtitle = element_blank(),
      axis.title    = element_text(size = BASE_PT, face = "bold"),
      axis.text     = element_text(size = SMALL_PT, colour = INK),
      axis.line     = element_line(colour = INK, linewidth = 0.3),
      axis.ticks    = element_line(colour = INK, linewidth = 0.3),
      legend.text   = element_text(size = SMALL_PT),
      legend.title  = element_text(size = SMALL_PT),
      plot.tag      = element_text(size = TAG_PT, face = "bold", family = FONT),
      plot.tag.position = c(0, 1),
      plot.tag.location = "plot",
      plot.margin   = margin(8, 6, 4, 4)
    )
}

# ---------------------------------------------------------------------------
# Export: PNG preview at config dpi and vector SVG with editable text.
# `draw` is a ggplot/patchwork object, a grob, or a function that draws.
# ---------------------------------------------------------------------------
save_figure <- function(draw, path_base, width_mm, height_mm) {
  if (height_mm > FIG_MAX_H_MM) {
    stop(sprintf("Figure height %.0f mm exceeds NDT maximum %.0f mm.", height_mm, FIG_MAX_H_MM))
  }
  w_in <- width_mm / 25.4
  h_in <- height_mm / 25.4
  render <- function() {
    if (is.function(draw)) {
      draw()
    } else if (inherits(draw, "grob")) {
      grid::grid.newpage(); grid::grid.draw(draw)
    } else {
      print(draw)
    }
  }
  # PNG: Quartz on macOS (no XQuartz needed), cairo elsewhere.
  use_quartz <- isTRUE(capabilities("aqua"))
  png(paste0(path_base, ".png"), width = w_in, height = h_in, units = "in",
      res = FIG_DPI, bg = "white", type = if (use_quartz) "quartz" else "cairo")
  render(); invisible(dev.off())
  # SVG: svglite keeps text as editable text in the named font family.
  svglite::svglite(paste0(path_base, ".svg"), width = w_in, height = h_in, bg = "white",
                   system_fonts = list(sans = FONT))
  render(); invisible(dev.off())
  for (ext in c(".png", ".svg")) {
    if (!file.exists(paste0(path_base, ext))) stop("Export failed: ", path_base, ext)
  }
  invisible(paste0(path_base, c(".png", ".svg")))
}
