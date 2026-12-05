# scripts/utils_schematic.R
# Purpose: Data preparation and drawing for the model schematic (summary figure,
# panel a). Drawn with grid in millimetre coordinates at final printed size.
# Requires scripts/utils_figure.R to be sourced first.

suppressPackageStartupMessages({
  library(grid)
  library(scales)
})

# ---------------------------------------------------------------------------
# Data: the same parameter objects the simulation engine uses.
# ---------------------------------------------------------------------------
prepare_schematic_data <- function() {
  cfg <- config::get(file = here::here("config.yml"))
  alphas <- readRDS(here::here("data", "params", "phenotype_alphas.rds"))
  yields <- readRDS(here::here("data", "params", "yield_betas.rds"))

  keys <- names(PHENO_KEYS)
  miss <- c(setdiff(keys, names(alphas)), setdiff(keys, names(yields)))
  if (length(miss) > 0) stop("Schematic inputs missing phenotypes: ", paste(unique(miss), collapse = ", "))
  if (any(!is.finite(alphas[keys])) || any(alphas[keys] <= 0)) stop("Phenotype alphas must be positive.")

  share <- alphas[keys] / sum(alphas[keys])
  mono  <- vapply(keys, function(k) yields[[k]]$mean, numeric(1))
  if (abs(sum(share) - 1) > 1e-8) stop("Phenotype shares do not sum to 1.")
  if (any(mono < 0 | mono > 1)) stop("Monogenic probabilities must be in [0, 1].")

  ph <- data.frame(key = keys, name = unname(PHENO_KEYS[keys]),
                   share = unname(share), mono = unname(mono),
                   stringsAsFactors = FALSE)
  list(pheno = ph[match(PHENO_ORDER, ph$name), ],
       n_iter = cfg$simulation$n_iter)
}

# ---------------------------------------------------------------------------
# Drawing primitives (native units = mm). Three text styles only:
# header (TITLE_PT bold), normal (SMALL_PT), bold (SMALL_PT bold).
# ---------------------------------------------------------------------------
SCHEMATIC_H_MM <- 58
LINE_PT <- 0.5
lw <- function(pt) pt / 0.75  # points -> R lwd units (1/96 in)

TXT_STYLE <- list(header = c(TITLE_PT, 2), normal = c(SMALL_PT, 1), bold = c(SMALL_PT, 2))

tx <- function(label, x, y, style = "normal", hjust = 0, vjust = 0.5) {
  st <- TXT_STYLE[[style]]
  textGrob(label, x = x, y = y, hjust = hjust, vjust = vjust, default.units = "native",
           gp = gpar(fontfamily = FONT, fontsize = st[1], fontface = st[2], col = "black"))
}
text_w <- function(label, style = "normal") {
  convertWidth(grobWidth(tx(label, 0, 0, style)), "mm", valueOnly = TRUE)
}
box <- function(x0, y0, x1, y1, fill = "white", lty = "solid") {
  rectGrob(x0, y0, x1 - x0, y1 - y0, just = c("left", "bottom"), default.units = "native",
           gp = gpar(col = "black", fill = fill, lwd = lw(LINE_PT), lty = lty, linejoin = "mitre"))
}
seg <- function(x0, y0, x1, y1, pt = LINE_PT) {
  segmentsGrob(x0, y0, x1, y1, default.units = "native",
               gp = gpar(col = "black", lwd = lw(pt), lineend = "square"))
}
arr <- function(x0, y0, x1, y1) {
  segmentsGrob(x0, y0, x1, y1, default.units = "native",
               arrow = arrow(length = unit(1.5, "mm"), angle = 22, type = "closed"),
               gp = gpar(col = "black", fill = "black", lwd = lw(LINE_PT), linejoin = "mitre"))
}
fill_rect <- function(x, y, w, h, fill) {
  rectGrob(x, y, w, h, just = c("left", "centre"), default.units = "native",
           gp = gpar(fill = fill, col = NA))
}

# Dashed frame around the whole panel, label set into the top edge.
frame_grobs <- function(d, width_mm, height_mm) {
  lab <- sprintf("Iterated %s times, redrawing from uncertainty ranges", comma(d$n_iter))
  y_top <- height_mm - 2.5
  list(box(0.6, 0.6, width_mm - 0.6, y_top, fill = NA, lty = "33"),
       fill_rect(3.5, y_top, text_w(lab) + 2, 3.4, "white"),
       tx(lab, 4.5, y_top))
}

# A test as a small labelled box.
chip <- function(label, x, y, w = 10, h = 4.2) {
  list(box(x, y - h / 2, x + w, y + h / 2), tx(label, x + w / 2, y, hjust = 0.5))
}

STRATEGY_TESTS <- list("Panel" = "Panel", "Panel + exome reflex" = c("Panel", "Exome"),
                       "Exome-first" = "Exome")

# ---------------------------------------------------------------------------
# Content boxes
# ---------------------------------------------------------------------------
# Phenotype: bar length = share of patients; black part = share with a
# monogenic cause (share x monogenic probability).
phenotype_box <- function(d, x0, y0, x1, y1) {
  ph <- d$pheno
  ys <- seq(y1 - 10.5, by = -4.6, length.out = nrow(ph))
  name_w <- max(vapply(ph$name, text_w, numeric(1)))
  bx <- x0 + 2.5 + name_w + 3
  max_w <- x1 - bx - 9
  scale_max <- 0.40
  if (max(ph$share) > scale_max) stop("Phenotype share exceeds bar scale.")
  bh <- 1.9
  g <- list(box(x0, y0, x1, y1), tx("Phenotype", x0 + 2.5, y1 - 4.2, "header"))
  for (i in seq_len(nrow(ph))) {
    w <- max_w * ph$share[i] / scale_max
    g <- c(g, list(tx(ph$name[i], x0 + 2.5, ys[i]),
                   fill_rect(bx, ys[i], w, bh, "grey80"),
                   fill_rect(bx, ys[i], w * ph$mono[i], bh, "black"),
                   tx(percent(ph$share[i], accuracy = 1), bx + w + 1, ys[i])))
  }
  ky <- y0 + 3.4
  c(g, list(fill_rect(x0 + 2.5, ky, 3, bh, "black"), tx("Monogenic cause", x0 + 6.5, ky)))
}

# Variant glyphs: a gene drawn as a line, with the kind of change marked on it.
variant_glyph <- function(type, x, y, w = 9) {
  m <- x + w / 2
  base <- list(seg(x, y, x + w, y, 0.6))
  switch(type,
    small = c(base, list(seg(m, y - 1.4, m, y + 1.4, 1.0))),
    cnv   = c(base, list(fill_rect(m - w * 0.2, y, w * 0.4, 1.6, "black"))),
    hard  = c(base, list(rectGrob(m - w * 0.25, y, w * 0.5, 2.4, just = c("left", "centre"),
                                  default.units = "native",
                                  gp = gpar(fill = "grey75", col = "black", lwd = lw(0.4)))),
              lapply(seq(-1, 1) * w * 0.12, function(dx) seg(m + dx, y - 1.2, m + dx, y + 1.2, 0.4)))
  )
}

variant_box <- function(x0, y0, x1, y1) {
  labs <- c(small = "Small variant", cnv = "Copy number", hard = "Difficult locus")
  ys <- y1 - c(11, 18.5, 26)
  g <- list(box(x0, y0, x1, y1), tx("Causal variant", x0 + 2.5, y1 - 4.2, "header"))
  for (i in seq_along(labs)) {
    g <- c(g, variant_glyph(names(labs)[i], x0 + 3, ys[i]),
           list(tx(labs[i], x0 + 14, ys[i])))
  }
  g
}

result_box <- function(x0, y0, x1, y1, ym) {
  list(box(x0, y0, x1, y1), tx("Result", x0 + 2.5, y1 - 3.6, "header"),
       tx("Diagnosis", x0 + 2.5, ym + 9), tx("VUS", x0 + 2.5, ym + 4.5),
       tx("No finding", x0 + 2.5, ym),
       seg(x0 + 2.5, ym - 4, x1 - 2.5, ym - 4, 0.3),
       tx("Cost", x0 + 2.5, ym - 8, "bold"),
       tx("Calculate", x0 + 2.5, ym - 12),
       tx("accrued cost", x0 + 2.5, ym - 15.5))
}

# ---------------------------------------------------------------------------
# Panel a: per-patient draw -> three strategies -> result
# ---------------------------------------------------------------------------
build_model_schematic <- function(d, width_mm = FIG_W_MM, height_mm = SCHEMATIC_H_MM) {
  # Vertical layout
  g_y0 <- 3.5; g_y1 <- height_mm - 7.5           # group boxes and result box
  b_y0 <- 6.5; b_y1 <- g_y1 - 6.5                # inner boxes
  ym <- (b_y0 + b_y1) / 2                        # main flow line
  # Horizontal layout
  G1 <- c(3, 96.5); P <- c(6, 55); V <- c(61.5, 93.5)  # per-patient group, phenotype, variant
  G2 <- c(100.5, 142.5); bus_l <- 103.5; S <- c(108, 137.5); bus_r <- 140
  R <- c(146, 167)

  g <- c(frame_grobs(d, width_mm, height_mm),
         # group boxes
         list(box(G1[1], g_y0, G1[2], g_y1), tx("Per patient", G1[1] + 2.5, g_y1 - 3.6, "header"),
              box(G2[1], g_y0, G2[2], g_y1), tx("Test strategy", G2[1] + 2.5, g_y1 - 3.6, "header")),
         phenotype_box(d, P[1], b_y0, P[2], b_y1),
         variant_box(V[1], b_y0, V[2], b_y1),
         result_box(R[1], g_y0, R[2], g_y1, ym),
         list(arr(P[2], ym, V[1], ym)))

  # Strategy boxes, stacked and centred on the flow line
  sy <- ym + c(11, 0, -11)
  bh <- 3.4
  for (i in seq_along(STRAT_LEVELS)) {
    s <- STRAT_LEVELS[i]; y <- sy[i]; tests <- STRATEGY_TESTS[[s]]
    cx <- S[1] + 2.5 + c(0, 13.5)[seq_along(tests)]
    g <- c(g, list(box(S[1], y - bh, S[2], y + bh),
                   fill_rect(S[1], y + bh + 2.2, 2.4, 2.4, STRAT_PAL[[s]]),
                   tx(s, S[1] + 3.4, y + bh + 2.2, "bold")))
    for (k in seq_along(tests)) g <- c(g, chip(tests[k], cx[k], y))
    if (length(tests) == 2) g <- c(g, list(arr(cx[1] + 10, y, cx[2], y)))
    # connectors: left bus -> box, box -> right bus
    g <- c(g, list(arr(bus_l, y, S[1], y), seg(S[2], y, bus_r, y)))
  }
  # buses and the lines that join them to the rest of the flow
  g <- c(g, list(seg(V[2], ym, bus_l, ym),
                 seg(bus_l, sy[3], bus_l, sy[1]),
                 seg(bus_r, sy[3], bus_r, sy[1]),
                 arr(bus_r, ym, R[1], ym)))

  vp <- viewport(xscale = c(0, width_mm), yscale = c(0, height_mm),
                 width = unit(width_mm, "mm"), height = unit(height_mm, "mm"))
  gTree(children = do.call(gList, g), vp = vp)
}
