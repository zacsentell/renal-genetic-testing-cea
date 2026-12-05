# scripts/22_summary_figure.R
# Purpose: Build the main-text summary figure (Nephrology Dialysis Transplantation).
#   a  Model schematic (utils_schematic.R; also saved alone by 21_model_schematic.R)
#   b  Cost and diagnostic yield per strategy, with the efficiency frontier
#   c  Cost-effectiveness acceptability curve
#   d  Preferred strategy by phenotype and willingness to pay
#   e  Clinical actionability under the Panel strategy
# No re-simulation. All numbers come from existing outputs and config.yml.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(scales)
  library(patchwork)
  library(grid)
  library(here)
})

source(here::here("scripts", "utils_schema.R"))
source(here::here("scripts", "utils_figure.R"))
source(here::here("scripts", "utils_schematic.R"))

cfg    <- config::get(file = here::here("config.yml"))
N_ITER <- cfg$simulation$n_iter
N_PROB <- cfg$simulation$n_probands

p_in <- function(...) here::here("outputs", "results", ...)
OUT_DIR  <- p_in("summary_figure")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
OUT_BASE <- file.path(OUT_DIR, "summary_figure_main")

F_INCR   <- p_in("incremental_analysis", "base_case", "incremental_table_base_case.csv")
F_CEAC   <- p_in("uncertainty_sensitivity", "ceac", "ceac_table.csv")
F_WTP    <- p_in("supplement", "phenotype_stratified", "phenotype_wtp_winner_long.csv")
F_IMPACT <- p_in("clinical_impact", "high_impact_outcomes_by_strategy.csv")
F_OUTC   <- p_in("base_case", "summary_tables", "base_case_outcomes_by_strategy.csv")

# Layout (mm). Panel a keeps its own height; the four data panels share the rest.
TAG_STRIP_MM <- 4.5
ROW_MM       <- 60
FIG_H_MM     <- TAG_STRIP_MM + SCHEMATIC_H_MM + 2 * ROW_MM

WTP_TITLE <- "Willingness to pay per added diagnosis (CAD)"
wtp_k <- function(x) ifelse(x == 0, "$0", paste0("$", x / 1000, "k"))

# ---------------------------------------------------------------------------
# Load and validate inputs
# ---------------------------------------------------------------------------
inc <- read_csv(F_INCR, show_col_types = FALSE)
assert_required_columns(inc, c("strategy_label", "total_cost_per_proband_cad_mean",
  "total_cost_per_proband_cad_ui_low", "total_cost_per_proband_cad_ui_high",
  "diagnoses_per_proband_mean", "diagnoses_per_proband_ui_low",
  "diagnoses_per_proband_ui_high", "icpd_cad_per_additional_diagnosis_mean",
  "dominance_status"), "incremental table")
inc <- inc %>% filter(strategy_label %in% STRAT_IDS) %>%
  mutate(strategy = strategy_short_label(strategy_label))
if (nrow(inc) != length(STRAT_IDS)) stop("Incremental table must have one row per strategy.")

ceac <- read_csv(F_CEAC, show_col_types = FALSE)
assert_required_columns(ceac, c("wtp_threshold_cad", "strategy_label", "pr_cost_effective"), "CEAC table")
ceac <- ceac %>% filter(strategy_label %in% STRAT_IDS) %>%
  mutate(strategy = strategy_short_label(strategy_label))
if (any(ceac$pr_cost_effective < 0 | ceac$pr_cost_effective > 1)) stop("CEAC probabilities outside [0, 1].")
assert_probabilities_sum_to_one(ceac, "wtp_threshold_cad", "pr_cost_effective", "CEAC table", tol = 1e-3)

wtp <- read_csv(F_WTP, show_col_types = FALSE)
assert_required_columns(wtp, c("phenotype", "wtp_threshold_cad", "winner_strategy_label",
                               "winner_probability"), "phenotype WTP winners")
if (!setequal(unique(wtp$phenotype), PHENO_ORDER)) stop("Phenotype WTP table has unexpected phenotypes.")

impact <- read_csv(F_IMPACT, show_col_types = FALSE)
assert_required_columns(impact, c("strategy_label", "level", "category", "prop_of_diagnosed_mean",
                                  "prop_of_diagnosed_ui_low", "prop_of_diagnosed_ui_high"),
                        "clinical impact")
outc <- read_csv(F_OUTC, show_col_types = FALSE)
assert_required_columns(outc, c("strategy_label", "diagnoses_per_proband_mean"), "base case outcomes")

icpd <- inc %>% filter(strategy_label == "Panel_Reflex_ES") %>% pull(icpd_cad_per_additional_diagnosis_mean)
if (length(icpd) != 1 || !is.finite(icpd)) stop("Reflex ICPD missing.")

# ===========================================================================
# b. Cost and diagnostic yield
# ===========================================================================
build_panel_b <- function() {
  frontier <- inc %>% filter(dominance_status == "non_dominated") %>%
    arrange(total_cost_per_proband_cad_mean)
  lab <- inc %>% mutate(
    txt = ifelse(dominance_status == "strictly_dominated",
                 paste0(strategy, " (dominated)"), as.character(strategy)),
    hj  = c("Panel" = 1, "Panel + exome reflex" = 0, "Exome-first" = 0)[as.character(strategy)],
    nx  = c("Panel" = -0.004, "Panel + exome reflex" = 0.004, "Exome-first" = 0.004)[as.character(strategy)])
  mid <- frontier %>% summarise(x = mean(diagnoses_per_proband_mean),
                                y = mean(total_cost_per_proband_cad_mean))

  ggplot(inc, aes(diagnoses_per_proband_mean, total_cost_per_proband_cad_mean, colour = strategy)) +
    geom_errorbar(aes(ymin = total_cost_per_proband_cad_ui_low,
                      ymax = total_cost_per_proband_cad_ui_high), width = 0, linewidth = 0.4, alpha = 0.45) +
    geom_errorbar(aes(xmin = diagnoses_per_proband_ui_low, xmax = diagnoses_per_proband_ui_high),
                  orientation = "y", width = 0, linewidth = 0.4, alpha = 0.45) +
    geom_line(data = frontier, aes(group = 1), colour = "black", linewidth = 0.4) +
    geom_point(size = 2.2) +
    geom_label(data = lab, aes(x = diagnoses_per_proband_mean + nx, label = txt, hjust = hj),
               colour = "black", fill = "white", linewidth = 0, label.r = unit(0, "mm"),
               label.padding = unit(0.5, "mm"), size = pt_size(SMALL_PT), family = FONT) +
    annotate("text", x = max(inc$diagnoses_per_proband_ui_high), y = min(inc$total_cost_per_proband_cad_ui_low),
             label = paste0("Reflex vs Panel:\n", dollar(round(icpd)), " per added diagnosis"),
             hjust = 1, vjust = 0, lineheight = 0.95, size = pt_size(SMALL_PT), family = FONT) +
    scale_colour_manual(values = STRAT_PAL, guide = "none") +
    scale_x_continuous(labels = percent_format(accuracy = 1)) +
    scale_y_continuous(labels = dollar_format()) +
    labs(tag = "b", title = "Cost and diagnostic yield",
         x = "Diagnostic yield", y = "Cost per patient (CAD)") +
    theme_ndt()
}

# ===========================================================================
# c. Cost-effectiveness acceptability curve
# ===========================================================================
build_panel_c <- function() {
  w_min <- min(ceac$wtp_threshold_cad); w_max <- max(ceac$wtp_threshold_cad)
  # Label each curve where it is clear of the others: Panel and Exome-first at
  # the left end, the reflex strategy at the right end.
  lab <- bind_rows(
    ceac %>% filter(wtp_threshold_cad == w_min, strategy != "Panel + exome reflex") %>% mutate(hj = 0),
    ceac %>% filter(wtp_threshold_cad == w_max, strategy == "Panel + exome reflex") %>% mutate(hj = 1)
  )
  ggplot(ceac, aes(wtp_threshold_cad, pr_cost_effective, colour = strategy)) +
    geom_line(linewidth = 0.8) +
    geom_text(data = lab, aes(label = strategy, hjust = hj), vjust = -0.6, colour = "black",
              size = pt_size(SMALL_PT), family = FONT) +
    scale_colour_manual(values = STRAT_PAL, guide = "none") +
    scale_x_continuous(labels = wtp_k, expand = expansion(mult = c(0.01, 0.03))) +
    scale_y_continuous(labels = percent_format(), limits = c(0, 1), expand = expansion(mult = c(0, 0.04))) +
    labs(tag = "c", title = "Probability cost-effective", x = WTP_TITLE, y = "Probability") +
    theme_ndt() +
    theme(axis.title.x = element_text(hjust = 1))
}

# ===========================================================================
# d. Preferred strategy by phenotype
# ===========================================================================
build_panel_d <- function() {
  d <- wtp %>% mutate(
    strategy  = strategy_short_label(winner_strategy_label),
    phenotype = factor(phenotype, levels = rev(PHENO_ORDER)),
    wtp_lab   = factor(wtp_k(wtp_threshold_cad), levels = wtp_k(sort(unique(wtp_threshold_cad)))),
    txt_col   = ifelse(strategy == "Panel", "black", "white"))
  ggplot(d, aes(wtp_lab, phenotype, fill = strategy)) +
    geom_tile(colour = "white", linewidth = 0.8) +
    geom_text(aes(label = percent(winner_probability, accuracy = 1), colour = txt_col),
              size = pt_size(SMALL_PT), family = FONT) +
    scale_fill_manual(values = STRAT_PAL, guide = "none") +
    scale_colour_identity() +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    labs(tag = "d", title = "Preferred strategy by phenotype", x = WTP_TITLE, y = NULL) +
    theme_ndt() +
    theme(axis.line = element_blank(), axis.ticks = element_blank())
}

# ===========================================================================
# e. Clinical actionability under the Panel strategy
# ===========================================================================
build_panel_e <- function() {
  yield <- outc %>% filter(strategy_label == "Panel") %>% pull(diagnoses_per_proband_mean)
  if (length(yield) != 1) stop("Expected one Panel row in base case outcomes.")
  diagnosed <- yield * N_PROB
  cat_lab <- c(therapeutic = "Therapeutic", transplant_donor = "Transplant or donor",
               extrarenal_surveillance = "Extrarenal surveillance")
  cats <- impact %>% distinct() %>%
    filter(strategy_label == "Panel", level == "primary", category %in% names(cat_lab))
  if (nrow(cats) != length(cat_lab)) stop("Expected one Panel row per action category.")
  df <- bind_rows(
    tibble(label = "Diagnosed", group = "dx", count = diagnosed, lo = NA_real_, hi = NA_real_,
           txt = comma(round(diagnosed))),
    cats %>% transmute(label = cat_lab[category], group = "action",
                       count = prop_of_diagnosed_mean * diagnosed,
                       lo = prop_of_diagnosed_ui_low * diagnosed,
                       hi = prop_of_diagnosed_ui_high * diagnosed,
                       txt = paste0(comma(round(count)), " (", percent(prop_of_diagnosed_mean, accuracy = 1), ")"))
  ) %>% mutate(label = factor(label, levels = rev(c("Diagnosed", cat_lab[c("therapeutic",
                 "transplant_donor", "extrarenal_surveillance")]))))
  x_top <- max(c(df$count, df$hi), na.rm = TRUE)
  ggplot(df, aes(count, label)) +
    geom_col(aes(alpha = group), fill = STRAT_PAL[["Panel"]], width = 0.65) +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0, linewidth = 0.4,
                  na.rm = TRUE) +
    geom_text(aes(x = pmax(count, hi, na.rm = TRUE), label = txt), hjust = -0.1,
              size = pt_size(SMALL_PT), family = FONT) +
    scale_alpha_manual(values = c(dx = 1, action = 0.55), guide = "none") +
    scale_x_continuous(limits = c(0, x_top * 1.45), expand = c(0, 0), breaks = pretty_breaks(4)) +
    labs(tag = "e", title = "Clinical actionability, Panel",
         x = sprintf("Patients per %s tested", comma(N_PROB)), y = NULL) +
    theme_ndt()
}

# ===========================================================================
# Assemble and export
# ===========================================================================
message("Building panels...")
pB <- build_panel_b(); pC <- build_panel_c(); pD <- build_panel_d(); pE <- build_panel_e()
bcde <- (pB | pC) / (pD | pE)

draw_final <- function() {
  grid.newpage()
  # Panel a: tag strip, then the schematic at its native size
  pushViewport(viewport(y = unit(1, "npc"), height = unit(TAG_STRIP_MM + SCHEMATIC_H_MM, "mm"),
                        just = "top"))
  grid.text("a", x = unit(0, "npc"), y = unit(1, "npc"), hjust = 0, vjust = 1,
            gp = gpar(fontfamily = FONT, fontsize = TAG_PT, fontface = "bold"))
  pushViewport(viewport(y = unit(0, "npc"), height = unit(SCHEMATIC_H_MM, "mm"), just = "bottom"))
  grid.draw(build_model_schematic(prepare_schematic_data()))
  popViewport(2)
  # Panels b to e
  pushViewport(viewport(y = unit(0, "npc"), height = unit(2 * ROW_MM, "mm"), just = "bottom"))
  grid.draw(patchwork::patchworkGrob(bcde))
  popViewport()
}

message(sprintf("Saving figure (%.0f x %.0f mm)...", FIG_W_MM, FIG_H_MM))
save_figure(draw_final, OUT_BASE, width_mm = FIG_W_MM, height_mm = FIG_H_MM)

# ===========================================================================
# Caption (values computed from the same inputs)
# ===========================================================================
cross <- ceac %>% select(wtp_threshold_cad, strategy_label, pr_cost_effective) %>%
  pivot_wider(names_from = strategy_label, values_from = pr_cost_effective) %>%
  filter(Panel_Reflex_ES > Panel) %>% slice_min(wtp_threshold_cad, n = 1) %>% pull(wtp_threshold_cad)
yield_p  <- outc %>% filter(strategy_label == "Panel") %>% pull(diagnoses_per_proband_mean)
hi_prop  <- impact %>% distinct() %>%
  filter(strategy_label == "Panel", level == "aggregate", category == "high_impact") %>%
  pull(prop_of_diagnosed_mean)
if (length(cross) != 1 || length(yield_p) != 1 || length(hi_prop) != 1) stop("Caption inputs are not unique.")

caption <- c(
  "Cost-effectiveness of genetic testing strategies for adults with chronic kidney disease (CKD).",
  "",
  paste0("(a) Model structure. Each simulated patient is assigned a phenotype. Bars show each ",
    "phenotype's share of patients; the black part is the share with a monogenic (single-gene) cause. ",
    "Patients with a monogenic cause are assigned a causal gene and variant type: a small variant ",
    "(single-nucleotide variant or small insertion or deletion), a copy-number variant, or a variant ",
    "at a difficult locus (PKD1 or MUC1). The same patients then pass through three strategies: a ",
    "phenotype-matched gene panel (Panel); a panel followed by exome sequencing if the panel is ",
    "negative (Panel + exome reflex); and exome sequencing first (Exome-first). A test finds the cause ",
    "only if it covers the gene and can detect the variant type. Each patient ends with a diagnosis, a ",
    "variant of uncertain significance (VUS), or no finding, and accrues the cost of tests, clinic ",
    "visits, VUS follow-up and testing of relatives. ",
    sprintf("Each run simulates %s patients; the model runs %s times, redrawing every input from its ",
            comma(N_PROB), comma(N_ITER)),
    "uncertainty range."),
  "",
  sprintf(paste0("(b) Mean cost per patient against diagnostic yield. Bars are 95%% uncertainty ",
    "intervals. The black line joins strategies that are not dominated. Panel + exome reflex costs ",
    "%s per added diagnosis compared with Panel. Exome-first costs more than Panel + exome reflex ",
    "and finds fewer diagnoses (dominated)."), dollar(round(icpd))),
  "",
  sprintf(paste0("(c) Probability that each strategy is the most cost-effective, by willingness ",
    "to pay per added diagnosis. Panel is preferred below about %s and Panel + exome reflex above it."),
    dollar(cross)),
  "",
  paste0("(d) Most cost-effective strategy for each phenotype and willingness-to-pay threshold. ",
    "Numbers give the probability that the strategy is the most cost-effective."),
  "",
  sprintf(paste0("(e) Clinical actionability under Panel, per %s patients tested: %s diagnosed, ",
    "of whom %.0f%% have at least one action. Lighter bars show each action type as a count and a ",
    "share of diagnosed patients, with 95%% uncertainty intervals. Action types overlap."),
    comma(N_PROB), comma(round(yield_p * N_PROB)), hi_prop * 100),
  "",
  "Costs are in 2024 Canadian dollars (CAD)."
)
writeLines(caption, file.path(OUT_DIR, "figure_caption.txt"))

cat("Exported:", paste0(OUT_BASE, c(".png", ".svg")), file.path(OUT_DIR, "figure_caption.txt"),
    sep = "\n  ")
