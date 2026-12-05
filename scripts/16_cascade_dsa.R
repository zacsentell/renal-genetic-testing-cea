# scripts/16_cascade_dsa.R
# Purpose: One-way DSA on cascade family size by analytically rescaling iteration-level cascade cost.
# Author: Zachary Sentell

# Method: cascade cost = n_relatives * unit_cost * yield, so total cost at k relatives is
#   total_cost_at_k = (total_cost_base - cost_cascade_base) + (k / base_n) * cost_cascade_base.
# This preserves full PSA uncertainty in unit costs while sweeping the structural count
# assumption separately, without re-running the simulation.

library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
source("scripts/utils_schema.R")

# ==============================================================================
# 1. Configuration
# ==============================================================================
cascade_params <- readRDS("data/params/cascade_params.rds")
base_n <- cascade_params$eligible_relatives_base
min_n  <- cascade_params$eligible_relatives_min
max_n  <- cascade_params$eligible_relatives_max

if (base_n <= 0) stop("cascade$eligible_relatives_base must be > 0 for DSA scaling.")

relatives_values <- seq(min_n, max_n)

INPUT_COMPONENTS <- "outputs/results/base_case/cost_composition/iteration_cost_components.csv"
INPUT_OUTCOMES   <- "outputs/results/base_case/iteration_level/strategy_iteration_outcomes.csv"

OUTPUT_DIR <- "outputs/results/uncertainty_sensitivity/cascade_dsa"
if (!dir.exists(OUTPUT_DIR)) dir.create(OUTPUT_DIR, recursive = TRUE)

OUTPUT_ICPD_CSV  <- file.path(OUTPUT_DIR, "cascade_dsa_icpd.csv")
OUTPUT_COSTS_CSV <- file.path(OUTPUT_DIR, "cascade_dsa_costs.csv")
OUTPUT_FIG_BASE  <- file.path(OUTPUT_DIR, "cascade_dsa_icpd_plot")

cat("--- Cascade DSA ---\n")
cat(sprintf("Base case: %g relatives. Sweep: %g to %g\n", base_n, min_n, max_n))

# ==============================================================================
# 2. Load and Validate Inputs
# ==============================================================================
if (!file.exists(INPUT_COMPONENTS)) stop("Cost components file not found: ", INPUT_COMPONENTS)
if (!file.exists(INPUT_OUTCOMES))   stop("Iteration outcomes file not found: ", INPUT_OUTCOMES)

comp_data <- read_csv(INPUT_COMPONENTS, show_col_types = FALSE)
iter_data <- read_csv(INPUT_OUTCOMES,   show_col_types = FALSE)

required_comp <- c(
    "iteration_id", "strategy_id", "strategy_label",
    "cost_cascade_cad", "total_cost_per_proband_cad"
)
required_iter <- c(
    "iteration_id", "strategy_id", "strategy_label",
    "diagnoses_per_proband"
)
assert_required_columns(comp_data, required_comp, "iteration_cost_components")
assert_required_columns(iter_data, required_iter, "strategy_iteration_outcomes")

# Merge cost components with yield
merged <- comp_data %>%
    select(iteration_id, strategy_id, strategy_label,
           cost_cascade_cad, total_cost_per_proband_cad) %>%
    left_join(
        iter_data %>% select(iteration_id, strategy_id, diagnoses_per_proband),
        by = c("iteration_id", "strategy_id")
    )

n_na_yield <- sum(is.na(merged$diagnoses_per_proband))
if (n_na_yield > 0) {
    stop(sprintf(
        "%d rows have NA diagnoses_per_proband after join. Check strategy_id alignment.",
        n_na_yield
    ))
}

# ==============================================================================
# 3. Analytical DSA Sweep
# ==============================================================================
# For each n_relatives = k:
#   total_cost_k = (total_cost_base - cost_cascade_base)
#                 + (k / base_n) * cost_cascade_base
#
# Derivation: cost_cascade_base = base_n * unit_cost * yield_indicator (per proband)
#             cost_cascade_k    = k      * unit_cost * yield_indicator
#          => cost_cascade_k    = (k / base_n) * cost_cascade_base  [exact]

dsa_iter <- merged %>%
    crossing(n_relatives = relatives_values) %>%
    mutate(
        total_cost_dsa = (total_cost_per_proband_cad - cost_cascade_cad) +
                         (n_relatives / base_n) * cost_cascade_cad,
        is_base_case = (n_relatives == base_n)
    )

# ==============================================================================
# 4. ICPD by Comparison × n_relatives × Iteration
# ==============================================================================
compute_icpd_series <- function(data, focal_label, comp_label) {
    focal <- data %>%
        filter(strategy_label == focal_label) %>%
        select(iteration_id, n_relatives,
               cost_focal = total_cost_dsa,
               yield_focal = diagnoses_per_proband)

    comp <- data %>%
        filter(strategy_label == comp_label) %>%
        select(iteration_id, n_relatives,
               cost_comp = total_cost_dsa,
               yield_comp = diagnoses_per_proband)

    focal %>%
        inner_join(comp, by = c("iteration_id", "n_relatives")) %>%
        mutate(
            delta_cost  = cost_focal - cost_comp,
            delta_yield = yield_focal - yield_comp,
            comparison  = sprintf("%s vs %s", focal_label, comp_label)
        )
}

icpd_all <- compute_icpd_series(dsa_iter, "Panel_Reflex_ES", "Panel")

# Summary per comparison x n_relatives.
# ICPD is the ratio of mean incremental cost to mean incremental yield across all
# PSA iterations, matching the base-case estimator in utils_cea.R. A mean of
# per-iteration ratios is unstable when incremental yield is near zero and must
# drop iterations with no yield gain, which biases it upward.
icpd_summary <- icpd_all %>%
    group_by(comparison, n_relatives) %>%
    summarise(
        delta_cost_mean   = mean(delta_cost),
        delta_cost_q025   = quantile(delta_cost, 0.025),
        delta_cost_q975   = quantile(delta_cost, 0.975),
        delta_yield_mean  = mean(delta_yield),
        delta_yield_q025  = quantile(delta_yield, 0.025),
        delta_yield_q975  = quantile(delta_yield, 0.975),
        n_iterations      = n(),
        .groups = "drop"
    ) %>%
    mutate(
        icpd         = ifelse(delta_yield_mean > 0, delta_cost_mean / delta_yield_mean, NA_real_),
        is_base_case = (n_relatives == base_n)
    )

# Consistency check: the base-case row must reproduce the base-case ICPD
INPUT_BASE_INCREMENTAL <- "outputs/results/incremental_analysis/base_case/incremental_vs_panel.csv"
if (!file.exists(INPUT_BASE_INCREMENTAL)) stop("Base-case incremental file not found: ", INPUT_BASE_INCREMENTAL)
base_icpd <- read_csv(INPUT_BASE_INCREMENTAL, show_col_types = FALSE) %>%
    filter(strategy_label == "Panel_Reflex_ES") %>%
    pull(icpd_vs_panel_cad_per_additional_diagnosis_mean)
dsa_base_icpd <- icpd_summary$icpd[icpd_summary$is_base_case]
if (length(base_icpd) != 1 || length(dsa_base_icpd) != 1 ||
    abs(dsa_base_icpd - base_icpd) / base_icpd > 1e-6) {
    stop(sprintf("Cascade DSA base-case ICPD (%.2f) does not match base-case ICPD (%.2f).",
                 dsa_base_icpd, base_icpd))
}

# ==============================================================================
# 5. Total Cost Summary by Strategy × n_relatives
# ==============================================================================
cost_summary <- dsa_iter %>%
    group_by(strategy_label, n_relatives) %>%
    summarise(
        total_cost_mean = mean(total_cost_dsa, na.rm = TRUE),
        total_cost_q025 = quantile(total_cost_dsa, 0.025, na.rm = TRUE),
        total_cost_q975 = quantile(total_cost_dsa, 0.975, na.rm = TRUE),
        .groups = "drop"
    ) %>%
    mutate(is_base_case = (n_relatives == base_n))

# ==============================================================================
# 6. Write Outputs
# ==============================================================================
write_csv_validated(icpd_summary,  OUTPUT_ICPD_CSV,  "cascade_dsa_icpd")
write_csv_validated(cost_summary,  OUTPUT_COSTS_CSV, "cascade_dsa_costs")

# ==============================================================================
# 7. Figure: ICPD vs n_relatives
# ==============================================================================
plot_data <- icpd_summary

p <- ggplot(plot_data,
            aes(x = n_relatives, y = icpd)) +
    geom_line(linewidth = 0.9, colour = "#440154") +
    geom_point(size = 2.8, colour = "#440154") +
    geom_vline(xintercept = base_n, linetype = "dashed",
               colour = "grey45", linewidth = 0.6) +
    annotate("text",
             x     = base_n + 0.12,
             y     = max(plot_data$icpd, na.rm = TRUE),
             label = paste0("Base case\n(n = ", base_n, ")"),
             hjust = 0, vjust = 1.1,
             size  = 3, colour = "grey40") +
    scale_x_continuous(
        breaks = relatives_values,
        labels = relatives_values
    ) +
    scale_y_continuous(
        labels = scales::dollar_format(prefix = "$", suffix = "")
    ) +
    labs(
        title    = "One-Way DSA: Cascade Testing Family Size",
        x        = "Eligible first-degree relatives per diagnosed proband (n)",
        y        = "ICPD, Reflex vs Panel (CAD per additional diagnosis)"
    ) +
    theme_bw(base_size = 11)

ggsave(paste0(OUTPUT_FIG_BASE, ".png"), p, dpi = 300, width = 7, height = 5.5)
ggsave(paste0(OUTPUT_FIG_BASE, ".pdf"), p, width = 7, height = 5.5)

# ==============================================================================
# 8. Console Summary
# ==============================================================================
cat("\nICPD summary at each n_relatives value:\n")
print(
    icpd_summary %>%
        mutate(
            icpd_fmt = sprintf("$%s", formatC(icpd, format = "f", digits = 0, big.mark = ","))
        ) %>%
        select(comparison, n_relatives, delta_cost_mean, delta_yield_mean, icpd_fmt),
    n = Inf
)

cat("\nCascade DSA complete. Outputs written to:", OUTPUT_DIR, "\n")
cat("  -", OUTPUT_ICPD_CSV, "\n")
cat("  -", OUTPUT_COSTS_CSV, "\n")
cat("  -", paste0(OUTPUT_FIG_BASE, ".png"), "\n")
