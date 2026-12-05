# scripts/21_model_schematic.R
# Purpose: Build the model schematic (summary figure panel a) as a standalone
# figure. The composite (22_summary_figure.R) reuses build_model_schematic().
# Inputs: data/params/{phenotype_alphas,yield_betas}.rds, config.yml
# Outputs: outputs/results/summary_figure/panel_a_model_schematic.{png,svg}

source(here::here("scripts", "utils_figure.R"))
source(here::here("scripts", "utils_schematic.R"))

OUT_DIR <- here::here("outputs", "results", "summary_figure")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
OUT_BASE <- file.path(OUT_DIR, "panel_a_model_schematic")

d <- prepare_schematic_data()
message("Phenotype inputs used in panel a:")
print(transform(d$pheno, share = round(share, 3), mono = round(mono, 3)))

# Text widths are measured on the active device, so build inside the export device.
save_figure(function() {
  grid::grid.newpage()
  grid::grid.draw(build_model_schematic(d))
}, OUT_BASE, width_mm = FIG_W_MM, height_mm = SCHEMATIC_H_MM)

cat("Exported:", paste0(OUT_BASE, c(".png", ".svg")), sep = "\n  ")
