# Renal Genetic CEA

Individual-level microsimulation model for the cost-effectiveness of genetic testing strategies in adults with chronic kidney disease (CKD). Compares targeted gene panels, clinical exome sequencing, and a reflex (panel to exome) strategy from the Quebec public payer (RAMQ) perspective.

## Requirements

- R 4.4 (the version recorded in `renv.lock`)
- [renv](https://rstudio.github.io/renv/) for package management

## Setup

```r
# In R, from the project root:
install.packages("renv")
renv::restore()
```

## Running the pipeline

```bash
Rscript scripts/run_pipeline.R
```

This runs the scripts listed in `config.yml` in order, then checks that every required output exists. The default configuration runs 1,000 PSA iterations of 1,000 probands each.

`scripts/00_prisma_figure.R` draws the PRISMA 2020 flow diagram for the cohort literature screen. It runs on its own, outside the pipeline, and needs the PRISMA2020, DiagrammeRsvg and rsvg packages.

## Repository structure

```
data/raw/                     Source inputs (read-only): costs, gene panels, curated literature
data/params/                  Derived parameter distributions (.rds)
data/audit/                   Import and validation audit trail (CSV)
scripts/                      Pipeline scripts (00 to 22) and shared utilities
config.yml                    Settings, pipeline script order, and required outputs
docs/methods.md               CEA methods (CHEERS 2022)
outputs/results/parameters/   Parameter reference tables and summaries
```

The pipeline writes all other results to `outputs/results/`. Git does not track them, so they appear after you run the pipeline:

```
prisma/                   PRISMA 2020 flow diagram (from script 00)
base_case/                Iteration-level traces, summary tables, cost composition, VUS burden
incremental_analysis/     Incremental tables and efficiency frontiers
uncertainty_sensitivity/  PRCC, PSA, CEAC, cascade DSA, reflex uptake DSA
scenario_analysis/        GS uplift, PKD1 full detection, ES augmented
supplement/               Phenotype-stratified and cystic subgroup outputs
clinical_impact/          Gene-level clinical impact analyses
summary_figure/           Main-text summary figure, model schematic, caption
```

## License

The code is MIT licensed. See [LICENSE](LICENSE). Third-party inputs in `data/raw/`, such as the PanelApp gene panels and the Knoers et al. (2022) supplementary tables, keep their original licences.
