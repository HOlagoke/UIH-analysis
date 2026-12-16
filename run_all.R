# ============================================================
# run_all.R — v2 pipeline, in dependency order
#
# Run from the project root (open UIH.Rproj). Restore packages first
# with renv::restore(). See README.md for data placement.
#
# Requirements flagged below:
#   [CENSUS KEY]  needs CENSUS_API_KEY in .Renviron (01, 06g);
#                 copy .Renviron.example to .Renviron and add your key
#   [~time]       approximate wall time on a 4-core laptop for a fresh fit;
#                 brms fits cached in output/models/ are reused when present
#
# ============================================================

dir.create("data/raw",           showWarnings = FALSE, recursive = TRUE)
dir.create("data/clean",         showWarnings = FALSE, recursive = TRUE)
dir.create("output/tables",      showWarnings = FALSE, recursive = TRUE)
dir.create("output/figures",     showWarnings = FALSE, recursive = TRUE)
dir.create("output/manuscript",  showWarnings = FALSE, recursive = TRUE)
dir.create("output/models",      showWarnings = FALSE, recursive = TRUE)

# ---- Analytic layer (tract-level) --------------------------

source(here::here("R", "01_pull_acs.R"))                # [CENSUS KEY]
source(here::here("R", "02_clean_places.R"))
source(here::here("R", "03_clean_caces.R"))
source(here::here("R", "04_merge_and_deprivation.R"))
source(here::here("R", "05_descriptives.R"))
source(here::here("R", "05b_dags.R"))
source(here::here("R", "06b_models_spatial.R"))         # [~1-1.5 h] 8 BYM2 + 6 non-spatial fits
source(here::here("R", "06c_cv_spatial.R"))             # [~4.5 h]   80 cross-validation refits
source(here::here("R", "06d_results_primary.R"))
source(here::here("R", "06e_interactions.R"))           # [~1.2 h]   6 BYM2 + 6 non-spatial interaction fits
source(here::here("R", "06f_sensitivity.R"))            # [~2.5 h]   23 sensitivity fits
source(here::here("R", "06g_places_smoothing.R"))       # [CENSUS KEY]
source(here::here("R", "06h_exploratory_places.R"))     # [~1 h]     7 exploratory fits
source(here::here("R", "11_v2_tables_figures.R"))

# Descriptive layer (county trends): see the descriptive-layer scripts in R/descriptive/ and the README. Not run here.

writeLines(capture.output(sessionInfo()), here::here("sessionInfo.txt"))
message("Pipeline complete.")
