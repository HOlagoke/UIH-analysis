# ============================================================
# 12_bym2_parameters.R — Report the BYM2 spatial parameters
# Reads the cached primary fits in output/models/ (no refitting; runs in seconds).
# Writes output/tables/bym2_parameters_primary.csv for a supporting table.
#   rho   = BYM2 mixing parameter: share of the random-effect variance that is
#           spatially structured (0 = all unstructured, 1 = all spatial)
#   sdcar = SD of the combined BYM2 random effect (logit scale)
# ============================================================

source("R/00_setup.R")
library(brms)
library(posterior)

files <- c(cancer_pm25     = "primary_cancer_pm25",
           cancer_no2      = "primary_cancer_no2",
           depression_pm25 = "primary_depression_pm25",
           depression_no2  = "primary_depression_no2_iter12k",
           fmd_pm25        = "primary_fmd_pm25",
           fmd_no2         = "primary_fmd_no2")

q <- function(x) sprintf("%.2f [%.2f, %.2f]", median(x), quantile(x, .025), quantile(x, .975))

bym2 <- imap(files, function(f, id) {
  fit <- readRDS(here("output", "models", paste0(f, ".rds")))
  d   <- as_draws_df(fit, variable = c("rhocar", "sdcar", "phi"))
  tibble(model       = id,
         rho         = q(d$rhocar),
         sdcar       = q(d$sdcar),
         precision   = q(d$phi),
         rho_median  = median(d$rhocar),
         sdcar_median = median(d$sdcar))
}) |>
  list_rbind()

print(bym2)
write_csv(bym2, path_table("bym2_parameters_primary.csv"))
