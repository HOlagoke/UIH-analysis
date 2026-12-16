# ============================================================
# 08_sensitivity.R — Post-hoc sensitivity analyses
#
# TABLE 5: adding % uninsured to each adjusted model (n = 598)
# TABLE 6: cancer models refit excluding smoking prevalence (n = 598)
#
# Outputs: output/tables/table5_uninsured_sensitivity.csv
#          output/tables/table6_smoking_sensitivity.csv
# ============================================================

source(here::here("R", "00_setup.R"))
library(betareg)

analytic <- read_analytic()

# ============================================================
# TABLE 5 — Percent uninsured
# ============================================================

# Earlier versions found two tracts with uninsured estimates above 100%.
# The cause was a regex in 01_pull_acs.R that summed ACS margin-of-error
# columns into the numerator; it is fixed there, with an assertion.
# This filter is retained as a safeguard and should remove no tracts.

implausible <- analytic |>
  filter(pct_uninsured > 100) |>
  select(geoid, county_name, pct_uninsured, total_pop_est)

print(implausible)

analytic_sens <- analytic |> filter(pct_uninsured <= 100)

message("Uninsured sensitivity sample: n = ", nrow(analytic_sens))
stopifnot(nrow(analytic_sens) == N_ANALYTIC)

fit_pair <- function(data, outcome, pollutant, covars, extra = NULL) {
  betareg(build_formula(outcome, pollutant, covars, extra), data = data)
}

# Originals re-estimated on the same 598-tract sample, so the comparison
# isolates the effect of adding the covariate rather than the sample change.
m2_cancer_sens          <- fit_pair(analytic_sens, "cancer_prop", "no2",  COVARS_CANCER)
m2_cancer_pm25_sens     <- fit_pair(analytic_sens, "cancer_prop", "pm25", COVARS_CANCER)
m2_depression_no2_sens  <- fit_pair(analytic_sens, "depression_prop", "no2",  COVARS_BASE)
m2_depression_pm25_sens <- fit_pair(analytic_sens, "depression_prop", "pm25", COVARS_BASE)
m2_fmd_no2_sens         <- fit_pair(analytic_sens, "fmd_prop", "no2",  COVARS_BASE)
m2_fmd_pm25_sens        <- fit_pair(analytic_sens, "fmd_prop", "pm25", COVARS_BASE)

# Same models, plus percent uninsured
m2_cancer_unins          <- fit_pair(analytic_sens, "cancer_prop", "no2",  COVARS_CANCER, "pct_uninsured")
m2_cancer_pm25_unins     <- fit_pair(analytic_sens, "cancer_prop", "pm25", COVARS_CANCER, "pct_uninsured")
m2_depression_no2_unins  <- fit_pair(analytic_sens, "depression_prop", "no2",  COVARS_BASE, "pct_uninsured")
m2_depression_pm25_unins <- fit_pair(analytic_sens, "depression_prop", "pm25", COVARS_BASE, "pct_uninsured")
m2_fmd_no2_unins         <- fit_pair(analytic_sens, "fmd_prop", "no2",  COVARS_BASE, "pct_uninsured")
m2_fmd_pm25_unins        <- fit_pair(analytic_sens, "fmd_prop", "pm25", COVARS_BASE, "pct_uninsured")

orig_models  <- list(m2_cancer_sens, m2_cancer_pm25_sens,
                     m2_depression_no2_sens, m2_depression_pm25_sens,
                     m2_fmd_no2_sens, m2_fmd_pm25_sens)
unins_models <- list(m2_cancer_unins, m2_cancer_pm25_unins,
                     m2_depression_no2_unins, m2_depression_pm25_unins,
                     m2_fmd_no2_unins, m2_fmd_pm25_unins)
terms  <- c("no2", "pm25", "no2", "pm25", "no2", "pm25")
outcomes   <- rep(c("Cancer", "Depression", "FMD"), each = 2)
pollutants <- rep(c("NO2", "PM2.5"), times = 3)

table5 <- tibble(
  outcome   = outcomes,
  pollutant = pollutants,
  original_coef       = map2_dbl(orig_models,  terms, coef_of),
  original_p          = map2_dbl(orig_models,  terms, pval_of),
  with_uninsured_coef = map2_dbl(unins_models, terms, coef_of),
  with_uninsured_p    = map2_dbl(unins_models, terms, pval_of),
  uninsured_coef      = map_dbl(unins_models, coef_of, "pct_uninsured"),
  uninsured_p         = map_dbl(unins_models, pval_of, "pct_uninsured")
) |>
  mutate(pct_change = round(100 * (with_uninsured_coef - original_coef) /
                              abs(original_coef), 1))

print(table5, n = Inf)
write_csv(table5, path_table("table5_uninsured_sensitivity.csv"))

# ============================================================
# TABLE 6 — Cancer models excluding smoking prevalence
# ============================================================
# Smoking carries a counterintuitive negative coefficient in every adjusted
# cancer model, attributed to surveillance bias. This refit tests whether
# that is destabilising the pollutant estimates. Full 598-tract sample.

m2_cancer          <- fit_pair(analytic, "cancer_prop", "no2",  COVARS_CANCER)
m2_cancer_pm25     <- fit_pair(analytic, "cancer_prop", "pm25", COVARS_CANCER)
m2_cancer_nosmoke      <- fit_pair(analytic, "cancer_prop", "no2",  COVARS_BASE)
m2_cancer_pm25_nosmoke <- fit_pair(analytic, "cancer_prop", "pm25", COVARS_BASE)

table6 <- tibble(
  pollutant = c("NO2", "PM2.5"),
  with_smoking_coef    = c(coef_of(m2_cancer, "no2"),          coef_of(m2_cancer_pm25, "pm25")),
  with_smoking_p       = c(pval_of(m2_cancer, "no2"),          pval_of(m2_cancer_pm25, "pm25")),
  without_smoking_coef = c(coef_of(m2_cancer_nosmoke, "no2"),  coef_of(m2_cancer_pm25_nosmoke, "pm25")),
  without_smoking_p    = c(pval_of(m2_cancer_nosmoke, "no2"),  pval_of(m2_cancer_pm25_nosmoke, "pm25"))
) |>
  mutate(pct_change = round(100 * (without_smoking_coef - with_smoking_coef) /
                              abs(with_smoking_coef), 1))

print(table6, n = Inf)
write_csv(table6, path_table("table6_smoking_sensitivity.csv"))
