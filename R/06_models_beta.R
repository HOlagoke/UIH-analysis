# ============================================================
# 06_models_beta.R — Beta regression (logit link)
#
# Model naming follows the original working scripts:
#   m1_* = unadjusted single-pollutant
#   m2_* = adjusted single-pollutant   -> TABLE 3
#   m3_* = adjusted multipollutant     -> TABLE 4
#   m4_* = deprivation x pollutant interaction
#
# Outputs: output/tables/table3_single_pollutant.csv
#          output/tables/table4_multipollutant_vif.csv
#          output/tables/interaction_results.csv
#          output/tables/spline_aic_comparison.csv
#          output/models/beta_models.rds   (not tracked by git)
# ============================================================

source(here::here("R", "00_setup.R"))
library(betareg)
library(car)
library(rms)

analytic <- read_analytic()

# ---- Unadjusted single-pollutant ---------------------------

m1_cancer_no2      <- betareg(cancer_prop ~ no2,      data = analytic)
m1_cancer_pm25     <- betareg(cancer_prop ~ pm25,     data = analytic)
m1_depression_no2  <- betareg(depression_prop ~ no2,  data = analytic)
m1_depression_pm25 <- betareg(depression_prop ~ pm25, data = analytic)
m1_fmd_no2         <- betareg(fmd_prop ~ no2,         data = analytic)
m1_fmd_pm25        <- betareg(fmd_prop ~ pm25,        data = analytic)

# ---- Adjusted single-pollutant (TABLE 3) -------------------
# Cancer adjusts for smoking; mental health models do not.

m2_cancer          <- betareg(build_formula("cancer_prop", "no2",  COVARS_CANCER), data = analytic)
m2_cancer_pm25     <- betareg(build_formula("cancer_prop", "pm25", COVARS_CANCER), data = analytic)
m2_depression_no2  <- betareg(build_formula("depression_prop", "no2",  COVARS_BASE), data = analytic)
m2_depression_pm25 <- betareg(build_formula("depression_prop", "pm25", COVARS_BASE), data = analytic)
m2_fmd_no2         <- betareg(build_formula("fmd_prop", "no2",  COVARS_BASE), data = analytic)
m2_fmd_pm25        <- betareg(build_formula("fmd_prop", "pm25", COVARS_BASE), data = analytic)

table3 <- bind_rows(
  tidy_pollutant(m2_cancer,          "no2",  "Cancer",     "NO2"),
  tidy_pollutant(m2_cancer_pm25,     "pm25", "Cancer",     "PM2.5"),
  tidy_pollutant(m2_depression_no2,  "no2",  "Depression", "NO2"),
  tidy_pollutant(m2_depression_pm25, "pm25", "Depression", "PM2.5"),
  tidy_pollutant(m2_fmd_no2,         "no2",  "FMD",        "NO2"),
  tidy_pollutant(m2_fmd_pm25,        "pm25", "FMD",        "PM2.5")
)

print(table3, n = Inf)
write_csv(table3, path_table("table3_single_pollutant.csv"))

# ---- Multipollutant + VIF (TABLE 4) ------------------------

m3_cancer     <- betareg(build_formula("cancer_prop",     c("no2", "pm25"), COVARS_CANCER), data = analytic)
m3_depression <- betareg(build_formula("depression_prop", c("no2", "pm25"), COVARS_BASE),   data = analytic)
m3_fmd        <- betareg(build_formula("fmd_prop",        c("no2", "pm25"), COVARS_BASE),   data = analytic)

vif_cancer     <- vif(m3_cancer)
vif_depression <- vif(m3_depression)
vif_fmd        <- vif(m3_fmd)

table4 <- tibble(
  outcome   = rep(c("Cancer", "Depression", "FMD"), each = 2),
  pollutant = rep(c("NO2", "PM2.5"), times = 3),
  single_pollutant_coef = c(
    coef_of(m2_cancer, "no2"),          coef_of(m2_cancer_pm25, "pm25"),
    coef_of(m2_depression_no2, "no2"),  coef_of(m2_depression_pm25, "pm25"),
    coef_of(m2_fmd_no2, "no2"),         coef_of(m2_fmd_pm25, "pm25")
  ),
  multipollutant_coef = c(
    coef_of(m3_cancer, "no2"),     coef_of(m3_cancer, "pm25"),
    coef_of(m3_depression, "no2"), coef_of(m3_depression, "pm25"),
    coef_of(m3_fmd, "no2"),        coef_of(m3_fmd, "pm25")
  ),
  multipollutant_p = c(
    pval_of(m3_cancer, "no2"),     pval_of(m3_cancer, "pm25"),
    pval_of(m3_depression, "no2"), pval_of(m3_depression, "pm25"),
    pval_of(m3_fmd, "no2"),        pval_of(m3_fmd, "pm25")
  ),
  vif = c(vif_cancer["no2"],     vif_cancer["pm25"],
          vif_depression["no2"], vif_depression["pm25"],
          vif_fmd["no2"],        vif_fmd["pm25"])
)

print(table4, n = Inf)
write_csv(table4, path_table("table4_multipollutant_vif.csv"))

# ---- Deprivation x pollutant interaction -------------------
# Six tests. Reported as a secondary family; see the SAP for the
# multiplicity correction applied to this family.

fit_interaction <- function(outcome, pollutant, covars) {
  rhs <- paste0(pollutant, " * deprivation_index + ", paste(covars, collapse = " + "))
  betareg(as.formula(paste(outcome, "~", rhs)), data = analytic)
}

m4_cancer_no2      <- fit_interaction("cancer_prop", "no2",  COVARS_CANCER)
m4_cancer_pm25     <- fit_interaction("cancer_prop", "pm25", COVARS_CANCER)
m4_depression_no2  <- fit_interaction("depression_prop", "no2",  COVARS_BASE)
m4_depression_pm25 <- fit_interaction("depression_prop", "pm25", COVARS_BASE)
m4_fmd_no2         <- fit_interaction("fmd_prop", "no2",  COVARS_BASE)
m4_fmd_pm25        <- fit_interaction("fmd_prop", "pm25", COVARS_BASE)

interaction_results <- bind_rows(
  tidy_pollutant(m4_cancer_no2,      "no2:deprivation_index",  "Cancer",     "NO2"),
  tidy_pollutant(m4_cancer_pm25,     "pm25:deprivation_index", "Cancer",     "PM2.5"),
  tidy_pollutant(m4_depression_no2,  "no2:deprivation_index",  "Depression", "NO2"),
  tidy_pollutant(m4_depression_pm25, "pm25:deprivation_index", "Depression", "PM2.5"),
  tidy_pollutant(m4_fmd_no2,         "no2:deprivation_index",  "FMD",        "NO2"),
  tidy_pollutant(m4_fmd_pm25,        "pm25:deprivation_index", "FMD",        "PM2.5")
) |>
  mutate(p_bh = p.adjust(p_value, method = "BH"))

print(interaction_results, n = Inf)
write_csv(interaction_results, path_table("interaction_results.csv"))

# ---- Linear vs. spline specification -----------------------
# AIC improvement of >= 2 points is treated as evidence for non-linearity.

spline_pairs <- list(
  list("Cancer",     "NO2",   m2_cancer,          betareg(cancer_prop ~ rcs(no2, 3)  + pct_age65 + csmoking_crude_prev + pct_nh_black + pct_hispanic, data = analytic)),
  list("Cancer",     "PM2.5", m2_cancer_pm25,     betareg(cancer_prop ~ rcs(pm25, 3) + pct_age65 + csmoking_crude_prev + pct_nh_black + pct_hispanic, data = analytic)),
  list("Depression", "NO2",   m2_depression_no2,  betareg(depression_prop ~ rcs(no2, 3)  + pct_age65 + pct_nh_black + pct_hispanic, data = analytic)),
  list("Depression", "PM2.5", m2_depression_pm25, betareg(depression_prop ~ rcs(pm25, 3) + pct_age65 + pct_nh_black + pct_hispanic, data = analytic)),
  list("FMD",        "NO2",   m2_fmd_no2,         betareg(fmd_prop ~ rcs(no2, 3)  + pct_age65 + pct_nh_black + pct_hispanic, data = analytic)),
  list("FMD",        "PM2.5", m2_fmd_pm25,        betareg(fmd_prop ~ rcs(pm25, 3) + pct_age65 + pct_nh_black + pct_hispanic, data = analytic))
)

spline_aic <- map_dfr(spline_pairs, function(p) {
  tibble(outcome = p[[1]], pollutant = p[[2]],
         aic_linear = AIC(p[[3]]), aic_spline = AIC(p[[4]]),
         delta_aic  = AIC(p[[3]]) - AIC(p[[4]]),
         spline_preferred = (AIC(p[[3]]) - AIC(p[[4]])) >= 2)
})

print(spline_aic, n = Inf)
write_csv(spline_aic, path_table("spline_aic_comparison.csv"))

# ---- Persist fitted models for downstream scripts ----------
# Not tracked by git (see .gitignore); regenerate by sourcing this file.

dir.create(here("output", "models"), showWarnings = FALSE, recursive = TRUE)
saveRDS(
  list(m2_cancer = m2_cancer, m2_cancer_pm25 = m2_cancer_pm25,
       m2_depression_no2 = m2_depression_no2, m2_depression_pm25 = m2_depression_pm25,
       m2_fmd_no2 = m2_fmd_no2, m2_fmd_pm25 = m2_fmd_pm25,
       m3_cancer = m3_cancer, m3_depression = m3_depression, m3_fmd = m3_fmd),
  here("output", "models", "beta_models.rds")
)