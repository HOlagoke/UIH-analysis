# ============================================================
# 06b_models_spatial.R — Bayesian spatial beta regression (BYM2)
# Part 1: data preparation and neighbor matrix. No models fit here.
# ============================================================

source("R/00_setup.R")

library(sf)
library(spdep)
library(tigris)
options(tigris_use_cache = TRUE)

# ---- Analytic data ----
# analytic_final.csv is written by 04_merge_and_deprivation.R.
# read_analytic() adds cancer_prop, depression_prop and fmd_prop.
dat <- read_analytic() |>
  mutate(log_density = log(density)) |>
  mutate(across(c(log_density, deprivation_index, pct_nh_black,
                  pct_hispanic, pct_age65, pct_uninsured),
                ~ as.numeric(scale(.x)), .names = "{.col}_z"))
# Pollutants (pm25, no2) stay on their original scale.

# ---- Queen-contiguity neighbor matrix ----
tr_geo <- tracts(state = "NY", county = COUNTY_CODES,
                 year = TRACT_VINTAGE, cb = TRUE) |>
  mutate(geoid = substr(GEO_ID, 10, 20)) |>
  filter(geoid %in% dat$geoid) |>
  arrange(geoid)

nb <- poly2nb(tr_geo, queen = TRUE)
W  <- nb2mat(nb, style = "B")
rownames(W) <- tr_geo$geoid

# Match data row order to W
dat <- dat |> arrange(match(geoid, rownames(W)))

# ---- Checks ----
stopifnot(
  nrow(dat) == N_ANALYTIC,
  all(dim(W) == N_ANALYTIC),
  isSymmetric(unname(W)),
  all(card(nb) > 0),
  n.comp.nb(nb)$nc == 1,
  identical(rownames(W), dat$geoid)
)

# ---- Pollutant IQRs (for per-IQR effect scaling) ----
iqr_pm25 <- IQR(dat$pm25)
iqr_no2  <- IQR(dat$no2)
print(c(pm25 = iqr_pm25, no2 = iqr_no2))

# ============================================================
# Part 2: primary BYM2 models (3 outcomes x 2 pollutants)
# ============================================================

library(brms)
library(posterior)

# DAG-validated adjustment set (05b_dags.R), shared by all six models.
# Smoking is excluded from the primary models and enters only the cancer
# sensitivity models (SAP §13.3). Not COVARS_CANCER, which is the v1 set.
COVARS_SPATIAL <- c("log_density_z", "deprivation_index_z", "pct_nh_black_z",
                    "pct_hispanic_z", "pct_age65_z", "pct_uninsured_z")

OUTCOMES   <- c(cancer     = "cancer_prop",
                depression = "depression_prop",
                fmd        = "fmd_prop")
POLLUTANTS <- c("pm25", "no2")

# Priors locked by the prior predictive check (brms_priors.R; SAP §7.3).
# Pollutant slope is on the raw scale; effects are converted to per-IQR afterwards.
make_priors <- function(pollutant) {
  c(set_prior("normal(-2, 1)",      class = "Intercept"),
    set_prior("normal(0, 0.5)",     class = "b"),
    set_prior("normal(0, 1)",       class = "b", coef = pollutant),
    set_prior("normal(0, 0.5)",     class = "sdcar"),
    set_prior("exponential(0.001)", class = "phi"))
}

fit_primary <- function(outcome, pollutant, iter = 6000, warmup = NULL, suffix = "") {
  model_name <- paste0(paste("primary", outcome, pollutant, sep = "_"), suffix)
  f <- as.formula(paste(OUTCOMES[[outcome]], "~",
                        paste(c(pollutant, COVARS_SPATIAL,
                                'car(W, gr = geoid, type = "bym2")'),
                              collapse = " + ")))

  t0 <- Sys.time()
  # file_refit = "on_change" does NOT detect changes to iter/adapt_delta — use a new file name if sampling settings change.
  # warmup is passed only when set, so the default fits keep brms's iter / 2.
  fit <- do.call(brm, c(
    list(formula = f, family = Beta(), data = dat, data2 = list(W = W),
         prior = make_priors(pollutant),
         chains = 4, iter = iter, cores = 4,
         control = list(adapt_delta = 0.95), init = 0, seed = 2026,
         file = here("output", "models", model_name),
         file_refit = "on_change"),
    if (!is.null(warmup)) list(warmup = warmup)
  ))
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  message(sprintf("%s: %.1f min", model_name, elapsed))

  fit
}

model_grid <- expand_grid(outcome = names(OUTCOMES), pollutant = POLLUTANTS) |>
  mutate(model = paste("primary", outcome, pollutant, sep = "_"))

fits <- map2(model_grid$outcome, model_grid$pollutant, fit_primary) |>
  set_names(model_grid$model)

# ---- Convergence summary ----
summarise_convergence <- function(fits) {
  imap(fits, function(fit, model) {
    s  <- summarise_draws(as_draws_df(fit), "rhat", "ess_bulk", "ess_tail")
    np <- nuts_params(fit)
    tibble(model        = model,
           max_rhat     = max(s$rhat, na.rm = TRUE),
           min_ess_bulk = min(s$ess_bulk, na.rm = TRUE),
           min_ess_tail = min(s$ess_tail, na.rm = TRUE),
           divergences  = sum(np$Parameter == "divergent__" & np$Value == 1))
  }) |>
    list_rbind()
}

convergence_primary <- summarise_convergence(fits)

print(convergence_primary)
write_csv(convergence_primary, path_table("spatial_convergence_primary.csv"))

# ---- Convergence fallback (SAP §8.2) ----
# Run 1 with the corrected exposures (03_clean_caces.R imputation; fitted in
# 06k_expfix_primary.R; spatial_convergence_primary_run1.csv): depression x no2
# failed (R-hat 1.015, bulk ESS 323) and is refit with longer chains. The other
# five pass at 6000 iterations. (Before the exposure fix, cancer x pm25 also
# needed the fallback; those fits are in output/legacy/pre_expfix/.)
# Estimates are not inspected until all six models pass (SAP §8.2).
fits$primary_depression_no2 <- fit_primary("depression", "no2", iter = 12000,
                                           warmup = 3000, suffix = "_iter12k")

convergence_primary <- summarise_convergence(fits) |>
  mutate(iter   = map_dbl(fits, \(fit) fit$fit@sim$iter),
         warmup = map_dbl(fits, \(fit) fit$fit@sim$warmup),
         .after = model)

print(convergence_primary)
write_csv(convergence_primary, path_table("spatial_convergence_primary.csv"))

# ============================================================
# Part 3: model checks (diagnostics only; no estimates printed or saved)
# ============================================================

# ---- Non-spatial counterparts ----
# Same formula and priors as fit_primary() without the car() term; the sdcar
# prior is dropped because brms errors on a prior for a class not in the model.
fit_nonspatial <- function(outcome, pollutant) {
  model_name <- paste("nonspatial", outcome, pollutant, sep = "_")
  f <- as.formula(paste(OUTCOMES[[outcome]], "~",
                        paste(c(pollutant, COVARS_SPATIAL), collapse = " + ")))
  priors <- make_priors(pollutant)
  priors <- priors[priors$class != "sdcar", ]

  t0 <- Sys.time()
  # file_refit = "on_change" does NOT detect changes to iter/adapt_delta — use a new file name if sampling settings change.
  fit <- brm(f, family = Beta(), data = dat,
             prior = priors,
             chains = 4, iter = 6000, cores = 4,
             control = list(adapt_delta = 0.95), init = 0, seed = 2026,
             file = here("output", "models", model_name),
             file_refit = "on_change")
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  message(sprintf("%s: %.1f min", model_name, elapsed))

  fit
}

nonspatial_fits <- map2(model_grid$outcome, model_grid$pollutant, fit_nonspatial) |>
  set_names(paste("nonspatial", model_grid$outcome, model_grid$pollutant, sep = "_"))

convergence_nonspatial <- summarise_convergence(nonspatial_fits)

print(convergence_nonspatial)
write_csv(convergence_nonspatial, path_table("nonspatial_convergence.csv"))

# ---- LOO and WAIC ----
# add_criterion() saves the criteria back into each model's file.
fits            <- map(fits,            add_criterion, criterion = c("loo", "waic"))
nonspatial_fits <- map(nonspatial_fits, add_criterion, criterion = c("loo", "waic"))

# ---- Spatial vs non-spatial checks ----
lw <- nb2listw(nb, style = "W")

moran_resid <- function(fit) {
  res <- residuals(fit, method = "posterior_epred")[, "Estimate"]
  stopifnot(length(res) == N_ANALYTIC)   # dat (and so res) is in nb order
  moran.test(res, lw)
}

check_pair <- function(outcome, pollutant) {
  fit_sp <- fits[[paste("primary", outcome, pollutant, sep = "_")]]
  fit_ns <- nonspatial_fits[[paste("nonspatial", outcome, pollutant, sep = "_")]]

  moran_sp <- moran_resid(fit_sp)
  moran_ns <- moran_resid(fit_ns)

  d <- fit_sp$criteria$loo$pointwise[, "elpd_loo"] -
       fit_ns$criteria$loo$pointwise[, "elpd_loo"]
  elpd_diff_sp_minus_ns <- sum(d)
  elpd_diff_se          <- sqrt(length(d)) * sd(d)
  loo_preferred         <- if (sum(d) > 0) "spatial" else "nonspatial"

  # Pareto k > 0.7 only counted here; the fallback (SAP §8.5) is decided after.
  high_k <- loo::pareto_k_ids(fit_sp$criteria$loo, threshold = 0.7)

  tibble(outcome              = outcome,
         pollutant            = pollutant,
         moran_i_spatial      = moran_sp$estimate[["Moran I statistic"]],
         moran_p_spatial      = moran_sp$p.value,
         moran_i_nonspatial   = moran_ns$estimate[["Moran I statistic"]],
         moran_p_nonspatial   = moran_ns$p.value,
         elpd_diff_sp_minus_ns = elpd_diff_sp_minus_ns,
         elpd_diff_se         = elpd_diff_se,
         loo_preferred        = loo_preferred,
         waic_spatial         = fit_sp$criteria$waic$estimates["waic", "Estimate"],
         waic_nonspatial      = fit_ns$criteria$waic$estimates["waic", "Estimate"],
         n_pareto_k_gt_07     = length(high_k),
         pareto_k_geoids      = paste(dat$geoid[high_k], collapse = ";"))
}

spatial_checks <- map2(model_grid$outcome, model_grid$pollutant, check_pair) |>
  list_rbind()

print(spatial_checks)
write_csv(spatial_checks, path_table("spatial_checks_primary.csv"))
