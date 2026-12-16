# ============================================================
# 06l_sens_b5_b8.R — Long-term exposure and added-covariate sensitivity analyses
# B5 and B8 are analysis labels used in the code and in output file names.
#   B5  long-term exposure: the two cancer models refit with CACES 1999-2010
#       tract means (data/external/caces_longterm_means.csv) in place of the
#       2015-2019 means; same covariates. AMEs per the primary IQRs (analysis
#       "B5") and per the 1999-2010 exposures' own IQRs ("B5_own_iqr").
#   B8  additional covariates: the six primary models with % housing built
#       before 1960 (data/external/acs_housing_age_tracts.csv), log distance
#       from the tract centroid to the nearest primary/secondary road and
#       primary/secondary road density (data/external/road_proximity_tracts.csv)
#       added, each standardized over the 598 tracts like the other covariates.
#       % urban (census2010_urban_tracts.csv) is not used: 548 of the 598
#       analytic tracts are 100% urban, so it barely varies.
# Same formula, priors (make_priors(); the new covariates fall under the
# Normal(0, 0.5) class-b prior), BYM2 setup and seed as 06b; sampling as in
# 06f (iter = 12000, warmup = 3000, adapt_delta = 0.95). Primary IQRs:
# PM2.5 0.89, NO2 3.93 (corrected exposures, 598 tracts).
# Convergence rule as in 06f/06h/06i: a fit with max R-hat >= 1.01, bulk or
# tail ESS < 400 or any divergence is rerun with iter = 24000 (suffix _24k);
# if it still fails, again with adapt_delta = 0.99 (suffix _24k_ad99). The
# last fit of the ladder is reported.
# Models: output/models/sensB5_cancer_{pollutant}[suffix],
#         output/models/sensB8_{outcome}_{pollutant}[suffix]
# Outputs (output/tables/):
#   sens_b5_b8_estimates.csv     (sens_estimates.csv format)
#   sens_b5_b8_diagnostics.csv   (sens_diagnostics.csv format; one row per fit)
#   sens_b5_b8_exposure_comparison.csv  long-term vs 2015-2019 exposures
#   sens_b5_b8_covariate_correlations.csv  new covariates vs log density and pollutants
# [~1.5 h; run under caffeinate -i]
# ============================================================

# Source 06b up to (not including) fit_primary(): Part 1 (dat, nb, W) plus
# COVARS_SPATIAL, OUTCOMES, POLLUTANTS and make_priors(). No models are fit.
lines_06b <- readLines("R/06b_models_spatial.R")
stop_at   <- grep("^fit_primary <- function", lines_06b) - 1
stopifnot(length(stop_at) == 1)
if (any(grepl("brm(", lines_06b[seq_len(stop_at)], fixed = TRUE))) {
  stop("Lines 1-", stop_at, " of 06b contain brm(; refusing to run them (they must not fit models).")
}
eval(parse(text = lines_06b[seq_len(stop_at)]), envir = globalenv())

# Primary IQRs (corrected 2015-2019 means, 598 tracts)
IQRS <- c(pm25 = IQR(dat$pm25), no2 = IQR(dat$no2))
stopifnot(sprintf("%.2f", IQRS[["pm25"]]) == "0.89", sprintf("%.2f", IQRS[["no2"]]) == "3.93")

# ---- External data ----
read_ext <- function(file) {
  read_csv(here("data", "external", file), col_types = cols(GEOID = col_character()),
           show_col_types = FALSE) |>
    rename(geoid = GEOID)
}

longterm <- read_ext("caces_longterm_means.csv") |>
  select(geoid, pollutant, mean_1999_2010) |>
  pivot_wider(names_from = pollutant, values_from = mean_1999_2010, names_prefix = "lt_")
housing <- read_ext("acs_housing_age_tracts.csv") |> select(geoid, pct_built_pre1960)
roads   <- read_ext("road_proximity_tracts.csv") |>
  select(geoid, dist_primary_secondary_m, road_density_km_per_km2)

n_before <- nrow(dat)
dat <- dat |>
  left_join(longterm, by = "geoid") |>
  left_join(housing,  by = "geoid") |>
  left_join(roads,    by = "geoid") |>
  mutate(log_road_dist = log(dist_primary_secondary_m),
         pct_built_pre1960_z       = as.numeric(scale(pct_built_pre1960)),
         log_road_dist_z           = as.numeric(scale(log_road_dist)),
         road_density_z            = as.numeric(scale(road_density_km_per_km2)))

stopifnot(
  nrow(dat) == n_before,
  identical(rownames(W), dat$geoid),   # joins kept the W row order
  !anyNA(dat[c("lt_pm25", "lt_no2", "pct_built_pre1960",
               "dist_primary_secondary_m", "road_density_km_per_km2")]),
  all(dat$dist_primary_secondary_m > 0)
)

COVARS_B8 <- c("pct_built_pre1960_z", "log_road_dist_z", "road_density_z")

# ---- Before fitting: correlations ----
exposure_comparison <- tibble(
  pollutant        = POLLUTANTS,
  n                = nrow(dat),
  pearson_r        = c(cor(dat$pm25, dat$lt_pm25), cor(dat$no2, dat$lt_no2)),
  spearman_r       = c(cor(dat$pm25, dat$lt_pm25, method = "spearman"),
                       cor(dat$no2,  dat$lt_no2,  method = "spearman")),
  mean_2015_19     = c(mean(dat$pm25), mean(dat$no2)),
  mean_1999_2010   = c(mean(dat$lt_pm25), mean(dat$lt_no2)),
  iqr_2015_19      = unname(IQRS[POLLUTANTS]),
  iqr_1999_2010    = c(IQR(dat$lt_pm25), IQR(dat$lt_no2)))
message("Long-term (1999-2010) vs 2015-2019 exposures:")
print(exposure_comparison, width = Inf)
write_csv(exposure_comparison, path_table("sens_b5_b8_exposure_comparison.csv"))

IQRS_LT <- set_names(exposure_comparison$iqr_1999_2010, POLLUTANTS)

new_covars <- c(pct_built_pre1960 = "pct_built_pre1960", log_road_dist = "log_road_dist",
                road_density = "road_density_km_per_km2")
covariate_correlations <- imap(new_covars, function(col, name) {
  tibble(covariate        = name,
         r_log_density    = cor(dat[[col]], dat$log_density),
         r_pm25           = cor(dat[[col]], dat$pm25),
         r_no2            = cor(dat[[col]], dat$no2),
         r_deprivation    = cor(dat[[col]], dat$deprivation_index))
}) |>
  list_rbind()
message("New B8 covariates: Pearson correlations")
print(covariate_correlations, width = Inf)
write_csv(covariate_correlations, path_table("sens_b5_b8_covariate_correlations.csv"))
message("Correlations among the new covariates:")
print(round(cor(dat[unname(new_covars)]), 3))

# ---- Analyses ----
# Each analysis has its own data set, with the exposure columns named pm25 and
# no2 so formulas, priors and coefficient names match 06b
ANALYSES <- list(
  B5 = list(prefix   = "sensB5",
            data     = dat |> mutate(pm25 = lt_pm25, no2 = lt_no2),
            outcomes = "cancer",
            covars   = COVARS_SPATIAL),
  B8 = list(prefix   = "sensB8",
            data     = dat,
            outcomes = names(OUTCOMES),
            covars   = c(COVARS_SPATIAL, COVARS_B8))
)

# Copied from 06f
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

fails_convergence <- function(d) {
  d$max_rhat >= 1.01 | d$min_ess_bulk < 400 | d$min_ess_tail < 400 | d$divergences > 0
}

ame_row <- function(analysis, outcome, pollutant, ame, draws) {
  tibble(analysis       = analysis,
         outcome        = outcome,
         pollutant      = pollutant,
         ame_median     = median(ame),
         ame_q025       = quantile(ame, 0.025, names = FALSE),
         ame_q975       = quantile(ame, 0.975, names = FALSE),
         pd             = max(mean(draws > 0), mean(draws < 0)),
         smoking_median = NA_real_,
         smoking_q025   = NA_real_,
         smoking_q975   = NA_real_)
}

fit_b5_b8 <- function(analysis, outcome, pollutant, iter = 12000, adapt_delta = 0.95, suffix = "") {
  a      <- ANALYSES[[analysis]]
  d      <- a$data
  fit_id <- paste0(paste(a$prefix, outcome, pollutant, sep = "_"), suffix)
  f <- as.formula(paste(OUTCOMES[[outcome]], "~",
                        paste(c(pollutant, a$covars, 'car(W, gr = geoid, type = "bym2")'),
                              collapse = " + ")))
  t0  <- Sys.time()
  # file_refit = "on_change" does NOT detect changes to iter/adapt_delta: each step of the ladder has its own file name.
  fit <- brm(f, family = Beta(), data = d, data2 = list(W = W),
             prior = make_priors(pollutant),
             chains = 4, iter = iter, warmup = 3000, cores = 4,
             control = list(adapt_delta = adapt_delta), init = 0, seed = 2026,
             file = here("output", "models", fit_id), file_refit = "on_change")
  minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

  # AME per IQR (as in 06d Step 1): primary IQR, and for B5 also the
  # long-term exposure's own IQR
  p0    <- posterior_epred(fit, newdata = d)
  ame_at <- function(shift) {
    d_iqr <- d |> mutate(across(all_of(pollutant), \(x) x + shift))
    rowMeans(posterior_epred(fit, newdata = d_iqr) - p0) * 100
  }
  coef  <- paste0("b_", pollutant)
  draws <- as_draws_df(fit, variable = coef)[[coef]]

  estimates <- ame_row(analysis, outcome, pollutant, ame_at(IQRS[[pollutant]]), draws)
  if (analysis == "B5") {
    estimates <- bind_rows(estimates,
                           ame_row("B5_own_iqr", outcome, pollutant, ame_at(IQRS_LT[[pollutant]]), draws))
  }

  diagnostics <- summarise_convergence(set_names(list(fit), fit_id)) |>
    rename(fit_id = model) |>
    mutate(analysis = analysis, outcome = outcome, pollutants = pollutant,
           minutes = minutes, .after = fit_id)
  message(sprintf("%s: %.1f min", fit_id, minutes))

  list(estimates = estimates, diagnostics = diagnostics)
}

# Rerun ladder: 12000 -> 24000 -> 24000 with adapt_delta = 0.99
ladder <- list(list(iter = 12000, adapt_delta = 0.95, suffix = ""),
               list(iter = 24000, adapt_delta = 0.95, suffix = "_24k"),
               list(iter = 24000, adapt_delta = 0.99, suffix = "_24k_ad99"))

est_rows <- list(); diag_rows <- list(); passes <- logical()
for (a in names(ANALYSES)) for (o in ANALYSES[[a]]$outcomes) for (p in POLLUTANTS) {
  for (step in ladder) {
    res <- fit_b5_b8(a, o, p, iter = step$iter, adapt_delta = step$adapt_delta, suffix = step$suffix)
    diag_rows[[length(diag_rows) + 1]] <- res$diagnostics
    if (!fails_convergence(res$diagnostics)) break
  }
  # The last fit in the ladder is reported, whether or not it passed.
  est_rows[[length(est_rows) + 1]] <- res$estimates
  passes <- c(passes, !fails_convergence(res$diagnostics))
}

sens_b5_b8_estimates   <- list_rbind(est_rows)
sens_b5_b8_diagnostics <- list_rbind(diag_rows)
write_csv(sens_b5_b8_estimates,   path_table("sens_b5_b8_estimates.csv"))
write_csv(sens_b5_b8_diagnostics, path_table("sens_b5_b8_diagnostics.csv"))
print(sens_b5_b8_diagnostics, n = Inf, width = Inf)

if (!all(passes)) {
  warning("Some B5/B8 fits still fail the convergence checks after the rerun ladder; see sens_b5_b8_diagnostics.csv")
} else {
  message("All final B5/B8 fits pass the convergence checks")
}

# ---- Comparison with the primary AMEs ----
primary_ame <- read_csv(path_table("primary_results.csv"), show_col_types = FALSE) |>
  select(outcome, pollutant,
         primary_ame_median = ame_median,
         primary_ame_q025   = ame_q025,
         primary_ame_q975   = ame_q975)

sens_b5_b8_estimates |>
  select(analysis, outcome, pollutant, ame_median, ame_q025, ame_q975) |>
  left_join(primary_ame, by = c("outcome", "pollutant")) |>
  mutate(direction_matches = sign(ame_median) == sign(primary_ame_median)) |>
  print(n = Inf, width = Inf)
