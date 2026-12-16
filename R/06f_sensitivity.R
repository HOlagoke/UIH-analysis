# ============================================================
# 06f_sensitivity.R — Sensitivity analyses for the primary BYM2 models (SAP §13)
#   13.2 two-pollutant        13.3 smoking (cancer)     13.4 surveillance (cancer)
#   13.5 priors               13.6 exposure window (dropped)
#   13.8 minimal adjustment   13.9 E-values (no fitting)
# Resumable: completed fits are logged in sens_diagnostics.csv and skipped.
# ============================================================

# Source 06b up to (not including) fit_primary(): Part 1 (dat, nb, W) plus
# COVARS_SPATIAL, OUTCOMES, POLLUTANTS and make_priors(). No models are fit.
lines_06b <- readLines("R/06b_models_spatial.R")
stop_at   <- grep("^fit_primary <- function", lines_06b) - 1
stopifnot(length(stop_at) == 1)
eval(parse(text = lines_06b[seq_len(stop_at)]), envir = globalenv())

dat <- dat |>
  mutate(across(c(csmoking_crude_prev, checkup_crude_prev,
                  colon_screen_crude_prev, mammouse_crude_prev),
                ~ as.numeric(scale(.x)), .names = "{.col}_z"))
stopifnot(!anyNA(dat[, c("csmoking_crude_prev_z", "checkup_crude_prev_z",
                         "colon_screen_crude_prev_z", "mammouse_crude_prev_z")]))

IQRS <- c(pm25 = IQR(dat$pm25), no2 = IQR(dat$no2))

sens_estimates_path   <- path_table("sens_estimates.csv")
sens_diagnostics_path <- path_table("sens_diagnostics.csv")
sens_draws_dir        <- path_table("sens_ame_draws")
dir.create(sens_draws_dir, showWarnings = FALSE, recursive = TRUE)

# Copied from 06b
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

# Primary priors with the Normal(0, 1) pollutant prior on every pollutant given
sens_priors <- function(pollutants) {
  priors <- make_priors(pollutants[1])
  for (p in pollutants[-1]) {
    priors <- c(priors, set_prior("normal(0, 1)", class = "b", coef = p))
  }
  priors
}

# ---- Fitting helper ----
# The focal pollutants are the pollutants among the terms. The diagnostics row
# is written last, so it marks a fit as complete; duplicate estimate rows from
# an interrupted run are dropped when the tables are read back.
fit_sensitivity <- function(analysis, outcome, terms, priors) {
  focal  <- intersect(terms, POLLUTANTS)
  fit_id <- paste(analysis, outcome, paste(focal, collapse = "+"), sep = "_")

  if (file.exists(sens_diagnostics_path)) {
    done <- read_csv(sens_diagnostics_path, col_types = cols(.default = col_character()))
    if (fit_id %in% done$fit_id) return(invisible(NULL))
  }

  f <- as.formula(paste(OUTCOMES[[outcome]], "~",
                        paste(c(terms, 'car(W, gr = geoid, type = "bym2")'),
                              collapse = " + ")))

  t0  <- Sys.time()
  fit <- brm(f, family = Beta(), data = dat, data2 = list(W = W),
             prior = priors,
             chains = 4, iter = 12000, warmup = 3000, cores = 4,
             control = list(adapt_delta = 0.95), init = 0, seed = 2026)
  minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

  # Smoking coefficient, recorded for the models that include it (13.3-13.4)
  smoking <- c(median = NA_real_, q025 = NA_real_, q975 = NA_real_)
  if ("csmoking_crude_prev_z" %in% terms) {
    s_draws <- as_draws_df(fit, variable = "b_csmoking_crude_prev_z")[["b_csmoking_crude_prev_z"]]
    smoking <- c(median = median(s_draws),
                 q025   = quantile(s_draws, 0.025, names = FALSE),
                 q975   = quantile(s_draws, 0.975, names = FALSE))
  }

  # AME per IQR for each focal pollutant (as in 06d Step 1)
  p0 <- posterior_epred(fit, newdata = dat)
  estimates <- map(focal, function(pollutant) {
    dat_iqr <- dat |> mutate(across(all_of(pollutant), \(x) x + IQRS[[pollutant]]))
    ame <- rowMeans(posterior_epred(fit, newdata = dat_iqr) - p0) * 100
    saveRDS(ame, file.path(sens_draws_dir,
                           paste0(paste(analysis, outcome, pollutant, sep = "_"), ".rds")))

    coef  <- paste0("b_", pollutant)
    draws <- as_draws_df(fit, variable = coef)[[coef]]

    tibble(analysis       = analysis,
           outcome        = outcome,
           pollutant      = pollutant,
           ame_median     = median(ame),
           ame_q025       = quantile(ame, 0.025, names = FALSE),
           ame_q975       = quantile(ame, 0.975, names = FALSE),
           pd             = max(mean(draws > 0), mean(draws < 0)),
           smoking_median = smoking[["median"]],
           smoking_q025   = smoking[["q025"]],
           smoking_q975   = smoking[["q975"]])
  }) |>
    list_rbind()

  write_csv(estimates, sens_estimates_path, append = file.exists(sens_estimates_path))
  write_csv(summarise_convergence(set_names(list(fit), fit_id)) |>
              rename(fit_id = model) |>
              mutate(analysis = analysis, outcome = outcome,
                     pollutants = paste(focal, collapse = "+"),
                     minutes = minutes, .after = fit_id),
            sens_diagnostics_path, append = file.exists(sens_diagnostics_path))

  message(sprintf("%s: %.1f min", fit_id, minutes))
}

pair_grid <- expand_grid(outcome = names(OUTCOMES), pollutant = POLLUTANTS)

# ---- 13.2 Two-pollutant models ----
write_csv(tibble(pearson_r = cor(dat$pm25, dat$no2), n = nrow(dat)),
          path_table("sens_pollutant_correlation.csv"))

for (o in names(OUTCOMES)) {
  fit_sensitivity("13.2", o, c(POLLUTANTS, COVARS_SPATIAL), sens_priors(POLLUTANTS))
}

# ---- 13.3 Smoking (cancer) ----
for (p in POLLUTANTS) {
  fit_sensitivity("13.3", "cancer", c(p, COVARS_SPATIAL, "csmoking_crude_prev_z"),
                  make_priors(p))
}

# ---- 13.4 Surveillance / detection (cancer) ----
DETECTION <- c(checkup      = "checkup_crude_prev_z",
               colon_screen = "colon_screen_crude_prev_z",
               mammouse     = "mammouse_crude_prev_z")

for (m in names(DETECTION)) {
  for (p in POLLUTANTS) {
    fit_sensitivity(paste0("13.4_", m), "cancer",
                    c(p, COVARS_SPATIAL, "csmoking_crude_prev_z", DETECTION[[m]]),
                    make_priors(p))
  }
}

# ---- 13.5 Priors ----
# Normal(0, 5) on all b coefficients; every other prior left at brms defaults.
for (i in seq_len(nrow(pair_grid))) {
  fit_sensitivity("13.5", pair_grid$outcome[i],
                  c(pair_grid$pollutant[i], COVARS_SPATIAL),
                  prior(normal(0, 5), class = "b"))
}

# 13.6 exposure window: dropped (annual CACES data not available; SAP §13.6, Appendix C item 35)

# ---- 13.8 Minimal adjustment set ----
COVARS_MINIMAL <- setdiff(COVARS_SPATIAL, c("pct_age65_z", "pct_uninsured_z"))

for (i in seq_len(nrow(pair_grid))) {
  fit_sensitivity("13.8", pair_grid$outcome[i],
                  c(pair_grid$pollutant[i], COVARS_MINIMAL),
                  make_priors(pair_grid$pollutant[i]))
}

# ---- 13.9 E-values (no fitting) ----
# Per draw, RR = mean(p1) / mean(p0) with p0 and p1 as in 06d Step 1.
# E-value for the median RR and for the 95% CrI limit closest to 1
# (E = 1 when the interval includes 1).
ITER12K <- c("primary_depression_no2")

evalue <- function(rr) {
  rr <- if_else(rr < 1, 1 / rr, rr)
  rr + sqrt(rr * (rr - 1))
}

evalues_primary <- pmap(pair_grid, function(outcome, pollutant) {
  model <- paste("primary", outcome, pollutant, sep = "_")
  file  <- if (model %in% ITER12K) paste0(model, "_iter12k") else model
  fit   <- readRDS(here("output", "models", paste0(file, ".rds")))

  dat_iqr <- dat |> mutate(across(all_of(pollutant), \(x) x + IQRS[[pollutant]]))
  rr <- rowMeans(posterior_epred(fit, newdata = dat_iqr)) /
        rowMeans(posterior_epred(fit, newdata = dat))

  rr_q025 <- quantile(rr, 0.025, names = FALSE)
  rr_q975 <- quantile(rr, 0.975, names = FALSE)
  rr_near <- if (rr_q025 <= 1 && rr_q975 >= 1) 1
             else if (rr_q025 > 1) rr_q025
             else rr_q975

  tibble(outcome      = outcome,
         pollutant    = pollutant,
         rr_median    = median(rr),
         rr_q025      = rr_q025,
         rr_q975      = rr_q975,
         evalue_point = evalue(median(rr)),
         evalue_ci    = if (rr_near == 1) 1 else evalue(rr_near))
}) |>
  list_rbind()

write_csv(evalues_primary, path_table("evalues_primary.csv"))
print(evalues_primary)

# ---- Convergence check ----
# Fits failing here are rerun with iter = 24000, warmup = 3000 (or adapt_delta = 0.99 if divergences), under the analysis label suffix _24k (SAP §13).
sens_diagnostics <- read_csv(sens_diagnostics_path, show_col_types = FALSE) |>
  distinct(fit_id, .keep_all = TRUE)

sens_failing <- sens_diagnostics |>
  filter(max_rhat >= 1.01 | min_ess_bulk < 400 | min_ess_tail < 400 | divergences > 0)

if (nrow(sens_failing) == 0) {
  message("All sensitivity fits pass the convergence checks")
} else {
  message(nrow(sens_failing), " sensitivity fit(s) fail the convergence checks:")
  print(sens_failing, n = Inf)
}

# ---- Comparison with the primary AMEs ----
primary_ame <- read_csv(path_table("primary_results.csv"), show_col_types = FALSE) |>
  select(outcome, pollutant,
         primary_ame_median = ame_median,
         primary_ame_q025   = ame_q025,
         primary_ame_q975   = ame_q975)

sens_comparison <- read_csv(sens_estimates_path, show_col_types = FALSE) |>
  distinct(analysis, outcome, pollutant, .keep_all = TRUE) |>
  left_join(primary_ame, by = c("outcome", "pollutant")) |>
  mutate(direction_matches = sign(ame_median) == sign(primary_ame_median)) |>
  select(analysis, outcome, pollutant,
         ame_median, ame_q025, ame_q975,
         primary_ame_median, primary_ame_q025, primary_ame_q975,
         direction_matches)

print(sens_comparison, n = Inf, width = Inf)
