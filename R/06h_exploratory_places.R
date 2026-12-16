# ============================================================
# 06h_exploratory_places.R — Primary BYM2 models adjusted for the PLACES
# small-area model predictors (SAP §13.13; exploratory, not pre-specified)
# The PLACES age, sex, race/ethnicity and education shares (from 06g)
# replace pct_nh_black_z, pct_hispanic_z and pct_age65_z, and county is added.
# Resumable: completed fits are logged in exploratory_places_diagnostics.csv
# and skipped.
# ============================================================

# Source 06b up to (not including) fit_primary(): Part 1 (dat, nb, W) plus
# COVARS_SPATIAL, OUTCOMES, POLLUTANTS and make_priors(). No models are fit.
lines_06b <- readLines("R/06b_models_spatial.R")
stop_at   <- grep("^fit_primary <- function", lines_06b) - 1
stopifnot(length(stop_at) == 1)
eval(parse(text = lines_06b[seq_len(stop_at)]), envir = globalenv())

# ---- PLACES predictors (written by 06g) ----
PLACES_SHARES <- c("age_25_34", "age_35_44", "age_45_54", "age_55_64",
                   "age_65_74", "age_75_plus",        # reference: age 18-24
                   "pct_female",
                   "race_nh_black", "race_nh_asian",
                   "race_nh_other", "race_hispanic",  # reference: NH White
                   "edu_less_hs", "edu_hs_ged",
                   "edu_some_college")                # reference: bachelor's+

places_predictors <- read_csv(path_clean("places_predictors.csv"),
                              col_types = cols(geoid = col_character()))

dat <- dat |>
  left_join(places_predictors |> select(geoid, all_of(PLACES_SHARES)), by = "geoid") |>
  mutate(across(all_of(PLACES_SHARES), ~ as.numeric(scale(.x)), .names = "{.col}_z"))

PLACES_Z <- paste0(PLACES_SHARES, "_z")

stopifnot(
  nrow(dat) == N_ANALYTIC,
  identical(dat$geoid, rownames(W)),
  !anyNA(dat[c(PLACES_Z, "county_name")])
)

COVARS_PLACES <- c("log_density_z", "deprivation_index_z", "pct_uninsured_z",
                   PLACES_Z, "county_name")

IQRS <- c(pm25 = IQR(dat$pm25), no2 = IQR(dat$no2))

expl_estimates_path   <- path_table("exploratory_places_estimates.csv")
expl_diagnostics_path <- path_table("exploratory_places_diagnostics.csv")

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

# ---- Fitting helper ----
# The diagnostics row is written last, so it marks a fit as complete; duplicate
# estimate rows from an interrupted run are dropped when the tables are read back.
fit_exploratory <- function(outcome, pollutant, iter = 12000, suffix = "") {
  fit_id <- paste0(paste(outcome, pollutant, sep = "_"), suffix)

  if (file.exists(expl_diagnostics_path)) {
    done <- read_csv(expl_diagnostics_path, col_types = cols(.default = col_character()))
    if (fit_id %in% done$fit_id) return(invisible(NULL))
  }

  f <- as.formula(paste(OUTCOMES[[outcome]], "~",
                        paste(c(pollutant, COVARS_PLACES,
                                'car(W, gr = geoid, type = "bym2")'),
                              collapse = " + ")))

  t0  <- Sys.time()
  fit <- brm(f, family = Beta(), data = dat, data2 = list(W = W),
             prior = make_priors(pollutant),
             chains = 4, iter = iter, warmup = 3000, cores = 4,
             control = list(adapt_delta = 0.95), init = 0, seed = 2026)
  minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

  # AME per IQR (as in 06d Step 1)
  dat_iqr <- dat |> mutate(across(all_of(pollutant), \(x) x + IQRS[[pollutant]]))
  ame <- rowMeans(posterior_epred(fit, newdata = dat_iqr) -
                    posterior_epred(fit, newdata = dat)) * 100

  coef  <- paste0("b_", pollutant)
  draws <- as_draws_df(fit, variable = coef)[[coef]]
  pd    <- max(mean(draws > 0), mean(draws < 0))

  write_csv(tibble(outcome    = outcome,
                   pollutant  = pollutant,
                   ame_median = median(ame),
                   ame_q025   = quantile(ame, 0.025, names = FALSE),
                   ame_q975   = quantile(ame, 0.975, names = FALSE),
                   pd         = pd,
                   p          = 2 * (1 - pd)),
            expl_estimates_path, append = file.exists(expl_estimates_path))
  write_csv(summarise_convergence(set_names(list(fit), fit_id)) |>
              rename(fit_id = model) |>
              mutate(outcome = outcome, pollutant = pollutant,
                     minutes = minutes, .after = fit_id),
            expl_diagnostics_path, append = file.exists(expl_diagnostics_path))

  message(sprintf("%s: %.1f min", fit_id, minutes))
}

pair_grid <- expand_grid(outcome = names(OUTCOMES), pollutant = POLLUTANTS)

for (i in seq_len(nrow(pair_grid))) {
  fit_exploratory(pair_grid$outcome[i], pair_grid$pollutant[i])
}

fails_convergence <- function(d) {
  filter(d, max_rhat >= 1.01 | min_ess_bulk < 400 | min_ess_tail < 400 | divergences > 0)
}

# ---- Convergence fallback ----
# Fits failing the convergence check are rerun with iter = 24000, warmup = 3000
# and logged under fit_id with the suffix _24k.
expl_rerun <- read_csv(expl_diagnostics_path, show_col_types = FALSE) |>
  distinct(fit_id, .keep_all = TRUE) |>
  filter(!str_ends(fit_id, "_24k")) |>
  fails_convergence()

for (i in seq_len(nrow(expl_rerun))) {
  fit_exploratory(expl_rerun$outcome[i], expl_rerun$pollutant[i],
                  iter = 24000, suffix = "_24k")
}

# ---- Convergence check ----
# On the final fit for each pair: the _24k rerun where one exists.
expl_diagnostics <- read_csv(expl_diagnostics_path, show_col_types = FALSE) |>
  distinct(fit_id, .keep_all = TRUE)
has_24k <- str_remove(str_subset(expl_diagnostics$fit_id, "_24k$"), "_24k$")

expl_failing <- expl_diagnostics |>
  filter(!fit_id %in% has_24k) |>
  fails_convergence()

if (nrow(expl_failing) == 0) {
  message("All exploratory PLACES fits pass the convergence checks")
} else {
  message(nrow(expl_failing), " exploratory PLACES fit(s) fail the convergence checks:")
  print(expl_failing, n = Inf)
}

# ---- Comparison with the primary AMEs ----
fmt_cri <- function(m, lo, hi, digits = 3) {
  sprintf(paste0("%.", digits, "f (%.", digits, "f, %.", digits, "f)"), m, lo, hi)
}

primary_ame <- read_csv(path_table("primary_results.csv"), show_col_types = FALSE) |>
  transmute(outcome, pollutant,
            primary_ame = fmt_cri(ame_median, ame_q025, ame_q975))

# Estimate rows carry no fit_id. A completed _24k rerun is the last row written
# for its pair; otherwise the first row is the 12000-iteration fit.
read_csv(expl_estimates_path, show_col_types = FALSE) |>
  group_by(outcome, pollutant) |>
  slice(if (paste(first(outcome), first(pollutant), sep = "_") %in% has_24k) n() else 1) |>
  ungroup() |>
  transmute(outcome, pollutant,
            exploratory_ame = fmt_cri(ame_median, ame_q025, ame_q975)) |>
  left_join(primary_ame, by = c("outcome", "pollutant")) |>
  relocate(primary_ame, .before = exploratory_ame) |>
  print(n = Inf, width = Inf)
