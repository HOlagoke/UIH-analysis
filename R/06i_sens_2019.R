# ============================================================
# 06i_sens_2019.R — Single-year (2019) exposure sensitivity
# Refits the six primary BYM2 models with 2019 CACES PM2.5 and NO2 in place
# of the 2015-2019 means. Same formula, covariates, priors, BYM2 setup and
# seed as 06b; sampling as in 06f (iter = 12000, warmup = 3000,
# adapt_delta = 0.95). [~2-3 h]
#
# The CACES 2019 product has no estimates for 84 of the 598 analytic tracts
# (all in Suffolk County; the tracts are absent from the national file, not
# just from the download). Both exposures are therefore fitted on the same
# 514 tracts, with the queen graph restricted to them:
#   analysis "2019"      2019 exposure         models sens2019_{outcome}_{pollutant}
#   analysis "2019_ref"  2015-2019 means       models sens2019ref_{outcome}_{pollutant}
# so the 2019 vs 2015-2019 comparison is not confounded by the change of sample.
# Covariate z-scores are kept as in 06b (standardized over all 598 tracts).
# AMEs use the primary IQRs (2015-2019 means over all 598 tracts, with the
# imputed means for the 84 tracts: PM2.5 0.89, NO2 3.93) so they are
# comparable with the primary estimates. The 84 tracts are not in either
# analysis here, so the fits are unaffected by the exposure fix.
# Convergence rule as in 06f/06h: a fit with max R-hat >= 1.01, bulk or tail
# ESS < 400 or any divergence is rerun with iter = 24000 (suffix _24k); if it
# still fails, it is rerun again with adapt_delta = 0.99 (suffix _24k_ad99).
#
# Input: data/raw/caces_2019/caces_PM25_NO2_2019.csv (CACES v1 empirical
# model, 2019, 2010 tract vintage; manual download, git-ignored).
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

# Primary IQRs, taken from the 2015-2019 means before they are replaced
IQRS <- c(pm25 = IQR(dat$pm25), no2 = IQR(dat$no2))

# ---- 2019 exposures ----
caces_2019_path <- path_raw("caces_2019", "caces_PM25_NO2_2019.csv")
if (!file.exists(caces_2019_path)) stop("2019 CACES file not found at ", caces_2019_path)

caces_2019 <- read_csv(caces_2019_path, col_types = cols(fips = col_character()),
                       show_col_types = FALSE) |>
  mutate(geoid = str_pad(fips, 11, pad = "0")) |>
  filter(year == 2019, str_sub(geoid, 1, 5) %in% COUNTY_FIPS) |>
  select(geoid, pollutant, pred_wght) |>
  pivot_wider(names_from = pollutant, values_from = pred_wght, names_prefix = "y2019_")

# ---- Restrict to the tracts with 2019 estimates ----
keep <- dat$geoid %in% caces_2019$geoid
message(sprintf("2019 CACES estimates for %d of %d analytic tracts", sum(keep), nrow(dat)))
stopifnot(sum(keep) == 514)  # as checked when the file was added; fails if the input changes

nb  <- subset(nb, keep)
W   <- W[keep, keep]
dat <- dat[keep, ] |> left_join(caces_2019, by = "geoid")
stopifnot(
  n.comp.nb(nb)$nc == 1,
  all(card(nb) > 0),
  isSymmetric(unname(W)),
  identical(rownames(W), dat$geoid),
  all(rowSums(W) == card(nb)),
  !anyNA(dat$y2019_pm25), !anyNA(dat$y2019_no2)
)

write_csv(tibble(pollutant    = POLLUTANTS,
                 n            = nrow(dat),
                 pearson_r    = c(cor(dat$pm25, dat$y2019_pm25), cor(dat$no2, dat$y2019_no2)),
                 mean_2015_19 = c(mean(dat$pm25), mean(dat$no2)),
                 mean_2019    = c(mean(dat$y2019_pm25), mean(dat$y2019_no2)),
                 iqr_2015_19  = c(IQR(dat$pm25), IQR(dat$no2)),
                 iqr_2019     = c(IQR(dat$y2019_pm25), IQR(dat$y2019_no2))),
          path_table("sens_2019_exposure_comparison.csv"))

# Each analysis gets its own data set, with the exposure columns named pm25
# and no2 so formulas, priors and coefficient names match 06b
EXPOSURES <- list(
  "2019"     = list(prefix = "sens2019",
                    data   = dat |> mutate(pm25 = y2019_pm25, no2 = y2019_no2)),
  "2019_ref" = list(prefix = "sens2019ref",
                    data   = dat)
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

fit_2019 <- function(analysis, outcome, pollutant, iter = 12000, adapt_delta = 0.95, suffix = "") {
  d      <- EXPOSURES[[analysis]]$data
  fit_id <- paste0(paste(EXPOSURES[[analysis]]$prefix, outcome, pollutant, sep = "_"), suffix)
  f <- as.formula(paste(OUTCOMES[[outcome]], "~",
                        paste(c(pollutant, COVARS_SPATIAL, 'car(W, gr = geoid, type = "bym2")'),
                              collapse = " + ")))
  t0  <- Sys.time()
  # file_refit = "on_change" does NOT detect changes to iter/adapt_delta: each step of the ladder has its own file name.
  fit <- brm(f, family = Beta(), data = d, data2 = list(W = W),
             prior = make_priors(pollutant),
             chains = 4, iter = iter, warmup = 3000, cores = 4,
             control = list(adapt_delta = adapt_delta), init = 0, seed = 2026,
             file = here("output", "models", fit_id), file_refit = "on_change")
  minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

  # AME per primary IQR (as in 06d Step 1 and 06f)
  p0    <- posterior_epred(fit, newdata = d)
  d_iqr <- d |> mutate(across(all_of(pollutant), \(x) x + IQRS[[pollutant]]))
  ame   <- rowMeans(posterior_epred(fit, newdata = d_iqr) - p0) * 100
  coef  <- paste0("b_", pollutant)
  draws <- as_draws_df(fit, variable = coef)[[coef]]

  diagnostics <- summarise_convergence(set_names(list(fit), fit_id)) |>
    rename(fit_id = model) |>
    mutate(analysis = analysis, outcome = outcome, pollutants = pollutant,
           minutes = minutes, .after = fit_id)
  message(sprintf("%s: %.1f min", fit_id, minutes))

  list(estimate = tibble(analysis       = analysis,
                         outcome        = outcome,
                         pollutant      = pollutant,
                         ame_median     = median(ame),
                         ame_q025       = quantile(ame, 0.025, names = FALSE),
                         ame_q975       = quantile(ame, 0.975, names = FALSE),
                         pd             = max(mean(draws > 0), mean(draws < 0)),
                         smoking_median = NA_real_,
                         smoking_q025   = NA_real_,
                         smoking_q975   = NA_real_),
       diagnostics = diagnostics)
}

# Rerun ladder: 12000 -> 24000 -> 24000 with adapt_delta = 0.99
ladder <- list(list(iter = 12000, adapt_delta = 0.95, suffix = ""),
               list(iter = 24000, adapt_delta = 0.95, suffix = "_24k"),
               list(iter = 24000, adapt_delta = 0.99, suffix = "_24k_ad99"))

est_rows <- list(); diag_rows <- list(); passes <- logical()
for (a in names(EXPOSURES)) for (o in names(OUTCOMES)) for (p in POLLUTANTS) {
  for (step in ladder) {
    res <- fit_2019(a, o, p, iter = step$iter, adapt_delta = step$adapt_delta, suffix = step$suffix)
    diag_rows[[length(diag_rows) + 1]] <- res$diagnostics
    if (!fails_convergence(res$diagnostics)) break
  }
  # The last fit in the ladder is reported, whether or not it passed.
  est_rows[[length(est_rows) + 1]] <- res$estimate
  passes <- c(passes, !fails_convergence(res$diagnostics))
}

sens_2019_estimates   <- list_rbind(est_rows)
sens_2019_diagnostics <- list_rbind(diag_rows)
write_csv(sens_2019_estimates,   path_table("sens_2019_estimates.csv"))
write_csv(sens_2019_diagnostics, path_table("sens_2019_diagnostics.csv"))

if (!all(passes)) {
  warning("Some 2019 fits still fail the convergence checks after the rerun ladder; see sens_2019_diagnostics.csv")
} else {
  message("All final 2019 fits pass the convergence checks")
}

# ---- Comparison: 2019 vs 2015-2019 on the same 514 tracts, and vs the primary ----
primary_ame <- read_csv(path_table("primary_results.csv"), show_col_types = FALSE) |>
  select(outcome, pollutant,
         primary_ame_median = ame_median,
         primary_ame_q025   = ame_q025,
         primary_ame_q975   = ame_q975)

sens_2019_estimates |>
  select(analysis, outcome, pollutant, ame_median, ame_q025, ame_q975) |>
  pivot_wider(names_from = analysis, values_from = c(ame_median, ame_q025, ame_q975)) |>
  left_join(primary_ame, by = c("outcome", "pollutant")) |>
  print(n = Inf, width = Inf)
