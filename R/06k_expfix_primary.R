# ============================================================
# 06k_expfix_primary.R — Primary models with the corrected exposures
# Refits the six primary BYM2 models and their six non-spatial counterparts
# on analytic_final.csv rebuilt after the CACES year-coverage fix in 03
# (84 Suffolk tracts with 2015-only data: PM2.5 and NO2 2015-2019 means
# imputed). Settings as in 06b: iter = 6000 (warmup iter/2), adapt_delta =
# 0.95, init = 0, seed = 2026; a fit failing max R-hat >= 1.01, bulk or tail
# ESS < 400 or any divergence is refit with iter = 12000, warmup = 3000
# (06b's SAP §8.2 fallback; suffix _iter12k).
# Then applies the 06d calculations: AME per IQR, coefficient, pd, p, BH,
# MCSE of the spatial pd, non-spatial comparison and labels. AMEs are given
# per the IQRs of the corrected exposures and per the original IQRs
# (primary_results.csv), so the comparison isolates the exposure change.
#
# New files only (nothing existing is overwritten):
#   output/models/{primary,nonspatial}_{outcome}_{pollutant}_expfix[_iter12k].rds
#   output/tables/expfix_convergence.csv
#   output/tables/primary_results_expfix.csv
#   output/tables/primary_results_expfix_comparison.csv
#
# The corrected exposures became the primary analysis afterwards: the _expfix
# fits were renamed to the standard primary/nonspatial file names used by
# 06b-06f and 12 (primary_depression_no2_expfix_iter12k ->
# primary_depression_no2_iter12k), and the pre-fix fits were moved to
# output/legacy/pre_expfix/models/. This script documents the comparison and
# is not part of the pipeline; rerunning it would refit under the _expfix names.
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

stopifnot("exposure_imputed" %in% names(dat), sum(dat$exposure_imputed) == 84)

current <- read_csv(path_table("primary_results.csv"), show_col_types = FALSE)

IQRS_NEW <- c(pm25 = IQR(dat$pm25), no2 = IQR(dat$no2))
IQRS_OLD <- current |> distinct(pollutant, iqr) |> deframe()
IQRS_OLD <- IQRS_OLD[c("pm25", "no2")]
print(rbind(new = IQRS_NEW, old = IQRS_OLD))

# ---- Fitting (06b settings) ----
summarise_convergence <- function(fit, model) {
  s  <- summarise_draws(as_draws_df(fit), "rhat", "ess_bulk", "ess_tail")
  np <- nuts_params(fit)
  tibble(model        = model,
         iter         = fit$fit@sim$iter,
         warmup       = fit$fit@sim$warmup,
         max_rhat     = max(s$rhat, na.rm = TRUE),
         min_ess_bulk = min(s$ess_bulk, na.rm = TRUE),
         min_ess_tail = min(s$ess_tail, na.rm = TRUE),
         divergences  = sum(np$Parameter == "divergent__" & np$Value == 1))
}

fails_convergence <- function(d) {
  d$max_rhat >= 1.01 | d$min_ess_bulk < 400 | d$min_ess_tail < 400 | d$divergences > 0
}

fit_expfix <- function(outcome, pollutant, spatial, iter = 6000, warmup = NULL, suffix = "") {
  model_name <- paste0(paste(if (spatial) "primary" else "nonspatial", outcome, pollutant,
                             sep = "_"), "_expfix", suffix)
  terms  <- c(pollutant, COVARS_SPATIAL, if (spatial) 'car(W, gr = geoid, type = "bym2")')
  f      <- as.formula(paste(OUTCOMES[[outcome]], "~", paste(terms, collapse = " + ")))
  priors <- make_priors(pollutant)
  if (!spatial) priors <- priors[priors$class != "sdcar", ]

  t0 <- Sys.time()
  # file_refit = "on_change" does NOT detect changes to iter/adapt_delta — use a new file name if sampling settings change.
  fit <- do.call(brm, c(
    list(formula = f, family = Beta(), data = dat,
         data2 = if (spatial) list(W = W),
         prior = priors, chains = 4, iter = iter, cores = 4,
         control = list(adapt_delta = 0.95), init = 0, seed = 2026,
         file = here("output", "models", model_name), file_refit = "on_change"),
    if (!is.null(warmup)) list(warmup = warmup)
  ))
  message(sprintf("%s: %.1f min", model_name,
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  list(fit = fit, diag = summarise_convergence(fit, model_name))
}

fit_with_fallback <- function(outcome, pollutant, spatial) {
  res  <- fit_expfix(outcome, pollutant, spatial)
  diag <- res$diag
  if (fails_convergence(res$diag)) {
    res  <- fit_expfix(outcome, pollutant, spatial, iter = 12000, warmup = 3000,
                       suffix = "_iter12k")
    diag <- bind_rows(diag, res$diag)
  }
  res$diag <- diag
  res
}

model_grid <- expand_grid(outcome = names(OUTCOMES), pollutant = POLLUTANTS)

# ---- 06d calculations for one fit ----
ame_per_iqr <- function(fit, pollutant, iqr) {
  dat_iqr <- dat |> mutate(across(all_of(pollutant), \(x) x + iqr))
  rowMeans(posterior_epred(fit, newdata = dat_iqr) - posterior_epred(fit, newdata = dat)) * 100
}

mcse_pd_of <- function(fit, pollutant) {
  coef <- paste0("b_", pollutant)
  m    <- extract_variable_matrix(as_draws_array(fit, variable = coef), coef)
  minority <- if (mean(m > 0) < mean(m < 0)) m > 0 else m < 0
  mcse_mean(minority * 1)
}

summarise_fit <- function(fit, pollutant) {
  a_new <- ame_per_iqr(fit, pollutant, IQRS_NEW[[pollutant]])
  a_old <- ame_per_iqr(fit, pollutant, IQRS_OLD[[pollutant]])
  coef  <- paste0("b_", pollutant)
  draws <- as_draws_df(fit, variable = coef)[[coef]]
  pd    <- max(mean(draws > 0), mean(draws < 0))
  tibble(iqr_new        = IQRS_NEW[[pollutant]],
         ame_median     = median(a_new),
         ame_q025       = quantile(a_new, 0.025, names = FALSE),
         ame_q975       = quantile(a_new, 0.975, names = FALSE),
         iqr_old        = IQRS_OLD[[pollutant]],
         ame_old_iqr_median = median(a_old),
         ame_old_iqr_q025   = quantile(a_old, 0.025, names = FALSE),
         ame_old_iqr_q975   = quantile(a_old, 0.975, names = FALSE),
         n_draws        = length(a_new),
         b_median       = median(draws),
         b_q025         = quantile(draws, 0.025, names = FALSE),
         b_q975         = quantile(draws, 0.975, names = FALSE),
         pd             = pd,
         p              = 2 * (1 - pd))
}

# ---- Fit and summarise, one model at a time ----
conv_rows <- list()
results <- pmap(model_grid, function(outcome, pollutant) {
  sp <- fit_with_fallback(outcome, pollutant, spatial = TRUE)
  ns <- fit_with_fallback(outcome, pollutant, spatial = FALSE)
  conv_rows[[length(conv_rows) + 1]] <<- bind_rows(sp$diag, ns$diag)

  bind_cols(
    tibble(outcome = outcome, pollutant = pollutant,
           spatial_fit = last(sp$diag$model), nonspatial_fit = last(ns$diag$model),
           spatial_passes = !fails_convergence(slice_tail(sp$diag, n = 1)),
           nonspatial_passes = !fails_convergence(slice_tail(ns$diag, n = 1)),
           mcse_pd = mcse_pd_of(sp$fit, pollutant)),
    summarise_fit(sp$fit, pollutant),
    summarise_fit(ns$fit, pollutant) |> select(-iqr_new, -iqr_old, -n_draws) |>
      rename_with(\(x) paste0("ns_", x))
  )
}) |>
  list_rbind()

expfix_convergence <- list_rbind(conv_rows)
write_csv(expfix_convergence, path_table("expfix_convergence.csv"))
print(expfix_convergence, n = Inf, width = Inf)

format_p <- function(p) if_else(p < 0.001, "<0.001", sprintf("%.3f", p))

# BH within each family of six (spatial; non-spatial), as in 06d; labels (SAP §11.2)
primary_results_expfix <- results |>
  mutate(mcse_p          = 2 * mcse_pd,
         p_display       = format_p(p),
         p_bh            = p.adjust(p, method = "BH"),
         p_bh_display    = format_p(p_bh),
         ns_p_display    = format_p(ns_p),
         ns_p_bh         = p.adjust(ns_p, method = "BH"),
         ns_p_bh_display = format_p(ns_p_bh),
         label = case_when(
           p_bh >= 0.05                         ~ "attenuated",
           sign(b_median) == sign(ns_b_median)  ~ "retained",
           TRUE                                 ~ "reversed"))

write_csv(primary_results_expfix, path_table("primary_results_expfix.csv"))

if (!all(primary_results_expfix$spatial_passes & primary_results_expfix$nonspatial_passes)) {
  warning("Some expfix fits still fail the convergence checks; see expfix_convergence.csv")
}

# ---- Side-by-side comparison with the current results ----
comparison <- current |>
  select(outcome, pollutant,
         cur_ame = ame_median, cur_q025 = ame_q025, cur_q975 = ame_q975,
         cur_p_bh = p_bh, cur_ns_ame = ns_ame_median, cur_ns_q025 = ns_ame_q025,
         cur_ns_q975 = ns_ame_q975, cur_ns_p_bh = ns_p_bh, cur_label = label) |>
  left_join(primary_results_expfix |>
              select(outcome, pollutant,
                     fix_ame = ame_median, fix_q025 = ame_q025, fix_q975 = ame_q975,
                     fix_ame_oldiqr = ame_old_iqr_median, fix_q025_oldiqr = ame_old_iqr_q025,
                     fix_q975_oldiqr = ame_old_iqr_q975, fix_p_bh = p_bh,
                     fix_ns_ame = ns_ame_median, fix_ns_q025 = ns_ame_q025,
                     fix_ns_q975 = ns_ame_q975,
                     fix_ns_ame_oldiqr = ns_ame_old_iqr_median,
                     fix_ns_q025_oldiqr = ns_ame_old_iqr_q025,
                     fix_ns_q975_oldiqr = ns_ame_old_iqr_q975,
                     fix_ns_p_bh = ns_p_bh, fix_label = label),
            by = c("outcome", "pollutant")) |>
  mutate(label_changes = cur_label != fix_label)

write_csv(comparison, path_table("primary_results_expfix_comparison.csv"))
print(comparison, n = Inf, width = Inf)
