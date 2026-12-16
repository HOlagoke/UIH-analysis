# ============================================================
# 06c_cv_spatial.R — Exact refits and 10-fold CV for the LOO comparison
# of spatial (BYM2) vs non-spatial models (SAP §8.5)
#   psis        : cancer x pm25, cancer x no2, fmd x pm25, fmd x no2
#                 (<= 6 high Pareto k tracts; PSIS-LOO from 06b kept as is)
#   exact_refit : none (tier 7-30 high Pareto k tracts)
#   kfold10     : depression x pm25, depression x no2 (tier > 30)
# Tiers from spatial_checks_primary.csv with the corrected exposures (06b):
# 6, 4, 136, 112, 6 and 6 high-k tracts. Before the exposure fix, cancer x no2
# (7) and fmd x pm25 (10) were in the exact-refit tier.
# Held-out tracts get zero likelihood weight but stay in the data and in W
# (see R/exploratory/test_car_leaveout.R). Diagnostics only; no coefficients.
# Resumable: completed fits are logged and skipped on rerun.
# ============================================================

# Source 06b up to (not including) fit_primary(): Part 1 (dat, nb, W) plus
# COVARS_SPATIAL, OUTCOMES, POLLUTANTS and make_priors(). No models are fit.
lines_06b <- readLines("R/06b_models_spatial.R")
stop_at   <- grep("^fit_primary <- function", lines_06b) - 1
stopifnot(length(stop_at) == 1)
eval(parse(text = lines_06b[seq_len(stop_at)]), envir = globalenv())

cv_pointwise_path    <- path_table("cv_pointwise.csv")
cv_diagnostics_path  <- path_table("cv_fit_diagnostics.csv")
kfold_folds_path     <- path_table("kfold_folds.csv")

CV_PLAN <- tribble(
  ~outcome,     ~pollutant, ~method,
  "cancer",     "pm25",     "psis",
  "cancer",     "no2",      "psis",
  "depression", "pm25",     "kfold10",
  "depression", "no2",      "kfold10",
  "fmd",        "pm25",     "psis",
  "fmd",        "no2",      "psis"
)

model_name <- function(outcome, pollutant, spatial) {
  paste(if (spatial) "primary" else "nonspatial", outcome, pollutant, sep = "_")
}

# ---- PSIS-LOO from the saved 06b fits ----
# Only the loo criterion is kept from each fit, so the 12 fits are not all in
# memory at once. This primary fit was refit under the SAP §8.2 fallback.
ITER12K <- c("primary_depression_no2")

model_grid  <- expand_grid(outcome = names(OUTCOMES), pollutant = POLLUTANTS)
model_names <- c(model_name(model_grid$outcome, model_grid$pollutant, TRUE),
                 model_name(model_grid$outcome, model_grid$pollutant, FALSE))

loos <- map(set_names(model_names), function(model) {
  file <- if (model %in% ITER12K) paste0(model, "_iter12k") else model
  fit  <- readRDS(here("output", "models", paste0(file, ".rds")))
  stopifnot(!is.null(fit$criteria$loo))
  fit$criteria$loo
})

# ---- Core helper ----
log_mean_exp <- function(x) {
  m <- max(x)
  m + log(mean(exp(x - m)))
}

heldout_elpd <- function(outcome, pollutant, spatial, holdout_rows,
                         iter, warmup = floor(iter / 2)) {
  dat_w <- dat |> mutate(w = 1)
  dat_w$w[holdout_rows] <- 0

  rhs <- c(pollutant, COVARS_SPATIAL,
           if (spatial) 'car(W, gr = geoid, type = "bym2")')
  f <- as.formula(paste(OUTCOMES[[outcome]], "| weights(w) ~",
                        paste(rhs, collapse = " + ")))

  priors <- make_priors(pollutant)
  if (!spatial) priors <- priors[priors$class != "sdcar", ]

  fit <- brm(f, family = Beta(), data = dat_w,
             data2 = if (spatial) list(W = W),
             prior = priors,
             chains = 4, iter = iter, warmup = warmup, cores = 4,
             control = list(adapt_delta = 0.95), init = 0, seed = 2026)

  ll <- log_lik(fit, newdata = mutate(dat_w[holdout_rows, ], w = 1))
  stopifnot(ncol(ll) == length(holdout_rows), all(is.finite(ll)))

  s  <- summarise_draws(as_draws_df(fit), "rhat", "ess_bulk")
  np <- nuts_params(fit)

  list(pointwise   = tibble(geoid = dat$geoid[holdout_rows],
                            elpd  = apply(ll, 2, log_mean_exp)),
       diagnostics = tibble(max_rhat     = max(s$rhat, na.rm = TRUE),
                            min_ess_bulk = min(s$ess_bulk, na.rm = TRUE),
                            divergences  = sum(np$Parameter == "divergent__" &
                                                 np$Value == 1)))
}

# ---- Resumable runner ----
# The diagnostics row is written last, so it marks a fit as complete. If a run
# stops between the two writes, the rerun repeats that fit and the duplicate
# pointwise rows are dropped when the final table is built.
is_done <- function(model, method, holdout) {
  if (!file.exists(cv_diagnostics_path)) return(FALSE)
  done <- read_csv(cv_diagnostics_path, col_types = cols(.default = col_character()))
  any(done$model == model & done$method == method & done$holdout == holdout)
}

run_holdout <- function(outcome, pollutant, spatial, method, holdout,
                        holdout_rows, iter, warmup = floor(iter / 2)) {
  model <- model_name(outcome, pollutant, spatial)
  if (is_done(model, method, holdout)) return(invisible(NULL))

  t0  <- Sys.time()
  res <- heldout_elpd(outcome, pollutant, spatial, holdout_rows, iter, warmup)
  minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

  write_csv(res$pointwise |> mutate(model = model, method = method, .before = 1),
            cv_pointwise_path, append = file.exists(cv_pointwise_path))
  write_csv(res$diagnostics |>
              mutate(model = model, method = method, holdout = holdout,
                     iter = iter, warmup = warmup, minutes = minutes, .before = 1),
            cv_diagnostics_path, append = file.exists(cv_diagnostics_path))

  message(sprintf("%s %s %s: %.1f min", model, method, holdout, minutes))
}

# ---- Exact refits (SAP §8.5, tier 7-30) ----
# Union of Pareto k > 0.7 tracts in the spatial and non-spatial PSIS-LOO;
# both models are refit once per tract.
high_k_geoids <- function(outcome, pollutant) {
  ids <- union(loo::pareto_k_ids(loos[[model_name(outcome, pollutant, TRUE)]],  0.7),
               loo::pareto_k_ids(loos[[model_name(outcome, pollutant, FALSE)]], 0.7))
  dat$geoid[sort(ids)]
}

exact_pairs <- CV_PLAN |> filter(method == "exact_refit")

for (i in seq_len(nrow(exact_pairs))) {
  o <- exact_pairs$outcome[i]
  p <- exact_pairs$pollutant[i]
  refit_geoids <- high_k_geoids(o, p)
  message(sprintf("%s x %s: %d tracts to refit exactly", o, p, length(refit_geoids)))

  for (g in refit_geoids) {
    for (spatial in c(TRUE, FALSE)) {
      run_holdout(o, p, spatial, "exact_refit", holdout = g,
                  holdout_rows = which(dat$geoid == g), iter = 6000)
    }
  }
}

# ---- 10-fold CV (SAP §8.5, tier > 30) ----
# One fold assignment, shared by spatial and non-spatial and both pollutants.
if (file.exists(kfold_folds_path)) {
  folds <- read_csv(kfold_folds_path, col_types = cols(geoid = col_character(),
                                                       fold  = col_integer()))
} else {
  set.seed(2026)
  folds <- tibble(geoid = dat$geoid,
                  fold  = sample(rep(1:10, length.out = nrow(dat))))
  write_csv(folds, kfold_folds_path)
}
stopifnot(identical(folds$geoid, dat$geoid))

kfold_pairs <- CV_PLAN |> filter(method == "kfold10")

for (i in seq_len(nrow(kfold_pairs))) {
  o <- kfold_pairs$outcome[i]
  p <- kfold_pairs$pollutant[i]

  for (spatial in c(TRUE, FALSE)) {
    # Depression x no2 spatial needed the SAP §8.2 fallback settings.
    # Warmup is 3000 either way (iter / 2 for the 6000-iteration fits).
    long <- spatial && o == "depression" && p == "no2"
    for (k in 1:10) {
      run_holdout(o, p, spatial, "kfold10", holdout = sprintf("fold_%02d", k),
                  holdout_rows = which(folds$fold == k),
                  iter = if (long) 12000 else 6000, warmup = 3000)
    }
  }
}

# ---- Convergence fallback for refits (SAP §8.2) ----
# Refits failing any check are rerun with longer chains under "<method>_12k",
# so the resumable logic treats them as new fits; pointwise_elpd() then
# prefers the _12k result for those tracts.
fails_convergence <- function(max_rhat, min_ess_bulk, divergences) {
  max_rhat >= 1.01 | min_ess_bulk < 400 | divergences > 0
}

read_cv_diagnostics <- function() {
  read_csv(cv_diagnostics_path, col_types = cols(holdout = col_character())) |>
    distinct(model, method, holdout, .keep_all = TRUE)
}

holdout_rows_of <- function(method, holdout) {
  if (method == "exact_refit") which(dat$geoid == holdout)
  else which(folds$fold == as.integer(str_remove(holdout, "^fold_")))
}

# Fits already run at 12000 iterations are not rerun: the same settings and
# seed would reproduce the same draws. They are reported below if they fail.
to_rerun <- read_cv_diagnostics() |>
  filter(!str_ends(method, "_12k"), iter < 12000,
         fails_convergence(max_rhat, min_ess_bulk, divergences))

for (i in seq_len(nrow(to_rerun))) {
  parts <- str_split_fixed(to_rerun$model[i], "_", 3)
  run_holdout(outcome = parts[2], pollutant = parts[3],
              spatial = parts[1] == "primary",
              method  = paste0(to_rerun$method[i], "_12k"),
              holdout = to_rerun$holdout[i],
              holdout_rows = holdout_rows_of(to_rerun$method[i], to_rerun$holdout[i]),
              iter = 12000, warmup = 3000)
}

# Latest result per refit (the _12k rerun if there is one)
still_failing <- read_cv_diagnostics() |>
  mutate(base_method = str_remove(method, "_12k$")) |>
  arrange(model, base_method, holdout, str_ends(method, "_12k")) |>
  group_by(model, base_method, holdout) |>
  slice_tail(n = 1) |>
  ungroup() |>
  filter(fails_convergence(max_rhat, min_ess_bulk, divergences)) |>
  select(-base_method)

if (nrow(still_failing) == 0) {
  message("All refits pass the convergence checks")
} else {
  message(nrow(still_failing), " refit(s) still fail the convergence checks:")
  print(still_failing, n = Inf)
}

# ---- Final comparison table ----
cv_pointwise <- read_csv(cv_pointwise_path, col_types = cols(geoid = col_character())) |>
  distinct(model, method, geoid, .keep_all = TRUE)

pointwise_elpd <- function(outcome, pollutant, spatial, method) {
  model <- model_name(outcome, pollutant, spatial)
  psis  <- set_names(loos[[model]]$pointwise[, "elpd_loo"], dat$geoid)
  if (method == "psis") return(psis)

  # Use the _12k rerun for a tract when one exists, otherwise the original
  cv <- cv_pointwise |>
    filter(model == .env$model,
           method %in% c(.env$method, paste0(.env$method, "_12k"))) |>
    arrange(geoid, method == .env$method) |>
    distinct(geoid, .keep_all = TRUE)

  if (method == "exact_refit") {
    refit_geoids <- high_k_geoids(outcome, pollutant)
    stopifnot(setequal(cv$geoid, refit_geoids))
    psis[cv$geoid] <- cv$elpd
    return(psis)
  }

  # kfold10: every tract is held out exactly once
  stopifnot(nrow(cv) == nrow(dat), setequal(cv$geoid, dat$geoid))
  set_names(cv$elpd, cv$geoid)[dat$geoid]
}

spatial_checks_final <- pmap(CV_PLAN, function(outcome, pollutant, method) {
  d <- pointwise_elpd(outcome, pollutant, TRUE,  method) -
       pointwise_elpd(outcome, pollutant, FALSE, method)
  tibble(outcome               = outcome,
         pollutant             = pollutant,
         method                = method,
         elpd_diff_sp_minus_ns = sum(d),
         elpd_diff_se          = sqrt(length(d)) * sd(d),
         preferred             = if (sum(d) > 0) "spatial" else "nonspatial")
}) |>
  list_rbind()

print(spatial_checks_final)
write_csv(spatial_checks_final, path_table("spatial_checks_primary_final.csv"))
