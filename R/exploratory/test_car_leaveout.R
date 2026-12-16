# ============================================================
# test_car_leaveout.R — Can brms fit BYM2 with one tract given zero weight
# (so it does not inform the fit but stays in the data and in W), then
# compute that tract's log-likelihood? Exact refitting (reloo) and kfold
# both depend on this.
# Quick feasibility test only (2 chains, 1000 iter, nothing saved); not a result.
# ============================================================

# Source 06b up to (not including) fit_primary(): Part 1 (dat, nb, W) plus
# COVARS_SPATIAL, OUTCOMES and make_priors(). No models are fit or loaded.
lines_06b <- readLines("R/06b_models_spatial.R")
stop_at   <- grep("^fit_primary <- function", lines_06b) - 1
stopifnot(length(stop_at) == 1)
eval(parse(text = lines_06b[seq_len(stop_at)]), envir = globalenv())

# Row 1 is held out by giving it zero weight in the likelihood
dat_w <- dat |> mutate(w = 1)
dat_w$w[1] <- 0
stopifnot(nrow(dat_w) == N_ANALYTIC, sum(dat_w$w == 0) == 1)

f <- as.formula(paste(OUTCOMES[["cancer"]], "| weights(w) ~",
                      paste(c("no2", COVARS_SPATIAL,
                              'car(W, gr = geoid, type = "bym2")'),
                            collapse = " + ")))

# ---- Step 1: fit with tract 1 at zero weight ----
test_fit <- tryCatch({
  fit <- brm(f, family = Beta(), data = dat_w, data2 = list(W = W),
             prior = make_priors("no2"),
             chains = 2, iter = 1000, cores = 2,
             control = list(adapt_delta = 0.95), init = 0, seed = 2026)
  message("PASS (fit): tract ", dat_w$geoid[1], " given zero weight")
  fit
}, error = function(e) {
  message("FAIL (fit): ", conditionMessage(e))
  NULL
})

# ---- Step 2: log-likelihood of the held-out tract ----
ll_held_out <- NULL
if (is.null(test_fit)) {
  message("SKIP (log_lik): not attempted because the fit failed")
} else {
  ll_held_out <- tryCatch({
    ll <- log_lik(test_fit, newdata = mutate(dat_w[1, ], w = 1))
    print(dim(ll))
    stopifnot(ncol(ll) == 1, all(is.finite(ll)))
    message("PASS (log_lik): held-out tract log-likelihood is ",
            paste(dim(ll), collapse = " x "), " (draws x tracts), all finite")
    ll
  }, error = function(e) {
    message("FAIL (log_lik): ", conditionMessage(e))
    NULL
  })
}

# ---- Sanity check: held-out vs in-sample log-likelihood for tract 1 ----
# The held-out value should be similar or somewhat lower, not wildly different.
if (is.null(ll_held_out)) {
  message("SKIP (sanity check): no held-out log-likelihood to compare")
} else {
  tryCatch({
    fit_full <- readRDS(here("output", "models", "primary_cancer_no2.rds"))
    ll_in_sample <- log_lik(fit_full)[, 1]
    print(c(held_out  = mean(ll_held_out[, 1]),
            in_sample = mean(ll_in_sample)))
    message("PASS (sanity check): compare the two means above")
  }, error = function(e) {
    message("FAIL (sanity check): ", conditionMessage(e))
  })
}
