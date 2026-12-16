# ============================================================
# 13b_knn_bym2.R — Neighbour-definition sensitivity
# Refits the six primary BYM2 models with a symmetric k-nearest-neighbour
# graph (k = 6, close to the queen mean of 6.1) instead of queen contiguity.
# Same formula, priors and seed as 06b. Sampling follows the 06e/06f
# convention (iter = 12000, warmup = 3000, adapt_delta = 0.95). [~1-1.5 h]
# Convergence rule as in 06f/06h: a fit with max R-hat >= 1.01, bulk or tail
# ESS < 400 or any divergence is rerun with iter = 24000 (suffix _24k); if it
# still fails, it is rerun again with adapt_delta = 0.99 (suffix _24k_ad99).
# ============================================================

source("R/13_setup_centroids.R")

nb_knn <- make.sym.nb(knn2nb(knearneigh(cbind(dat$x_km, dat$y_km), k = 6)))
W_knn  <- nb2mat(nb_knn, style = "B"); rownames(W_knn) <- dat$geoid
stopifnot(n.comp.nb(nb_knn)$nc == 1, isSymmetric(unname(W_knn)))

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

fit_knn <- function(o, p, iter = 12000, adapt_delta = 0.95, suffix = "") {
  fit_id <- paste0(paste("knn6", o, p, sep = "_"), suffix)
  f <- as.formula(paste(OUTCOMES[[o]], "~", paste(c(p, COVARS_SPATIAL,
                  'car(W_knn, gr = geoid, type = "bym2")'), collapse = " + ")))
  t0  <- Sys.time()
  # file_refit = "on_change" does NOT detect changes to iter/adapt_delta — use a new file name if sampling settings change.
  fit <- brm(f, family = Beta(), data = dat, data2 = list(W_knn = W_knn),
             prior = make_priors(p), chains = 4, iter = iter, warmup = 3000, cores = 4,
             control = list(adapt_delta = adapt_delta), init = 0, seed = 2026,
             file = here("output", "models", fit_id), file_refit = "on_change")
  minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

  p0 <- posterior_epred(fit, newdata = dat)
  d1 <- dat; d1[[p]] <- d1[[p]] + IQRS[[p]]
  ame <- rowMeans(posterior_epred(fit, newdata = d1) - p0) * 100
  dr  <- as_draws_df(fit, variable = c("rhocar", "sdcar"))
  diag <- summarise_convergence(set_names(list(fit), fit_id)) |>
    rename(fit_id = model) |>
    mutate(outcome = o, pollutant = p, iter = iter, adapt_delta = adapt_delta,
           minutes = minutes, .after = fit_id)
  message(sprintf("%s: %.1f min", fit_id, minutes))

  list(estimate = tibble(fit_id = fit_id, outcome = o, pollutant = p,
                         ame_median = median(ame), ame_q025 = quantile(ame, .025),
                         ame_q975 = quantile(ame, .975),
                         rho = median(dr$rhocar), sdcar = median(dr$sdcar),
                         max_rhat = diag$max_rhat),
       diagnostics = diag)
}

# Rerun ladder: 12000 -> 24000 -> 24000 with adapt_delta = 0.99
ladder <- list(list(iter = 12000, adapt_delta = 0.95, suffix = ""),
               list(iter = 24000, adapt_delta = 0.95, suffix = "_24k"),
               list(iter = 24000, adapt_delta = 0.99, suffix = "_24k_ad99"))

knn_rows <- list(); knn_diag <- list()
for (o in names(OUTCOMES)) for (p in POLLUTANTS) {
  for (step in ladder) {
    res <- fit_knn(o, p, iter = step$iter, adapt_delta = step$adapt_delta, suffix = step$suffix)
    knn_diag[[length(knn_diag) + 1]] <- res$diagnostics
    if (!fails_convergence(res$diagnostics)) break
  }
  # The last fit in the ladder is reported, whether or not it passed.
  knn_rows[[length(knn_rows) + 1]] <- res$estimate |>
    mutate(passes_convergence = !fails_convergence(res$diagnostics))
}

knn_results <- list_rbind(knn_rows)
write_csv(list_rbind(knn_diag), path_table("knn6_diagnostics.csv"))
write_csv(knn_results, path_table("knn6_sensitivity.csv"))

if (!all(knn_results$passes_convergence)) {
  warning("Some kNN fits still fail the convergence checks after the rerun ladder; see knn6_diagnostics.csv")
} else {
  message("All final kNN fits pass the convergence checks")
}
