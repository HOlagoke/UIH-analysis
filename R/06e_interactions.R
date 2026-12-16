# ============================================================
# 06e_interactions.R — Pollutant x deprivation interaction models (SAP §12)
# Part A: fit the six spatial (BYM2) and six non-spatial interaction models
# and check convergence. No estimates are printed or saved in Part A.
# Part B: interaction coefficients, BH, conditional AMEs and labels.
# ============================================================

# Source 06b up to (not including) fit_primary(): Part 1 (dat, nb, W) plus
# COVARS_SPATIAL, OUTCOMES, POLLUTANTS and make_priors(). No models are fit.
lines_06b <- readLines("R/06b_models_spatial.R")
stop_at   <- grep("^fit_primary <- function", lines_06b) - 1
stopifnot(length(stop_at) == 1)
eval(parse(text = lines_06b[seq_len(stop_at)]), envir = globalenv())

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

# ---- Part A: interaction fits ----
# Primary formula plus <pollutant>:deprivation_index_z. The class-b prior in
# make_priors() covers the interaction term; the non-spatial models drop the
# sdcar prior because brms errors on a prior for a class not in the model.
# Each fit's convergence row is computed straight away so the 12 fits are
# not all held in memory at once.
fit_interaction <- function(outcome, pollutant, spatial) {
  model_name <- paste(if (spatial) "interaction" else "interaction_ns",
                      outcome, pollutant, sep = "_")
  rhs <- c(pollutant, COVARS_SPATIAL, paste0(pollutant, ":deprivation_index_z"),
           if (spatial) 'car(W, gr = geoid, type = "bym2")')
  f <- as.formula(paste(OUTCOMES[[outcome]], "~", paste(rhs, collapse = " + ")))

  priors <- make_priors(pollutant)
  if (!spatial) priors <- priors[priors$class != "sdcar", ]

  t0 <- Sys.time()
  # file_refit = "on_change" does NOT detect changes to iter/adapt_delta — use a new file name if sampling settings change.
  fit <- brm(f, family = Beta(), data = dat,
             data2 = if (spatial) list(W = W),
             prior = priors,
             chains = 4, iter = if (spatial) 12000 else 6000, warmup = 3000,
             cores = 4, control = list(adapt_delta = 0.95), init = 0, seed = 2026,
             file = here("output", "models", model_name),
             file_refit = "on_change")
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  message(sprintf("%s: %.1f min", model_name, elapsed))

  summarise_convergence(set_names(list(fit), model_name)) |>
    mutate(iter   = fit$fit@sim$iter,
           warmup = fit$fit@sim$warmup,
           .after = model)
}

model_grid <- expand_grid(spatial   = c(TRUE, FALSE),
                          outcome   = names(OUTCOMES),
                          pollutant = POLLUTANTS)

interaction_convergence <- pmap(model_grid, \(spatial, outcome, pollutant)
                                  fit_interaction(outcome, pollutant, spatial)) |>
  list_rbind()

print(interaction_convergence)
write_csv(interaction_convergence, path_table("interaction_convergence.csv"))

# ============================================================
# Part B: interaction results (SAP §10.3, §11.2, §12)
# ============================================================

IQRS     <- c(pm25 = IQR(dat$pm25), no2 = IQR(dat$no2))
DEP_PCTS <- setNames(quantile(dat$deprivation_index_z, c(0.25, 0.50, 0.75), names = FALSE),
                     c("p25", "p50", "p75"))

format_p <- function(p) if_else(p < 0.001, "<0.001", sprintf("%.3f", p))
fmt_cri  <- function(m, lo, hi, digits = 3) {
  sprintf(paste0("%.", digits, "f (%.", digits, "f, %.", digits, "f)"), m, lo, hi)
}

# Interaction coefficient, pd and p = 2 * (1 - pd); for spatial fits the MCSE
# of pd from the minority side of zero, using the chain structure (as in 06d).
# Conditional AMEs: every tract set to the given deprivation percentile, then
# the AME of a one-IQR pollutant increase in percentage points (as in 06d Step 1).
summarise_interaction <- function(fit, pollutant, spatial) {
  coef  <- paste0("b_", pollutant, ":deprivation_index_z")
  m     <- extract_variable_matrix(as_draws_array(fit, variable = coef), coef)
  draws <- as.vector(m)
  pd    <- max(mean(draws > 0), mean(draws < 0))

  out <- tibble(int_median = median(draws),
                int_q025   = quantile(draws, 0.025, names = FALSE),
                int_q975   = quantile(draws, 0.975, names = FALSE),
                pd         = pd,
                p          = 2 * (1 - pd))

  if (spatial) {
    minority    <- if (mean(m > 0) < mean(m < 0)) m > 0 else m < 0
    out$mcse_pd <- mcse_mean(minority * 1)
    out$mcse_p  <- 2 * out$mcse_pd
  }

  for (pct in names(DEP_PCTS)) {
    dat_q  <- dat |> mutate(deprivation_index_z = DEP_PCTS[[pct]])
    dat_q1 <- dat_q |> mutate(across(all_of(pollutant), \(x) x + IQRS[[pollutant]]))
    ame <- rowMeans(posterior_epred(fit, newdata = dat_q1) -
                      posterior_epred(fit, newdata = dat_q)) * 100
    out[[paste0("ame_", pct, "_median")]] <- median(ame)
    out[[paste0("ame_", pct, "_q025")]]   <- quantile(ame, 0.025, names = FALSE)
    out[[paste0("ame_", pct, "_q975")]]   <- quantile(ame, 0.975, names = FALSE)
  }

  out
}

pair_grid <- expand_grid(outcome = names(OUTCOMES), pollutant = POLLUTANTS)

# Fits are loaded one at a time to keep memory down
interaction_results <- pmap(pair_grid, function(outcome, pollutant) {
  fit_sp <- readRDS(here("output", "models",
                         paste0(paste("interaction", outcome, pollutant, sep = "_"), ".rds")))
  sp <- summarise_interaction(fit_sp, pollutant, spatial = TRUE)
  rm(fit_sp)

  fit_ns <- readRDS(here("output", "models",
                         paste0(paste("interaction_ns", outcome, pollutant, sep = "_"), ".rds")))
  ns <- summarise_interaction(fit_ns, pollutant, spatial = FALSE) |>
    rename_with(\(x) paste0("ns_", x))

  bind_cols(tibble(outcome = outcome, pollutant = pollutant), sp, ns)
}) |>
  list_rbind() |>
  # BH within each family of six (secondary family, SAP §10.3)
  mutate(p_display       = format_p(p),
         p_bh            = p.adjust(p, method = "BH"),
         p_bh_display    = format_p(p_bh),
         ns_p_display    = format_p(ns_p),
         ns_p_bh         = p.adjust(ns_p, method = "BH"),
         ns_p_bh_display = format_p(ns_p_bh),
         dep_z_p25 = DEP_PCTS[["p25"]],
         dep_z_p50 = DEP_PCTS[["p50"]],
         dep_z_p75 = DEP_PCTS[["p75"]]) |>
  # Labels (SAP §11.2) on the interaction term, applied mechanically
  mutate(label = case_when(
    p_bh >= 0.05                              ~ "attenuated",
    sign(int_median) == sign(ns_int_median)   ~ "retained",
    TRUE                                      ~ "reversed"
  ))

# Not interaction_results.csv: that name is the v1 betareg output of 06_models_beta.R
write_csv(interaction_results, path_table("interaction_results_spatial.csv"))

interaction_results |>
  transmute(outcome, pollutant,
            interaction    = fmt_cri(int_median, int_q025, int_q975, digits = 4),
            p_bh           = p_bh_display,
            mcse_p,
            ns_interaction = fmt_cri(ns_int_median, ns_int_q025, ns_int_q975, digits = 4),
            ns_p_bh        = ns_p_bh_display,
            label,
            ame_dep_p25    = fmt_cri(ame_p25_median, ame_p25_q025, ame_p25_q975),
            ame_dep_p50    = fmt_cri(ame_p50_median, ame_p50_q025, ame_p50_q975),
            ame_dep_p75    = fmt_cri(ame_p75_median, ame_p75_q025, ame_p75_q975)) |>
  print(width = Inf)
