# ============================================================
# 06d_results_primary.R — Results for the six primary BYM2 models
# Step 1: average marginal effects (AME) of a one-IQR pollutant increase,
# in percentage points of prevalence
# ============================================================

# Source 06b up to (not including) fit_primary(): Part 1 (dat, nb, W) plus
# COVARS_SPATIAL, OUTCOMES and POLLUTANTS. No models are fit.
lines_06b <- readLines("R/06b_models_spatial.R")
stop_at   <- grep("^fit_primary <- function", lines_06b) - 1
stopifnot(length(stop_at) == 1)
eval(parse(text = lines_06b[seq_len(stop_at)]), envir = globalenv())

IQRS <- c(pm25 = IQR(dat$pm25), no2 = IQR(dat$no2))

# This primary fit was refit under the SAP §8.2 fallback
ITER12K <- c("primary_depression_no2")

model_grid <- expand_grid(outcome = names(OUTCOMES), pollutant = POLLUTANTS) |>
  mutate(model = paste("primary", outcome, pollutant, sep = "_"))

# ---- Step 1: AME per IQR, one value per posterior draw ----
# Fits are loaded one at a time to keep memory down.
ame_draws <- pmap(model_grid, function(outcome, pollutant, model) {
  file <- if (model %in% ITER12K) paste0(model, "_iter12k") else model
  fit  <- readRDS(here("output", "models", paste0(file, ".rds")))

  dat_iqr <- dat |> mutate(across(all_of(pollutant), \(x) x + IQRS[[pollutant]]))

  p0 <- posterior_epred(fit, newdata = dat)
  p1 <- posterior_epred(fit, newdata = dat_iqr)
  rowMeans(p1 - p0) * 100
}) |>
  set_names(model_grid$model)

# Per-draw AMEs are kept for the E-values
saveRDS(ame_draws, path_table("primary_ame_draws.rds"))

primary_ame <- model_grid |>
  mutate(iqr        = unname(IQRS[pollutant]),
         ame_median = map_dbl(ame_draws, median),
         ame_q025   = map_dbl(ame_draws, \(x) quantile(x, 0.025)),
         ame_q975   = map_dbl(ame_draws, \(x) quantile(x, 0.975)),
         n_draws    = map_int(ame_draws, length)) |>
  select(-model)

print(primary_ame)
write_csv(primary_ame, path_table("primary_ame.csv"))

# ---- Step 2: pollutant coefficient, probability of direction, BH ----
# p = 2 * (1 - pd) (SAP §10.3); numeric p is kept unrounded.
format_p <- function(p) if_else(p < 0.001, "<0.001", sprintf("%.3f", p))

primary_coef <- pmap(model_grid, function(outcome, pollutant, model) {
  file  <- if (model %in% ITER12K) paste0(model, "_iter12k") else model
  fit   <- readRDS(here("output", "models", paste0(file, ".rds")))
  coef  <- paste0("b_", pollutant)
  draws <- as_draws_df(fit, variable = coef)[[coef]]

  pd <- max(mean(draws > 0), mean(draws < 0))
  tibble(outcome    = outcome,
         pollutant  = pollutant,
         b_median   = median(draws),
         b_q025     = quantile(draws, 0.025, names = FALSE),
         b_q975     = quantile(draws, 0.975, names = FALSE),
         pd         = pd,
         p          = 2 * (1 - pd))
}) |>
  list_rbind() |>
  mutate(p_display    = format_p(p),
         p_bh         = p.adjust(p, method = "BH"),
         p_bh_display = format_p(p_bh))

primary_results <- primary_ame |>
  left_join(primary_coef, by = c("outcome", "pollutant"))

write_csv(primary_results, path_table("primary_results.csv"))

primary_results |>
  select(outcome, pollutant, ame_median, ame_q025, ame_q975,
         pd, p_display, p_bh_display) |>
  print()

# ---- Step 3: non-spatial comparison, MCSE of spatial pd, labels ----

# A. Steps 1-2 quantities for one fit (used for the non-spatial models)
summarise_fit <- function(fit, pollutant) {
  dat_iqr <- dat |> mutate(across(all_of(pollutant), \(x) x + IQRS[[pollutant]]))
  ame <- rowMeans(posterior_epred(fit, newdata = dat_iqr) -
                    posterior_epred(fit, newdata = dat)) * 100

  coef  <- paste0("b_", pollutant)
  draws <- as_draws_df(fit, variable = coef)[[coef]]
  pd    <- max(mean(draws > 0), mean(draws < 0))

  tibble(ame_median = median(ame),
         ame_q025   = quantile(ame, 0.025, names = FALSE),
         ame_q975   = quantile(ame, 0.975, names = FALSE),
         b_median   = median(draws),
         b_q025     = quantile(draws, 0.025, names = FALSE),
         b_q975     = quantile(draws, 0.975, names = FALSE),
         pd         = pd,
         p          = 2 * (1 - pd))
}

# B. MCSE of the spatial pd, from the minority side of zero, using the chain
# structure. NA when every draw is on one side (the indicator is constant).
mcse_pd_of <- function(fit, pollutant) {
  coef <- paste0("b_", pollutant)
  m    <- extract_variable_matrix(as_draws_array(fit, variable = coef), coef)
  minority <- if (mean(m > 0) < mean(m < 0)) m > 0 else m < 0
  mcse_mean(minority * 1)
}

step3 <- pmap(model_grid, function(outcome, pollutant, model) {
  file   <- if (model %in% ITER12K) paste0(model, "_iter12k") else model
  fit_sp <- readRDS(here("output", "models", paste0(file, ".rds")))
  mcse_pd <- mcse_pd_of(fit_sp, pollutant)
  rm(fit_sp)

  fit_ns <- readRDS(here("output", "models",
                         paste0(paste("nonspatial", outcome, pollutant, sep = "_"), ".rds")))
  summarise_fit(fit_ns, pollutant) |>
    rename_with(\(x) paste0("ns_", x)) |>
    mutate(outcome = outcome, pollutant = pollutant,
           mcse_pd = mcse_pd, mcse_p = 2 * mcse_pd, .before = 1)
}) |>
  list_rbind() |>
  # BH across the six non-spatial models as their own family
  mutate(ns_p_display    = format_p(ns_p),
         ns_p_bh         = p.adjust(ns_p, method = "BH"),
         ns_p_bh_display = format_p(ns_p_bh))

# C. Labels (SAP §11.2), applied mechanically
primary_results <- primary_results |>
  left_join(step3, by = c("outcome", "pollutant")) |>
  mutate(label = case_when(
    p_bh >= 0.05                         ~ "attenuated",
    sign(b_median) == sign(ns_b_median)  ~ "retained",
    TRUE                                 ~ "reversed"
  ))

# D. Output
write_csv(primary_results, path_table("primary_results.csv"))

fmt_cri <- function(m, lo, hi) sprintf("%.3f (%.3f, %.3f)", m, lo, hi)

primary_results |>
  transmute(outcome, pollutant,
            ame     = fmt_cri(ame_median, ame_q025, ame_q975),
            p_bh    = p_bh_display,
            mcse_p,
            ns_ame  = fmt_cri(ns_ame_median, ns_ame_q025, ns_ame_q975),
            ns_p_bh = ns_p_bh_display,
            label) |>
  print()
