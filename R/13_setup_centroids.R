# ============================================================
# 13_setup_centroids.R — Shared set-up for the additional spatial analyses (13a-13e)
# Sources Part 1 of 06b (dat, nb, W, COVARS_SPATIAL, OUTCOMES, POLLUTANTS,
# make_priors) without fitting anything, then adds projected tract centroids
# (km, NAD83 / New York Long Island, EPSG:32118) used by the GAM-based checks.
# ============================================================

lines_06b <- readLines("R/06b_models_spatial.R")
stop_at   <- grep("^fit_primary <- function", lines_06b) - 1
stopifnot(length(stop_at) == 1)
if (any(grepl("brm(", lines_06b[seq_len(stop_at)], fixed = TRUE))) {
  stop("Lines 1-", stop_at, " of 06b contain brm(; refusing to run them (they must not fit models).")
}
eval(parse(text = lines_06b[seq_len(stop_at)]), envir = globalenv())

library(mgcv)

cent <- tr_geo |>
  st_transform(32118) |>
  st_point_on_surface() |>
  st_coordinates()
dat$x_km <- cent[, "X"] / 1000
dat$y_km <- cent[, "Y"] / 1000

IQRS <- c(pm25 = IQR(dat$pm25), no2 = IQR(dat$no2))

#' AME per IQR (percentage points) from a mgcv beta-regression fit, with a
#' 95% interval from 4,000 draws of the coefficient sampling distribution.
ame_iqr_gam <- function(fit, data, var, shift, n_draws = 4000) {
  d1 <- data
  d1[[var]] <- d1[[var]] + shift
  X0 <- predict(fit, data, type = "lpmatrix")
  X1 <- predict(fit, d1,   type = "lpmatrix")
  B  <- rmvn(n_draws, coef(fit), vcov(fit))
  a  <- colMeans(plogis(X1 %*% t(B)) - plogis(X0 %*% t(B))) * 100
  tibble(ame_median = median(a),
         ame_q025   = quantile(a, 0.025, names = FALSE),
         ame_q975   = quantile(a, 0.975, names = FALSE),
         pd         = max(mean(a > 0), mean(a < 0)))
}
