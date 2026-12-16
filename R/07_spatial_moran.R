# ============================================================
# 07_spatial_moran.R — Residual spatial autocorrelation
#
# Queen contiguity weights on 2010-vintage tract boundaries,
# Moran's I on the residuals of each adjusted single-pollutant model.
#
# Outputs: output/tables/moran_results.csv
#          output/tables/neighbor_diagnostics.csv
# ============================================================

source(here::here("R", "00_setup.R"))
library(betareg)
library(tigris)
library(sf)
library(spdep)

options(tigris_use_cache = TRUE)

analytic <- read_analytic()
models <- readRDS(here("output", "models", "beta_models.rds"))

# ---- Tract geometry ----------------------------------------

ny_tracts <- tracts(state = "NY", year = TRACT_VINTAGE, cb = TRUE) |>
  filter(COUNTYFP %in% COUNTY_CODES) |>
  mutate(geoid = str_sub(GEO_ID, -11, -1)) |>
  filter(geoid %in% analytic$geoid)

# Polygon order must match analytic's row order so residuals attach to
# the right tract. Assert rather than assume.
ny_tracts <- ny_tracts |> arrange(match(geoid, analytic$geoid))

stopifnot(
  nrow(ny_tracts) == nrow(analytic),
  identical(ny_tracts$geoid, analytic$geoid)
)

# ---- Neighbour structure -----------------------------------

queen_nb <- poly2nb(ny_tracts, queen = TRUE)
queen_weights <- nb2listw(queen_nb, style = "W", zero.policy = TRUE)

summary(queen_nb)

# Long Island includes offshore tracts (Shelter Island, Fishers Island,
# Plum Island) that form disconnected graph components. zero.policy = TRUE
# tolerates this for Moran's I. It is NOT sufficient for a BYM2/ICAR model,
# which assumes a connected graph — resolve before fitting the spatial models.
n_components <- n.comp.nb(queen_nb)$nc
islands <- which(card(queen_nb) == 0)

neighbor_diagnostics <- tibble(
  metric = c("n_tracts", "n_connected_components", "n_tracts_with_zero_neighbors",
             "mean_neighbors", "min_neighbors", "max_neighbors"),
  value  = c(length(queen_nb), n_components, length(islands),
             mean(card(queen_nb)), min(card(queen_nb)), max(card(queen_nb)))
)

print(neighbor_diagnostics)
if (n_components > 1) {
  warning("Neighbour graph has ", n_components, " disconnected components. ",
          "This must be handled explicitly before fitting BYM2.")
}
write_csv(neighbor_diagnostics, path_table("neighbor_diagnostics.csv"))

# ---- Moran's I on model residuals --------------------------

moran_for <- function(model, outcome_label, pollutant_label) {
  r <- residuals(model)
  # betareg drops incomplete cases; if that ever happens the residual vector
  # will not align with the polygon order and the test would be meaningless.
  stopifnot(length(r) == nrow(ny_tracts))
  mt <- moran.test(r, listw = queen_weights, zero.policy = TRUE)
  tibble(outcome    = outcome_label,
         pollutant  = pollutant_label,
         morans_i   = unname(mt$estimate["Moran I statistic"]),
         expectation = unname(mt$estimate["Expectation"]),
         variance   = unname(mt$estimate["Variance"]),
         p_value    = mt$p.value)
}

moran_results <- bind_rows(
  moran_for(models$m2_cancer,          "Cancer",     "NO2"),
  moran_for(models$m2_cancer_pm25,     "Cancer",     "PM2.5"),
  moran_for(models$m2_depression_no2,  "Depression", "NO2"),
  moran_for(models$m2_depression_pm25, "Depression", "PM2.5"),
  moran_for(models$m2_fmd_no2,         "FMD",        "NO2"),
  moran_for(models$m2_fmd_pm25,        "FMD",        "PM2.5")
)

print(moran_results, n = Inf)
write_csv(moran_results, path_table("moran_results.csv"))

# ---- Minimum detectable effect -----------------------------
# Simplified OLS-frame approximation, not a beta-regression-specific
# power calculation. Reported with that caveat in the manuscript.

library(pwr)
mde <- pwr.f2.test(u = 1, v = nrow(analytic) - 2, sig.level = 0.05, power = 0.80)
print(mde)

write_csv(
  tibble(u = mde$u, v = mde$v, f2 = mde$f2,
         sig_level = mde$sig.level, power = mde$power),
  path_table("minimum_detectable_effect.csv")
)
