# ============================================================
# 06g_places_smoothing.R — PLACES model-smoothing check (SAP §13.10)
# How much of each PLACES outcome is explained by the demographic
# predictors used in the PLACES small-area model, and how much spatial
# autocorrelation is left after regressing them out.
#
# Outputs: data/clean/places_predictors.csv
#          output/tables/places_smoothing.csv
# Requires a Census API key in .Renviron as CENSUS_API_KEY.
# ============================================================

# Source 06b up to (not including) fit_primary(): Part 1 (dat, nb, W) plus
# COVARS_SPATIAL, OUTCOMES, POLLUTANTS and make_priors(). No models are fit.
lines_06b <- readLines("R/06b_models_spatial.R")
stop_at   <- grep("^fit_primary <- function", lines_06b) - 1
stopifnot(length(stop_at) == 1)
eval(parse(text = lines_06b[seq_len(stop_at)]), envir = globalenv())

library(tidycensus)

if (Sys.getenv("CENSUS_API_KEY") == "") {
  stop("CENSUS_API_KEY not found. Add it to .Renviron (see .Renviron.example), ",
       "then restart R or run readRenviron('~/.Renviron').")
}

# ---- ACS 2015-2019 pull ----
# Tidy (long) output, keeping only the estimate column, so no margin-of-error
# columns can be picked up by a column pattern.
pad <- function(table, n) sprintf("%s_%03d", table, n)

# B01001 adult age bands; female cells are the male cells + 24
AGE_BANDS <- list(age_18_24   = 7:10,
                  age_25_34   = 11:12,
                  age_35_44   = 13:14,
                  age_45_54   = 15:16,
                  age_55_64   = 17:19,
                  age_65_74   = 20:22,
                  age_75_plus = 23:25)
MALE_ADULT   <- 7:25
FEMALE_ADULT <- MALE_ADULT + 24

acs_vars <- c(pad("B01001", c(MALE_ADULT, FEMALE_ADULT)),
              pad("B03002", c(1, 3:9, 12)),
              pad("B15003", 1:25))

acs_est <- get_acs(geography = "tract", variables = acs_vars,
                   year = ACS_YEAR, state = "NY", county = COUNTY_CODES,
                   survey = "acs5", output = "tidy") |>
  select(geoid = GEOID, variable, estimate) |>
  pivot_wider(names_from = variable, values_from = estimate)

stopifnot(all(acs_vars %in% names(acs_est)))

s <- function(table, n) rowSums(acs_est[pad(table, n)])

adults <- s("B01001", c(MALE_ADULT, FEMALE_ADULT))
race_n <- s("B03002", 1)
edu_n  <- s("B15003", 1)

places_predictors <- tibble(geoid = acs_est$geoid) |>
  # Adult (18+) age shares, both sexes combined
  bind_cols(map(AGE_BANDS, \(n) s("B01001", c(n, n + 24)) / adults * 100) |>
              as_tibble()) |>
  mutate(
    pct_female         = s("B01001", FEMALE_ADULT) / adults * 100,
    # Race/ethnicity shares of the total population
    race_nh_white      = s("B03002", 3)            / race_n * 100,
    race_nh_black      = s("B03002", 4)            / race_n * 100,
    race_nh_asian      = s("B03002", 6)            / race_n * 100,
    race_nh_other      = s("B03002", c(5, 7:9))    / race_n * 100,
    race_hispanic      = s("B03002", 12)           / race_n * 100,
    # Educational attainment shares of adults 25+
    edu_less_hs        = s("B15003", 2:16)         / edu_n * 100,
    edu_hs_ged         = s("B15003", 17:18)        / edu_n * 100,
    edu_some_college   = s("B15003", 19:21)        / edu_n * 100,
    edu_bachelors_plus = s("B15003", 22:25)        / edu_n * 100
  ) |>
  filter(geoid %in% dat$geoid) |>
  arrange(match(geoid, dat$geoid))

AGE_VARS  <- names(AGE_BANDS)
RACE_VARS <- c("race_nh_white", "race_nh_black", "race_nh_asian",
               "race_nh_other", "race_hispanic")
EDU_VARS  <- c("edu_less_hs", "edu_hs_ged", "edu_some_college", "edu_bachelors_plus")
SHARE_VARS <- c(AGE_VARS, "pct_female", RACE_VARS, EDU_VARS)

shares <- as.matrix(places_predictors[SHARE_VARS])
stopifnot(
  !anyNA(shares),
  all(shares >= 0 & shares <= 100),
  # Each set of categories is exhaustive
  all(abs(rowSums(shares[, AGE_VARS])  - 100) < 1e-8),
  all(abs(rowSums(shares[, RACE_VARS]) - 100) < 1e-8),
  all(abs(rowSums(shares[, EDU_VARS])  - 100) < 1e-8)
)

write_csv(places_predictors, path_clean("places_predictors.csv"))

# ---- Join ----
dat_places <- dat |> left_join(places_predictors, by = "geoid")

stopifnot(
  nrow(dat_places) == N_ANALYTIC,
  identical(dat_places$geoid, rownames(W)),
  !anyNA(dat_places[c(SHARE_VARS, unname(OUTCOMES), "county_name")])
)

# ---- Regressions and Moran's I ----
# References: age 18-24, non-Hispanic White, bachelor's or higher.
PLACES_RHS <- c(setdiff(AGE_VARS, "age_18_24"), "pct_female",
                setdiff(RACE_VARS, "race_nh_white"),
                setdiff(EDU_VARS, "edu_bachelors_plus"),
                "county_name")

lw <- nb2listw(nb, style = "W")

moran <- function(x) {
  mt <- moran.test(x, lw)
  c(i = unname(mt$estimate["Moran I statistic"]), p = mt$p.value)
}

places_smoothing <- imap(OUTCOMES, function(var, outcome) {
  f   <- as.formula(paste(var, "~", paste(PLACES_RHS, collapse = " + ")))
  fit <- lm(f, data = dat_places)
  fs  <- summary(fit)

  raw <- moran(dat_places[[var]])
  res <- moran(residuals(fit))

  tibble(outcome        = outcome,
         r2             = fs$r.squared,
         adj_r2         = fs$adj.r.squared,
         moran_i_raw    = raw[["i"]],
         p_raw          = raw[["p"]],
         moran_i_resid  = res[["i"]],
         p_resid        = res[["p"]])
}) |>
  list_rbind()

write_csv(places_smoothing, path_table("places_smoothing.csv"))
print(places_smoothing, width = Inf)
