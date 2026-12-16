# ============================================================
# 03_clean_caces.R — CACES empirical model pollutant estimates
# Input:  data/raw/caces_aap_2015_2019.csv  (manual download)
# Output: data/clean/analytic_caces_clean.csv
#         output/tables/caces_year_coverage.csv
#         output/tables/caces_imputation_model.csv
#
# Collapses the annual series to a single 2015-2019 mean per tract
# per pollutant, representing chronic exposure.
#
# Year coverage: CACES has no estimates after 2015 for 84 analytic tracts
# (all in Suffolk County; absent from the tract- and block-group-level
# 2016-2019 products as well). For PM2.5 and NO2, the 2015-2019 mean of
# these 2015-only tracts is imputed from a linear regression of the 5-year
# mean on the 2015 value, fitted separately per pollutant on the Nassau and
# Suffolk tracts with all 5 years. exposure_imputed flags these tracts. O3 is
# not used in the analysis and is left as the mean of the available years.
# ============================================================

source(here::here("R", "00_setup.R"))

caces_raw_path <- path_raw("caces_aap_2015_2019.csv")

if (!file.exists(caces_raw_path)) {
  stop("CACES raw file not found at ", caces_raw_path,
       "\nDownload from https://www.caces.us/data and place it there.")
}

caces <- read_csv(caces_raw_path, col_types = cols(.default = col_guess()))
message("CACES raw dimensions: ", nrow(caces), " rows x ", ncol(caces), " cols")

YEARS <- 2015:2019

caces_li <- caces |>
  mutate(geoid = str_pad(as.character(fips), 11, pad = "0"),
         county_fips = str_sub(geoid, 1, 5)) |>
  filter(county_fips %in% COUNTY_FIPS) |>
  mutate(county_name = case_when(county_fips == "36059" ~ "Nassau",
                                 county_fips == "36103" ~ "Suffolk"))

stopifnot(all(caces_li$year %in% YEARS),
          !anyDuplicated(caces_li[c("geoid", "pollutant", "year")]))

# ---- Year coverage -----------------------------------------
year_coverage <- caces_li |>
  group_by(geoid, county_name, pollutant) |>
  summarise(n_years = n_distinct(year),
            years   = paste(sort(unique(year)), collapse = ","),
            .groups = "drop")

incomplete <- year_coverage |> filter(n_years < length(YEARS))
message(n_distinct(incomplete$geoid), " tract(s) with fewer than ",
        length(YEARS), " years of CACES estimates:")
print(incomplete |> count(county_name, pollutant, years, name = "tracts"))
write_csv(incomplete, path_table("caces_year_coverage.csv"))

# The only incomplete pattern handled is 2015 only
stopifnot(all(incomplete$years == "2015"))
only_2015 <- unique(incomplete$geoid)

# ---- Means, and imputation for the 2015-only tracts ----------
caces_means <- caces_li |>
  group_by(geoid, county_fips, county_name, pollutant) |>
  summarise(mean_5yr = mean(pred_wght),
            y2015    = pred_wght[year == 2015],
            .groups  = "drop")

IMPUTED_POLLUTANTS <- c("pm25", "no2")

imputation_fits <- map(set_names(IMPUTED_POLLUTANTS), function(p) {
  lm(mean_5yr ~ y2015,
     data = caces_means |> filter(pollutant == p, !geoid %in% only_2015))
})

imputation_model <- imap(imputation_fits, function(fit, p) {
  tibble(pollutant   = p,
         n_tracts    = nobs(fit),
         intercept   = coef(fit)[["(Intercept)"]],
         slope       = coef(fit)[["y2015"]],
         r_squared   = summary(fit)$r.squared,
         residual_sd = summary(fit)$sigma)
}) |>
  list_rbind()

print(imputation_model)
write_csv(imputation_model, path_table("caces_imputation_model.csv"))

caces_avg <- caces_means |>
  mutate(imputed = geoid %in% only_2015 & pollutant %in% IMPUTED_POLLUTANTS,
         avg_pred_weight = mean_5yr)
for (p in IMPUTED_POLLUTANTS) {
  idx <- caces_avg$imputed & caces_avg$pollutant == p
  caces_avg$avg_pred_weight[idx] <- predict(imputation_fits[[p]],
                                            newdata = caces_avg[idx, ])
}

caces_wide <- caces_avg |>
  group_by(geoid) |>
  mutate(exposure_imputed = any(imputed)) |>
  ungroup() |>
  select(geoid, county_fips, county_name, exposure_imputed, pollutant, avg_pred_weight) |>
  pivot_wider(names_from = pollutant, values_from = avg_pred_weight)

# ---- Checks ------------------------------------------------

stopifnot(
  all(nchar(caces_wide$geoid) == 11),
  all(c("no2", "pm25", "o3") %in% names(caces_wide)),
  sum(caces_wide$exposure_imputed) == length(only_2015)
)
message("CACES tracts retained: ", nrow(caces_wide))  # expect 601
message("Tracts with imputed PM2.5 and NO2 2015-2019 means: ", sum(caces_wide$exposure_imputed))

write_csv(caces_wide, path_clean("analytic_caces_clean.csv"))
