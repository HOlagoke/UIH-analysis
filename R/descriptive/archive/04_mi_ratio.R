# Descriptive layer — county-level cancer incidence and mortality, 1999-2022
# Original author: Youshi Cheng. Restructured for reproducibility.
source(here::here("R", "00_setup.R"))

library(epitools)

# -----------------------------
# 0. Load inputs written by 03_age_standardization.R
#
# NOTE: the original script relied on annual_rates and bladder_3yr_65plus
# already being in the environment from script 03. These reads make it
# runnable standalone. Do not remove them.
# -----------------------------

annual_rates <- read_csv(
  "data/clean/desc_annual_age_adjusted_rates_lung_all_sites.csv",
  col_types = cols(county_fips = col_character(), .default = col_guess())
)

bladder_3yr_65plus <- read_csv(
  "data/clean/desc_bladder_3yr_65plus_rates.csv",
  col_types = cols(county_fips = col_character(), .default = col_guess())
)

# -----------------------------
# 6. M:I ratio for all-sites and lung
# -----------------------------

mi_annual <- annual_rates %>%
  select(
    measure,
    county_fips,
    county_name,
    site,
    year,
    age_adjusted_rate,
    lower_ci,
    upper_ci,
    total_count,
    total_pop,
    suppressed_cells
  ) %>%
  pivot_wider(
    names_from = measure,
    values_from = c(
      age_adjusted_rate,
      lower_ci,
      upper_ci,
      total_count,
      total_pop,
      suppressed_cells
    )
  ) %>%
  mutate(
    mi_ratio = age_adjusted_rate_mortality / age_adjusted_rate_incidence
  ) %>%
  arrange(county_name, site, year)

glimpse(mi_annual)

mi_annual %>%
  select(county_name, site, year, age_adjusted_rate_incidence, age_adjusted_rate_mortality, mi_ratio) %>%
  print(n = 20)

mi_annual %>%
  group_by(county_name, site) %>%
  summarise(
    min_mi = min(mi_ratio, na.rm = TRUE),
    max_mi = max(mi_ratio, na.rm = TRUE),
    mean_mi = mean(mi_ratio, na.rm = TRUE),
    .groups = "drop"
  )
write_csv(mi_annual, "data/clean/desc_mi_ratio_annual_lung_all_sites.csv")

# -----------------------------
# 7. M:I ratio for bladder, 3-year 65+
# -----------------------------

mi_bladder_3yr <- bladder_3yr_65plus %>%
  select(
    measure,
    county_fips,
    county_name,
    site,
    period,
    year_midpoint,
    count,
    pop,
    crude_rate_65plus,
    suppressed_cells
  ) %>%
  pivot_wider(
    names_from = measure,
    values_from = c(
      count,
      pop,
      crude_rate_65plus,
      suppressed_cells
    )
  ) %>%
  mutate(
    mi_ratio = crude_rate_65plus_mortality / crude_rate_65plus_incidence
  ) %>%
  arrange(county_name, period)

glimpse(mi_bladder_3yr)

mi_bladder_3yr %>%
  select(
    county_name,
    period,
    crude_rate_65plus_incidence,
    crude_rate_65plus_mortality,
    mi_ratio,
    suppressed_cells_mortality
  ) %>%
  print(n = 20)

mi_bladder_3yr %>%
  group_by(county_name) %>%
  summarise(
    min_mi = min(mi_ratio, na.rm = TRUE),
    max_mi = max(mi_ratio, na.rm = TRUE),
    mean_mi = mean(mi_ratio, na.rm = TRUE),
    .groups = "drop"
  )
write_csv(mi_bladder_3yr, "data/clean/desc_mi_ratio_bladder_3yr_65plus.csv")