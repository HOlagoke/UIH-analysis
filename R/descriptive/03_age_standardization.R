# Descriptive layer — county-level cancer incidence and mortality, 1999-2022
# Original author: Youshi Cheng. Restructured for reproducibility.
source(here::here("R", "00_setup.R"))

library(epitools)

# -----------------------------
# 1. Define standard age groups
# -----------------------------

age_levels <- c(
  "<1", "1-4", "5-9", "10-14", "15-19",
  "20-24", "25-29", "30-34", "35-39",
  "40-44", "45-49", "50-54", "55-59",
  "60-64", "65-69", "70-74", "75-79",
  "80-84", "85+"
)

# 2000 US Standard Population, 19 age groups
std_pop <- tibble(
  age_group = age_levels,
  std_pop = c(
    13818, 55317, 72533, 73032, 72169,
    66478, 64529, 71044, 80762,
    81851, 72118, 62716, 48454,
    38793, 34264, 31773, 26999,
    17842, 15508
  )
)

# -----------------------------
# 2. Load cleaned files
# -----------------------------

inc_clean <- read_csv(
  "data/clean/desc_incidence_clean.csv",
  col_types = cols(
    county_fips = col_character(),
    .default = col_guess()
  )
)

mort_clean <- read_csv(
  "Descriptive_data_clean/desc_mortality_clean.csv",
  col_types = cols(
    county_fips = col_character(),
    .default = col_guess()
  )
)

# Mortality has cdc_unreliable; incidence does not.
# Add this column to incidence so the two files can bind together.
inc_clean <- inc_clean %>%
  mutate(cdc_unreliable = FALSE)

desc_clean <- bind_rows(inc_clean, mort_clean) %>%
  mutate(
    age_group = factor(age_group, levels = age_levels)
  )

# -----------------------------
# 3. Function for direct age standardization
# -----------------------------

calc_age_adjusted <- function(df) {
  
  df2 <- df %>%
    arrange(age_group) %>%
    left_join(std_pop, by = "age_group")
  
  # Safety check
  if (nrow(df2) != 19) {
    stop("This group does not have 19 age groups.")
  }
  
  aa <- epitools::ageadjust.direct(
    count = df2$count_for_rate,
    pop = df2$pop,
    stdpop = df2$std_pop
  )
  
  tibble(
    crude_rate = aa[["crude.rate"]] * 100000,
    age_adjusted_rate = aa[["adj.rate"]] * 100000,
    lower_ci = aa[["lci"]] * 100000,
    upper_ci = aa[["uci"]] * 100000,
    total_count = sum(df2$count_for_rate, na.rm = TRUE),
    total_pop = sum(df2$pop, na.rm = TRUE),
    suppressed_cells = sum(df2$suppressed, na.rm = TRUE)
  )
}

# -----------------------------
# 4. Annual age-adjusted rates
#    For all-sites and lung only
# -----------------------------

annual_rates <- desc_clean %>%
  filter(site %in% c("all_sites", "lung")) %>%
  group_by(measure, county_fips, county_name, site, year) %>%
  group_modify(~ calc_age_adjusted(.x)) %>%
  ungroup() %>%
  arrange(measure, county_name, site, year)

glimpse(annual_rates)

annual_rates %>%
  count(measure, site)

annual_rates %>%
  summarise(
    rows = n(),
    min_year = min(year),
    max_year = max(year),
    min_rate = min(age_adjusted_rate, na.rm = TRUE),
    max_rate = max(age_adjusted_rate, na.rm = TRUE)
  )

annual_rates %>%
  filter(is.na(age_adjusted_rate))

write_csv(annual_rates, "Descriptive_data_clean/desc_annual_age_adjusted_rates_lung_all_sites.csv")

# -----------------------------
# 5. Bladder special handling
#    3-year pooled, 65+ only
# -----------------------------

older_ages <- c("65-69", "70-74", "75-79", "80-84", "85+")

bladder_3yr_65plus <- desc_clean %>%
  filter(
    site == "bladder",
    age_group %in% older_ages
  ) %>%
  mutate(
    block_start = 1999 + 3 * ((year - 1999) %/% 3),
    block_end = block_start + 2,
    period = paste0(block_start, "-", block_end),
    year_midpoint = block_start + 1
  ) %>%
  group_by(
    measure,
    county_fips,
    county_name,
    site,
    period,
    year_midpoint
  ) %>%
  summarise(
    count = sum(count_for_rate, na.rm = TRUE),
    pop = sum(pop, na.rm = TRUE),
    suppressed_cells = sum(suppressed, na.rm = TRUE),
    crude_rate_65plus = (count / pop) * 100000,
    .groups = "drop"
  ) %>%
  arrange(measure, county_name, period)

glimpse(bladder_3yr_65plus)

bladder_3yr_65plus %>%
  count(measure, county_name)

bladder_3yr_65plus %>%
  select(measure, county_name, period, count, suppressed_cells) %>%
  print(n = 40, width = Inf)

write_csv(bladder_3yr_65plus, "Descriptive_data_clean/desc_bladder_3yr_65plus_rates.csv")