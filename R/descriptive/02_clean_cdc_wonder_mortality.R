# Descriptive layer — county-level cancer incidence and mortality, 1999-2022
# Original author: Youshi Cheng. Restructured for reproducibility.
source(here::here("R", "00_setup.R"))

library(janitor)
library(readr)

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

# -----------------------------
# 2. Load cleaned incidence file
#    This gives us the complete county-site-year-age grid
# -----------------------------

inc_clean <- read_csv(
  "data/clean/desc_incidence_clean.csv",
  col_types = cols(
    county_fips = col_character(),
    .default = col_guess()
  )
)

mortality_grid <- inc_clean %>%
  filter(year >= 1999, year <= 2022) %>%
  select(county_fips, county_name, site, year, age_group, pop) %>%
  distinct()

# Check the grid
mortality_grid %>%
  count(county_name, site, year) %>%
  count(n, name = "frequency")

# Expected: n = 19, frequency = 144


# -----------------------------
# 3. Function to clean one CDC WONDER file
# -----------------------------

read_cdc_site <- function(file_path, site_name, year_min, year_max) {
  
  read_csv(
    file_path,
    col_types = cols(.default = col_character()),
    show_col_types = FALSE
  ) %>%
    clean_names() %>%
    
    # Keep only actual data rows.
    # This removes Total rows and CDC footnotes.
    filter(
      !is.na(county),
      !is.na(year),
      !is.na(five_year_age_groups_code)
    ) %>%
    
    mutate(
      year = as.integer(year),
      
      county_name = case_when(
        str_detect(county, "Nassau") ~ "Nassau",
        str_detect(county, "Suffolk") ~ "Suffolk",
        TRUE ~ NA_character_
      ),
      
      county_fips = case_when(
        county_name == "Nassau" ~ "36059",
        county_name == "Suffolk" ~ "36103",
        TRUE ~ NA_character_
      ),
      
      age_code = str_trim(five_year_age_groups_code),
      
      # Collapse old-age CDC categories to 85+
      age_group = case_when(
        age_code %in% c("85-89", "90-94", "95-99", "100+") ~ "85+",
        age_code %in% age_levels ~ age_code,
        TRUE ~ NA_character_
      ),
      
      site = site_name,
      count = parse_number(deaths),
      
      # CDC sometimes marks crude rates as Unreliable.
      # We keep the deaths but flag this.
      cdc_unreliable = str_detect(coalesce(crude_rate, ""), "Unreliable")
    ) %>%
    
    filter(
      !is.na(county_name),
      !is.na(age_group),
      year >= year_min,
      year <= year_max
    ) %>%
    
    group_by(county_fips, county_name, site, year, age_group) %>%
    summarise(
      count = sum(count, na.rm = TRUE),
      cdc_unreliable = any(cdc_unreliable, na.rm = TRUE),
      .groups = "drop"
    )
}


# -----------------------------
# 4. Read and stitch all mortality files
# -----------------------------

mort_observed <- bind_rows(
  
  # All cancer
  read_cdc_site(
    "Descriptive_data_raw/CDC_all_cancer_mortality_1999_2020.csv",
    site_name = "all_sites",
    year_min = 1999,
    year_max = 2020
  ),
  read_cdc_site(
    "Descriptive_data_raw/CDC_all_cancer_mortality_2018_2024.csv",
    site_name = "all_sites",
    year_min = 2021,
    year_max = 2022
  ),
  
  # Bladder cancer
  read_cdc_site(
    "Descriptive_data_raw/CDC_bladder_cancer_mortality_1999_2020.csv",
    site_name = "bladder",
    year_min = 1999,
    year_max = 2020
  ),
  read_cdc_site(
    "Descriptive_data_raw/CDC_bladder_cancer_mortality_2018_2024.csv",
    site_name = "bladder",
    year_min = 2021,
    year_max = 2022
  ),
  
  # Lung cancer
  read_cdc_site(
    "Descriptive_data_raw/CDC_lung_cancer_mortality_1999_2020.csv",
    site_name = "lung",
    year_min = 1999,
    year_max = 2020
  ),
  read_cdc_site(
    "Descriptive_data_raw/CDC_lung_cancer_mortality_2018_2024.csv",
    site_name = "lung",
    year_min = 2021,
    year_max = 2022
  )
)


# -----------------------------
# 5. Join to complete age grid
# -----------------------------

mort_clean <- mortality_grid %>%
  left_join(
    mort_observed,
    by = c("county_fips", "county_name", "site", "year", "age_group")
  ) %>%
  mutate(
    measure = "mortality",
    source = "CDC_WONDER",
    
    # If CDC WONDER did not show the row, it was zero or suppressed/hidden.
    # Store original count as NA, but use 0 for rate computation.
    suppressed = is.na(count),
    count_for_rate = if_else(suppressed, 0, count),
    
    cdc_unreliable = replace_na(cdc_unreliable, FALSE),
    
    crude_rate = (count_for_rate / pop) * 100000,
    
    age_group = factor(age_group, levels = age_levels)
  ) %>%
  arrange(county_name, site, year, age_group) %>%
  select(
    measure,
    source,
    county_fips,
    county_name,
    site,
    year,
    age_group,
    count,
    count_for_rate,
    pop,
    crude_rate,
    suppressed,
    cdc_unreliable
  )


# -----------------------------
# 6. QA checks
# -----------------------------

glimpse(mort_clean)

mort_clean %>% count(county_name)

mort_clean %>% count(site)

mort_clean %>%
  count(year) %>%
  arrange(year)

mort_clean %>% count(age_group)

mort_clean %>%
  summarise(
    rows = n(),
    min_year = min(year),
    max_year = max(year),
    suppressed_or_hidden_cells = sum(suppressed)
  )

# Check duplicates
mort_clean %>%
  count(county_fips, county_name, site, year, age_group) %>%
  filter(n > 1)

# Check every county-site-year has 19 age groups
mort_clean %>%
  count(county_name, site, year) %>%
  count(n, name = "frequency")

# Check suppression/hidden by site
mort_clean %>%
  group_by(site) %>%
  summarise(
    observed_cells = sum(!suppressed),
    suppressed_or_hidden_cells = sum(suppressed),
    .groups = "drop"
  )


# -----------------------------
# 7. Save cleaned mortality file
# -----------------------------

write_csv(mort_clean, "Descriptive_data_clean/desc_mortality_clean.csv")