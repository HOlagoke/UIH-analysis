# Descriptive layer — county-level cancer incidence and mortality, 1999-2022
# Original author: Youshi Cheng. Restructured for reproducibility.
source(here::here("R", "00_setup.R"))

library(tidyverse)
library(janitor)
library(epitools)

inc_raw <- read_csv("data/raw/nyspaced/uih_nypsaced_incid_freq.csv") %>%
  clean_names()

glimpse(inc_raw)
names(inc_raw)

inc_raw %>% count(site_3_group_lung_bladder_all)

inc_raw %>% count(li_counties_nassau_and_suffolk)

inc_raw %>% count(age_recode_19_groups_85)

inc_raw %>% count(year_of_diagnosis) %>%
  arrange(year_of_diagnosis)
  
inc_clean <- inc_raw %>%
  rename(
    site_raw = site_3_group_lung_bladder_all,
    county_name = li_counties_nassau_and_suffolk,
    age_group_raw = age_recode_19_groups_85,
    year_raw = year_of_diagnosis,
    pop = population
  ) %>%
  mutate(
    year = suppressWarnings(as.integer(year_raw))
  ) %>%
  filter(
    !is.na(year),
    year >= 1999,
    year <= 2022
  ) %>%
  mutate(
    county_name = str_to_title(county_name),
    
    county_fips = case_when(
      county_name == "Nassau" ~ "36059",
      county_name == "Suffolk" ~ "36103",
      TRUE ~ NA_character_
    ),
    
    site = case_when(
      site_raw == "All Sites" ~ "all_sites",
      site_raw == "Lung and Bronchus" ~ "lung",
      site_raw == "Urinary Bladder" ~ "bladder",
      TRUE ~ NA_character_
    ),
    
    age_group = case_when(
      age_group_raw == "00 years" ~ "<1",
      age_group_raw == "01-04 years" ~ "1-4",
      age_group_raw == "05-09 years" ~ "5-9",
      age_group_raw == "10-14 years" ~ "10-14",
      age_group_raw == "15-19 years" ~ "15-19",
      age_group_raw == "20-24 years" ~ "20-24",
      age_group_raw == "25-29 years" ~ "25-29",
      age_group_raw == "30-34 years" ~ "30-34",
      age_group_raw == "35-39 years" ~ "35-39",
      age_group_raw == "40-44 years" ~ "40-44",
      age_group_raw == "45-49 years" ~ "45-49",
      age_group_raw == "50-54 years" ~ "50-54",
      age_group_raw == "55-59 years" ~ "55-59",
      age_group_raw == "60-64 years" ~ "60-64",
      age_group_raw == "65-69 years" ~ "65-69",
      age_group_raw == "70-74 years" ~ "70-74",
      age_group_raw == "75-79 years" ~ "75-79",
      age_group_raw == "80-84 years" ~ "80-84",
      age_group_raw == "85+ years" ~ "85+",
      TRUE ~ NA_character_
    ),
    
    measure = "incidence",
    source = "NYSPACED_SEERStat",
    suppressed = is.na(count),
    count_for_rate = if_else(suppressed, 0L, count)
  ) %>%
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
    suppressed
  )


glimpse(inc_clean)

inc_clean %>% count(county_name)

inc_clean %>% count(site)

inc_clean %>% count(year) %>%
  arrange(year)

inc_clean %>% count(age_group)

inc_clean %>% summarise(
  rows = n(),
  min_year = min(year),
  max_year = max(year),
  suppressed_cells = sum(suppressed)
)

inc_clean %>%
  count(county_fips, county_name, site, year, age_group) %>%
  filter(n > 1)

inc_clean %>%
  count(county_name, site, year) %>%
  count(n)

# Restricted NYSPACED-derived data: local use only.
# Do not commit or redistribute this file.
dir.create("data/clean", recursive = TRUE, showWarnings = FALSE)

write_csv(inc_clean, "data/clean/desc_incidence_clean.csv")