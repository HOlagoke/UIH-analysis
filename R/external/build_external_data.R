# ============================================================
# build_external_data.R — Supplementary tract data for the long-term exposure and
# added-covariate sensitivity analyses (06l)
#
# Builds the cleaned two-county files in data/external/ (see its README.md).
# Raw downloads go to data/raw/ (git-ignored). Does not change any analysis
# script or analysis input. Run from the project root.
#
# Inputs
#   - Long-term CACES LUR (manual download, 1999-2010, NO2 and PM2.5) at
#     data/raw/caces_longterm/caces_PM25_NO2_19902010.csv, or the path in the
#     environment variable UIH_CACES_LONGTERM
#   - ACS 2015-2019 5-year B25034 and B25035 via tidycensus (needs CENSUS_API_KEY)
#   - 2010 Decennial Census SF1 table P2 (urban and rural population) via tidycensus
#   - TIGER/Line 2019 New York primary and secondary roads, and the 2010
#     cartographic-boundary tracts used in 06b, via tigris
#   - The queen-contiguity matrix W from 06b Part 1
# ============================================================

source("R/00_setup.R")

library(sf)
library(spdep)
library(tigris)
library(tidycensus)
options(tigris_use_cache = TRUE)

COUNTY_FIPS <- c("36059", "36103")   # Nassau, Suffolk
CRS_LI      <- 32118                 # NAD83 / New York Long Island (metres)

dir.create(here("data", "external"), showWarnings = FALSE, recursive = TRUE)
dir.create(path_raw("tiger"),        showWarnings = FALSE, recursive = TRUE)
path_ext <- function(...) here("data", "external", ...)

analytic_geoids <- read_csv(path_clean("analytic_final.csv"),
                            col_types = cols(geoid = col_character(), .default = col_guess())) |>
  pull(geoid)
stopifnot(length(analytic_geoids) == N_ANALYTIC, all(nchar(analytic_geoids) == 11))

# ---- 1. Long-term CACES (1999-2010) -------------------------
caces_path <- Sys.getenv("UIH_CACES_LONGTERM",
                         path_raw("caces_longterm", "caces_PM25_NO2_19902010.csv"))
caces_raw <- read_csv(caces_path,
                      col_types = cols(fips = col_character(), pollutant = col_character(),
                                       year = col_integer(), pred_wght = col_double(),
                                       .default = col_skip()))
stopifnot(all(nchar(caces_raw$fips) == 11))

caces_tracts <- caces_raw |>
  filter(substr(fips, 1, 5) %in% COUNTY_FIPS) |>
  transmute(GEOID = fips, year, pollutant, value = pred_wght) |>
  arrange(GEOID, pollutant, year)
stopifnot(!anyDuplicated(caces_tracts[c("GEOID", "year", "pollutant")]))
write_csv(caces_tracts, path_ext("caces_longterm_tracts.csv"))

caces_means <- caces_tracts |>
  group_by(GEOID, pollutant) |>
  summarise(mean_1999_2010 = mean(value), n_years = n(), .groups = "drop")
write_csv(caces_means, path_ext("caces_longterm_means.csv"))

# ---- 2. Tract boundaries (2010 cartographic boundary, as in 06b) ----
tr_all <- tracts(state = "NY", county = COUNTY_CODES, year = TRACT_VINTAGE, cb = TRUE) |>
  mutate(GEOID = substr(GEO_ID, 10, 20))

# Vintage check: compare CACES tract IDs with the 2010 and 2020 tract lists
tr_2020_ids <- tracts(state = "NY", county = COUNTY_CODES, year = 2020, cb = TRUE)$GEOID
caces_ids   <- unique(caces_tracts$GEOID)
message(sprintf("CACES tracts: %d | in 2010 tracts: %d of %d | in 2020 tracts: %d of %d | analytic tracts matched: %d of %d",
                length(caces_ids),
                sum(caces_ids %in% tr_all$GEOID), nrow(tr_all),
                sum(caces_ids %in% tr_2020_ids), length(tr_2020_ids),
                sum(analytic_geoids %in% caces_ids), length(analytic_geoids)))

# ---- 3. ACS 2015-2019 housing age ---------------------------
if (Sys.getenv("CENSUS_API_KEY") == "") stop("CENSUS_API_KEY not found. Add it to .Renviron.")
acs_raw <- get_acs(geography = "tract", state = "NY", county = COUNTY_CODES,
                   table = "B25034", year = 2019, survey = "acs5") |>
  bind_rows(get_acs(geography = "tract", state = "NY", county = COUNTY_CODES,
                    table = "B25035", year = 2019, survey = "acs5"))
write_csv(acs_raw, path_raw("acs_2015_2019_B25034_B25035_raw.csv"))

# B25034 categories (2019 ACS): 001 total; 002 2014+; 003 2010-13; 004 2000-09;
# 005 1990-99; 006 1980-89; 007 1970-79; 008 1960-69; 009 1950-59; 010 1940-49;
# 011 1939 or earlier. B25035_001: median year structure built. The API returns 0
# when the median is "1939 or earlier" (every such tract has >= 50% of units built
# 1939 or earlier); these are recoded to 1939 and flagged. Medians the API does not
# report stay NA.
b25034_labels <- load_variables(2019, "acs5") |>
  filter(str_starts(name, "B25034_")) |>
  select(name, label)
stopifnot(str_detect(b25034_labels$label[b25034_labels$name == "B25034_009"], "1950 to 1959"),
          str_detect(b25034_labels$label[b25034_labels$name == "B25034_011"], "1939 or earlier"),
          str_detect(b25034_labels$label[b25034_labels$name == "B25034_007"], "1970 to 1979"))

housing <- acs_raw |>
  select(GEOID, variable, estimate, moe) |>
  pivot_wider(names_from = variable, values_from = c(estimate, moe)) |>
  transmute(GEOID,
            housing_units       = estimate_B25034_001,
            pct_built_pre1960   = 100 * (estimate_B25034_009 + estimate_B25034_010 +
                                         estimate_B25034_011) / estimate_B25034_001,
            pct_built_pre1980   = 100 * (estimate_B25034_007 + estimate_B25034_008 +
                                         estimate_B25034_009 + estimate_B25034_010 +
                                         estimate_B25034_011) / estimate_B25034_001,
            median_year_built_topcoded = estimate_B25035_001 %in% 0,
            median_year_built     = if_else(estimate_B25035_001 %in% 0, 1939, estimate_B25035_001),
            median_year_built_moe = moe_B25035_001) |>
  mutate(across(starts_with("pct_"), \(x) if_else(housing_units > 0, x, NA_real_))) |>
  relocate(median_year_built_topcoded, .after = median_year_built_moe) |>
  arrange(GEOID)
write_csv(housing, path_ext("acs_housing_age_tracts.csv"))

# ---- 3b. 2010 Decennial Census urban/rural population -------
# SF1 table P2: P002001 total; P002002 urban (= P002003 inside urbanized areas
# + P002004 inside urban clusters); P002005 rural; P002006 not defined.
p2_raw <- get_decennial(geography = "tract", state = "NY", county = COUNTY_CODES,
                        table = "P2", year = 2010, sumfile = "sf1")
write_csv(p2_raw, path_raw("census2010_P2_raw.csv"))

urban <- p2_raw |>
  filter(variable %in% sprintf("P002%03d", 1:6)) |>
  select(GEOID, variable, value) |>
  pivot_wider(names_from = variable, values_from = value) |>
  transmute(GEOID,
            total_pop     = P002001,
            urban_pop     = P002002,
            urbanized_pop = P002003,
            cluster_pop   = P002004,
            rural_pop     = P002005,
            pct_urban     = if_else(P002001 > 0, 100 * P002002 / P002001, NA_real_)) |>
  arrange(GEOID)
stopifnot(all(urban$urban_pop + urban$rural_pop == urban$total_pop),
          all(urban$urbanized_pop + urban$cluster_pop == urban$urban_pop))
write_csv(urban, path_ext("census2010_urban_tracts.csv"))

# ---- 4. Road proximity --------------------------------------
roads <- primary_secondary_roads(state = "NY", year = 2019)
st_write(roads, path_raw("tiger", "ny_prisecroads_2019.gpkg"), delete_dsn = TRUE, quiet = TRUE)
roads <- st_transform(roads, CRS_LI)
primary   <- st_union(filter(roads, MTFCC == "S1100"))
prim_sec  <- filter(roads, MTFCC %in% c("S1100", "S1200"))
prim_sec_u <- st_union(prim_sec)

tr_li <- tr_all |>
  filter(GEOID %in% analytic_geoids) |>
  arrange(GEOID) |>
  st_transform(CRS_LI)
stopifnot(nrow(tr_li) == N_ANALYTIC)
cent <- st_centroid(st_geometry(tr_li))

road_len <- st_intersection(select(tr_li, GEOID), prim_sec) |>
  mutate(len_km = as.numeric(st_length(geometry)) / 1000) |>
  st_drop_geometry() |>
  group_by(GEOID) |>
  summarise(road_km = sum(len_km), .groups = "drop")

road_prox <- tibble(GEOID = tr_li$GEOID,
                    area_km2 = as.numeric(st_area(tr_li)) / 1e6,
                    dist_primary_m          = as.numeric(st_distance(cent, primary)),
                    dist_primary_secondary_m = as.numeric(st_distance(cent, prim_sec_u))) |>
  left_join(road_len, by = "GEOID") |>
  mutate(road_km = coalesce(road_km, 0),
         road_density_km_per_km2 = road_km / area_km2) |>
  select(GEOID, dist_primary_m, dist_primary_secondary_m,
         road_km, area_km2, road_density_km_per_km2)
write_csv(road_prox, path_ext("road_proximity_tracts.csv"))

# ---- 5. Queen-contiguity matrix from 06b Part 1 -------------
lines_06b <- readLines("R/06b_models_spatial.R")
stop_at   <- grep("^# Part 2: primary BYM2", lines_06b) - 2
stopifnot(length(stop_at) == 1, !any(grepl("brm(", lines_06b[seq_len(stop_at)], fixed = TRUE)))
part1 <- new.env()
eval(parse(text = lines_06b[seq_len(stop_at)]), envir = part1)
W_out <- part1$W
colnames(W_out) <- rownames(W_out)
stopifnot(identical(rownames(W_out), part1$dat$geoid), isSymmetric(unname(W_out)))
write_csv(as_tibble(W_out, rownames = "GEOID"), path_ext("W_queen.csv"))

message("Done: data/external/ written.")
