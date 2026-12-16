# data/external — supplementary tract data for the long-term exposure and added-covariate analyses

Cleaned files for Nassau (36059) and Suffolk (36103) counties, built by `R/external/build_external_data.R` on 2026-11-24. Raw downloads stay in `data/raw/` (git-ignored). All tract IDs are 11-digit 2010-vintage GEOIDs, the same vintage as the analysis (`TRACT_VINTAGE = 2010`). Three of these files are used by `R/06l_sens_b5_b8.R` (sensitivity analyses B5 and B8): `caces_longterm_means.csv` (B5), `acs_housing_age_tracts.csv` and `road_proximity_tracts.csv` (B8). The others (`caces_longterm_tracts.csv`, `census2010_urban_tracts.csv`, `W_queen.csv`) are not used by the analysis scripts.

| File | Source | Retrieved | Years | Rows | Variables |
|---|---|---|---|---|---|
| `caces_longterm_tracts.csv` | CACES land-use regression (Kim et al. 2020), tract predictions; manual download from caces.us placed in `data/raw/caces_longterm/caces_PM25_NO2_19902010.csv` | 2026-11-24 | 1999–2010 (annual) | 14,424 (601 tracts × 12 years × 2 pollutants) | `GEOID`, `year`, `pollutant` (`no2` ppb, `pm25` µg/m³), `value` (CACES `pred_wght`) |
| `caces_longterm_means.csv` | Derived from the file above | 2026-11-24 | 1999–2010 mean | 1,202 (601 × 2) | `GEOID`, `pollutant`, `mean_1999_2010`, `n_years` (12 for every tract) |
| `acs_housing_age_tracts.csv` | ACS 5-year tables B25034 (year structure built) and B25035 (median year built), via `tidycensus` | 2026-11-24 | 2015–2019 | 607 | `GEOID`, `housing_units`, `pct_built_pre1960`, `pct_built_pre1980`, `median_year_built`, `median_year_built_moe`, `median_year_built_topcoded` |
| `census2010_urban_tracts.csv` | 2010 Decennial Census, Summary File 1 table P2 (urban and rural), via `tidycensus` | 2026-11-24 | 2010 | 607 | `GEOID`, `total_pop`, `urban_pop` (inside urbanized areas + urban clusters), `urbanized_pop`, `cluster_pop`, `rural_pop`, `pct_urban` (urban ÷ total × 100) |
| `road_proximity_tracts.csv` | TIGER/Line 2019 New York primary and secondary roads (`tigris::primary_secondary_roads`); 2010 cartographic-boundary tracts as in `06b` | 2026-11-24 | roads 2019; tracts 2010 | 598 | `GEOID`, `dist_primary_m`, `dist_primary_secondary_m`, `road_km`, `area_km2`, `road_density_km_per_km2` |
| `W_queen.csv` | Queen-contiguity matrix `W` from `R/06b_models_spatial.R` Part 1 (2010 cartographic-boundary tracts) | 2026-11-24 | — | 598 × 598 | `GEOID` column, then one 0/1 column per GEOID, in the same order as the rows |

## Notes

- **CACES:** the file name says 1990–2010, but it contains 1999–2010 only. It covers 601 tracts, all in the 2010 tract list for the two counties (601 of 603) against 522 of 665 in the 2020 list. All 598 analytic tracts match. The 3 extra tracts (36059980100, 36059981100, 36059982100) are special-use tracts excluded from the analysis.
- **Housing age:**
  - The percentages use B25034 (built 1950–59, 1940–49 and 1939 or earlier for pre-1960; also 1970–79 and 1960–69 for pre-1980) divided by total housing units. They are NA for the 7 tracts with no housing units, none of which is analytic.
  - The Census API returns `median_year_built = 0` when the median is "1939 or earlier". In all 17 such tracts at least 50% of units were built in 1939 or earlier; they are recoded to 1939 with `median_year_built_topcoded = TRUE`.
  - The API reports no median for 12 tracts, 10 of them analytic, whose medians fall in the 1950s; these stay NA.
  - The file also has the 9 tracts excluded from the analysis (special-use and water tracts).
- **Urban population (2010):**
  - `pct_urban` uses the Census Bureau's 2010 urban definition (urbanized areas plus urban clusters).
  - It is NA for the 6 tracts with no population, none of which is analytic.
  - It has little variation in this area: 548 of the 598 analytic tracts are 100% urban. Of the 50 below 100%, 47 are in Suffolk; 7 are below 50% and 4 are fully rural.
- **Roads:**
  - Computed in EPSG:32118 (NAD83 / New York Long Island, metres).
  - "Primary" is MTFCC S1100; "primary/secondary" is S1100 plus S1200.
  - Distances are from each tract's geometric centroid to the nearest road anywhere in New York State, so tracts near Queens can be nearest to a road in New York City.
  - Road density is primary/secondary road length inside the tract divided by tract area. The cartographic-boundary polygons are generalized and clipped to the shoreline, so areas are approximate. 157 tracts contain no primary or secondary road (density 0).
- **EJScreen 2020** was unavailable: the EPA server (`https://gaftp.epa.gov/EJScreen/2020/`) returns HTTP 404 as of 2026-11-24. Housing age (ACS B25034/B25035) and road proximity (TIGER 2019) are provided instead, in place of EJScreen's pre-1960 housing and traffic proximity indicators.
