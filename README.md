# Ambient air pollution, cancer, and mental health in Long Island census tracts

Code and data for "Ambient air pollution, cancer, and mental health in Long Island census tracts: how spatial modeling and model-based outcomes shape the associations".

**Authors:** Habib Olagoke, Youshi Cheng, Ifediora Martins Ezenwa, Yunyu Xiao, Amarachukwu Felix Ebubeogu

This is an ecological, cross-sectional study of 598 census tracts in Nassau and Suffolk Counties, New York. It has two parts:

- **Analytic layer (tracts).** Associations of 2015–2019 mean PM₂.₅ and NO₂ with the prevalence of cancer, depression and frequent mental distress, estimated with Bayesian beta regression and a BYM2 spatial term and compared with non-spatial models. The outcomes are CDC PLACES estimates, which are themselves model-based; several analyses examine what that means for the results.
- **Descriptive layer (counties).** Cancer incidence, mortality and mortality-to-incidence ratio trends, 1999–2022.

The data and results for the analytic layer are included. For the descriptive layer, the code and the county-level results are included (in `data/derived/`), but the raw data are not. **The descriptive layer cannot be rerun from this repository alone:** it needs NYSPACED cancer registry data, which you must obtain yourself (see [Data access](#data-access)).

## Contents

| Path | Contents |
|---|---|
| `R/` | Analytic-layer scripts; `R/descriptive/` has the descriptive layer |
| `run_all.R` | Runs the main analytic pipeline in order |
| `data/analytic/` | Cleaned tract-level data from PLACES, ACS and CACES |
| `data/external/` | Long-term CACES, housing age, urban population, road proximity and the queen-contiguity matrix ([details](data/external/README.md)) |
| `data/derived/` | Descriptive-layer county results: incidence and mortality rates, mortality-to-incidence ratios and trend estimates; CC BY 4.0 ([details](data/derived/README.md)) |
| `output/tables/` | Analytic-layer results |
| `docs/` | Analysis plans, amendment log and data conventions ([details](docs/README.md)) |

## Where each manuscript item comes from

`R/11_v2_tables_figures.R` formats every analytic-layer table and figure and writes it to `output/manuscript/`, which is not tracked. The table lists the script that produces the numbers and the file that holds them. Files are in `output/tables/` unless a path is given.

| Item | Script | Output file |
|---|---|---|
| Table 1. Tract exclusions | `04_merge_and_deprivation.R` | `table1_tract_flow.csv` |
| Table 2. Tract characteristics | `05_descriptives.R` | `table2_sample_characteristics.csv` |
| Table 3. Primary results | `06b_models_spatial.R`, `06d_results_primary.R` | `primary_results.csv` |
| Figure 1. Cancer incidence trends | `descriptive/07_integrate_bladder_mi.R` | `data/derived/desc_rates_ci.csv` |
| Figure 2. Cancer mortality trends | `descriptive/07_integrate_bladder_mi.R` | `data/derived/desc_rates_ci.csv`, except bladder cancer (not included, see [Data access](#data-access)) |
| Figure 3. Mortality-to-incidence ratios | `descriptive/07_integrate_bladder_mi.R` | `data/derived/desc_mi_ratio_updated.csv`, except bladder cancer (not included, see [Data access](#data-access)) |
| Trend estimates (APC, AAPC) | `descriptive/08_weighted_joinpoint.R`, `09_finalize_joinpoint.R` | `data/derived/desc_joinpoint.csv` |
| Figure 4. Spatial and non-spatial estimates | `11_v2_tables_figures.R` | Drawn from `primary_results.csv`; written to `output/manuscript/figure4_forest.*` |
| S1 Table. Sensitivity analyses | `06f`, `06h`, `06i`, `06l` | `sens_estimates.csv`, `exploratory_places_estimates.csv`, `sens_2019_estimates.csv`, `sens_b5_b8_estimates.csv` |
| S2 Table. Surveillance check | `06f_sensitivity.R` | `sens_estimates.csv` |
| S3 Table. Interactions with deprivation | `06e_interactions.R` | `interaction_results_spatial.csv` |
| S4 Table. Moran's I and model comparison | `06b`, `06c_cv_spatial.R` | `spatial_checks_primary.csv`, `spatial_checks_primary_final.csv` |
| S5 Table. Convergence | `06b`, `06e`, `06f`, `06h`, `06i`, `06l` | `*_convergence*.csv`, `*_diagnostics.csv` |
| S6 Table. Priors | `06b_models_spatial.R` | Set in the script |
| S7 Table. E-values and PLACES smoothing | `06f`, `06g_places_smoothing.R` | `evalues_primary.csv`, `places_smoothing.csv` |
| S8 Table. Tests of the causal diagrams | `05b_dags.R` | `dag_tests_mental_health.csv`, `dag_tests_cancer.csv` |
| S-R1, S-R2 Tables. Exposure spatial structure and spatial+ | `13a_spatial_plus.R` | `spatialplus_exposure_r2.csv`, `spatialplus_results.csv` |
| S-R3 Table. Null simulation | `13e_null_simulation.R` | `null_simulation.csv` |
| S-R4 Table. Six nearest neighbors | `13b_knn_bym2.R` | `knn6_sensitivity.csv`, `knn6_diagnostics.csv` |
| S-R5 Table. NO₂ and urbanicity | `13c_no2_urbanicity.R` | `no2_urbanicity.csv` |
| S-R6 Table. Simulated power | `13d_power_spatial.R` | `power_spatial_sim.csv` |
| S-R7 Table. BYM2 parameters | `12_bym2_parameters.R` | `bym2_parameters_primary.csv` |
| S1, S2 Figs. Causal diagrams | `05b_dags.R`, `11_v2_tables_figures.R` | Written to `output/manuscript/` |
| S3, S4 Figs. Bladder cancer rates | `descriptive/07_integrate_bladder_mi.R` | Incidence: `data/derived/desc_bladder_3yr_rates_ci.csv`. Mortality: not included, see [Data access](#data-access) |
| S1 File. Data dictionary | `11_v2_tables_figures.R` | Written to `output/manuscript/` |

Scripts `06_models_beta.R` to `10_latex_tables.R` (the numbers 06, 07, 08, 09 and 10 without a letter) belong to an earlier, non-spatial version of the analysis. Their results are not used in the manuscript and are not included, apart from two small diagnostics from `07`.

## Data access

Raw downloads go in `data/raw/`, which is not tracked. You need them only to rebuild the cleaned data or to run the scripts marked below.

| Source | How to get it | Where it goes |
|---|---|---|
| **CDC PLACES**, 2021 release, census tracts | Download the 2021 census-tract release (the version with one row per tract) from <https://www.cdc.gov/places> | `data/raw/PLACES__Census_Tract_2021.csv` |
| **CACES**, annual tract estimates of PM₂.₅, NO₂ and O₃ | Download from <https://www.caces.us/data>, 2010 tract boundaries: (1) 2015–2019; (2) 2019 only, PM₂.₅ and NO₂; (3) the long-term PM₂.₅ and NO₂ file, 1999–2010 | (1) `data/raw/caces_aap_2015_2019.csv`; (2) `data/raw/caces_2019/caces_PM25_NO2_2019.csv`; (3) `data/raw/caces_longterm/caces_PM25_NO2_19902010.csv` |
| **ACS** 2015–2019 5-year estimates, and the 2010 Census | Downloaded by the scripts through `tidycensus`. Get a [free Census API key](https://api.census.gov/data/key_signup.html), copy `.Renviron.example` to `.Renviron` and add the key | Automatic |
| **TIGER/Line** and cartographic boundaries | Downloaded by the scripts through `tigris`; needs an internet connection, no key | Automatic |
| **CDC WONDER** mortality, 1999–2022 | Query <https://wonder.cdc.gov/ucd-icd10.html> (1999–2020) and <https://wonder.cdc.gov/ucd-icd10-expanded.html> (2018–2024); settings below | `Descriptive_data_raw/` |
| **NYSPACED** cancer incidence, New York State Cancer Registry | Request access from the [registry](https://www.health.ny.gov/statistics/cancer/registry/nyspaced/faq.htm) and export through SEER\*Stat under its Public Use Data Agreement; settings below | `data/raw/nyspaced/uih_nypsaced_incid_freq.csv` (the spelling is the one the script expects) |

**NYSPACED export.** "Cancer Incidence — Public Use Data from 1995 to 2023", data as of November 2025. Nassau and Suffolk Counties; diagnosis years 1999–2022; All Sites, Lung and Bronchus, and Urinary Bladder; age recode with 19 groups (85+ combined); counts, population and crude rates.

**CDC WONDER queries.** Nassau (36059) and Suffolk (36103), underlying cause of death, all sexes and races.

- *Annual, six files:* group by county, year and five-year age group for all cancers (C00–C97), lung (C34) and bladder (C67). Name them `CDC_{all_cancer,lung_cancer,bladder_cancer}_mortality_{1999_2020,2018_2024}.csv`.
- *Bladder, three-year periods, 16 files:* for each of the eight periods from 1999–2001 to 2020–2022, group by county and age group, not by year. Run one query for ages 65–84 (five-year groups) and one for 85+ (ten-year groups). Name them `CDC_bladder_{start}_{end}_65_84.csv` and `CDC_bladder_{start}_{end}_85plus.csv`. Use the 2018–2024 database for 2020–2022 and the 1999–2020 database for the rest.

The raw NYSPACED exports and the CDC WONDER bladder cancer files are not redistributed here. Neither is anything derived from bladder cancer mortality, because three-year death counts or rates could be used to back-calculate years that CDC WONDER suppresses. The county-level results in `data/derived/` are published with the New York State Cancer Registry's approval; every incidence figure there is based on at least 822 cases. Follow each provider's terms, including those on small counts, before sharing anything else the descriptive scripts produce. `.gitignore` excludes those files.

## Running the code

You need R 4.6.1 and, for the Bayesian models, a working C++ toolchain for Stan. Open `UIH.Rproj` and restore the packages:

```r
renv::restore()
```

### From the included data

The scripts read from `data/clean/`, so copy the included data there first:

```r
dirs <- c("data/raw", "data/clean", "output/models", "output/figures", "output/manuscript")
for (d in dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)
file.copy(list.files("data/analytic", full.names = TRUE), "data/clean")

source("R/11_v2_tables_figures.R")   # analytic tables and figures, under a minute
```

### The full pipeline

`source("run_all.R")` rebuilds everything from the raw downloads. It needs the PLACES and CACES files and a Census API key, and takes about 10–11 hours on a 4-core laptop. It does not include `06i`, `06j`, `06k`, `06l`, `12` or `13a`–`13e`; run those afterwards.

**To refit the models in `06c`, `06f` and `06h`**, first delete their result files. These scripts skip any fit already listed there: `cv_pointwise.csv`, `cv_fit_diagnostics.csv`, `sens_estimates.csv`, `sens_diagnostics.csv`, `exploratory_places_estimates.csv` and `exploratory_places_diagnostics.csv`.

### What each script needs

| Scripts | Needs |
|---|---|
| `04`, `05`, `05b`, `06j`, `11` | Included data |
| `06`, `08` | Included data. Earlier non-spatial analysis |
| `07` | Included data, internet (boundaries), and `06` run first |
| `09` | Included data and internet. Earlier analysis |
| `10` | Included data, and `06` and `08` run first. Earlier analysis |
| `13a`, `13c` (about 2 minutes or less); `13e` (30 minutes); `13d` (1 hour) | Included data and internet |
| `06b`, `06k`, `06l`, `13b` | Included data, internet and Stan; 1–3 hours each |
| `06c`, `06d`, `06e`, `06f`, `06h`, `12`, `exploratory/test_car_leaveout.R` | As `06b`, and the fitted models it saves in `output/models/` (not included because of their size) |
| `01`, `06g` | **Census API key** (`06g` also needs internet for boundaries) |
| `02`, `03` | **Raw PLACES file** (`02`); **raw CACES 2015–2019 file** (`03`) |
| `06i` | **Raw CACES 2019 file**, internet and Stan |
| `external/build_external_data.R` | **Raw long-term CACES file** and Census API key. Its results are in `data/external/` |
| `00_setup.R`, `13_setup_centroids.R` | Loaded by other scripts |
| `brms_priors.R`, `exploratory/brms_sandbox.R` | Working notes from prior selection, kept as a record. Not meant to run from start to finish |
| Everything in `R/descriptive/`, including `qa/` and `archive/` | **NYSPACED and CDC WONDER data.** `archive/` holds superseded versions |

### Descriptive layer

Once you have the NYSPACED and CDC WONDER files:

```r
for (d in c("Descriptive_data_clean", "output/tables/archive"))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
source("R/descriptive/run_descriptive.R")
```

Trends are fitted with weighted piecewise log-linear regression in R, with change points chosen by BIC. This is not the NCI Joinpoint program.

## License and citation

The code is under the [MIT License](LICENSE). The county-level results in `data/derived/` are under [CC BY 4.0](data/derived/LICENSE); cite the New York State Cancer Registry as described in [their README](data/derived/README.md#sources). Raw NYSPACED data and the CDC WONDER bladder cancer files are not redistributed. Data from PLACES, ACS, CACES and TIGER/Line remain subject to the terms of their providers. To cite this repository, see [CITATION.cff](CITATION.cff) or DOI [10.5281/zenodo.25302491](https://doi.org/10.5281/zenodo.25302491).
