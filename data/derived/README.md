# Derived county-level aggregates

County-level results from the descriptive layer for Nassau (FIPS 36059) and Suffolk (FIPS 36103) Counties, 1999–2022. They come from New York State Cancer Registry (NYSPACED) incidence data and CDC WONDER mortality data and are published with the registry's approval.

Every incidence figure here is based on at least 822 diagnosed cases. No file contains counts under 10, and none contains record-level or age-specific registry data.

## Files

| File | Contents | Written by |
|---|---|---|
| `desc_rates_ci.csv` | Annual age-adjusted incidence and mortality rates with 95% CIs and standard errors for all cancers and lung cancer; three-year pooled bladder cancer incidence rates, ages 65+ (incidence only) | `R/descriptive/05_calculate_rates_ci_se.R`, updated by `07_integrate_bladder_mi.R` |
| `desc_bladder_3yr_rates_ci.csv` | Bladder cancer incidence, ages 65+, in eight three-year periods: case counts (minimum 822), population, crude rates, 95% CIs and standard errors (incidence only) | `R/descriptive/07_integrate_bladder_mi.R` |
| `desc_mi_ratio_updated.csv` | Annual mortality-to-incidence ratios for all cancers and lung cancer (no bladder rows) | `R/descriptive/07_integrate_bladder_mi.R` |
| `desc_joinpoint.csv` | Final trend estimates (APC, AAPC) with 95% CIs, all cancers and lung cancer | `R/descriptive/09_finalize_joinpoint.R` |
| `desc_joinpoint_constrained.csv` | Trend estimates from the constrained piecewise regression | `R/descriptive/08_weighted_joinpoint.R` |
| `desc_joinpoint_constrained_models.csv` | Selected model for each series: number and years of change points, BIC, residual autocorrelation, AAPC | `R/descriptive/08_weighted_joinpoint.R` |
| `desc_joinpoint_constrained_bic.csv` | BIC for each candidate number of change points | `R/descriptive/08_weighted_joinpoint.R` |
| `desc_joinpoint_constrained_comparison.csv` | AAPCs from the constrained and original fits, compared | `R/descriptive/08_weighted_joinpoint.R` |
| `desc_joinpoint_qa.csv` | Checks on the final trend models | `R/descriptive/09_finalize_joinpoint.R` |

The trend files cover all cancers and lung cancer only. The `n` column of `desc_joinpoint_constrained_models.csv` is the number of years in the series, not a case count.

## Not included

- **Raw NYSPACED exports and record- or age-level registry tables.** These stay private. To rebuild the results, request the data from the registry (see [Data access](../../README.md#data-access)).
- **Bladder cancer mortality, in any form.** CDC WONDER suppresses small annual death counts. Three-year bladder death counts or rates, or bladder mortality-to-incidence ratios (which, with the incidence rates, give mortality), could let someone back-calculate suppressed years. So bladder mortality rows and counts are removed from these files, and the CDC WONDER bladder files are not redistributed.

## Sources

**Incidence.** Cancer Incidence – Public Use Data from 1995 to 2023, New York State Cancer Registry, New York State Department of Health, data as of November 2025. Accessed June 29, 2026.

New York State Cancer Registry data were supported by the Centers for Disease Control and Prevention's National Program of Cancer Registries and the National Cancer Institute's Surveillance, Epidemiology, and End Results Program.

**Mortality (all cancers and lung cancer).** Centers for Disease Control and Prevention, National Center for Health Statistics, Underlying Cause of Death on CDC WONDER Online Database, 1999–2020 and 2018–2024 releases.

## License

The files in this folder are licensed under the [Creative Commons Attribution 4.0 International License](LICENSE) (CC BY 4.0). Please cite this repository (see [CITATION.cff](../../CITATION.cff)) and the sources above. The code in the rest of the repository is under the MIT License.
