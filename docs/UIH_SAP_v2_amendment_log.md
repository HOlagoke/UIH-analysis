# Statistical Analysis Plan, Version 2: Amendment log

**Study:** Ambient air pollution, cancer, and mental health in Long Island census tracts
**Plan amended:** `SAP_v2.0_2026-10-10.pdf` (Version 2.0, October 10, 2026; written before any primary model was fit)
**This log:** every change made to the plan after October 10, 2026, with when it was decided relative to model fitting and why. The original plan is not edited; this log is the record of deviations.

Timing labels:

- **Before fitting**: decided before any primary model was fit.
- **Before estimates viewed**: decided after some models were run, from convergence or diagnostic output only, before any pollutant estimate was inspected.
- **After results**: decided after primary results were seen. Analyses in this category are labeled exploratory or post hoc in the manuscript.
- **Revision**: added in November–December 2026 in response to co-author review of the manuscript.

## A. Amendments to the analysis plan

| # | Plan section | Change | Timing | Reason |
|---|---|---|---|---|
| A1 | 5.4, 5.5, App. D | Causal diagrams revised a third time: age 65+ → uninsured and race → uninsured added. Implied-independence tests rerun on the corrected ACS data. | Before fitting | The earlier uninsurance tests used the inflated values (Section 4.3). Both arrows have reasons independent of the test results. |
| A2 | 5.4, 6.4 | % uninsured added to **all six** primary models (the plan had it in the mental health models only). Both full covariate lists confirmed as valid adjustment sets with `dagitty::isAdjustmentSet`. | Before fitting | Uninsurance affects all outcomes, including which cancers are detected and recorded; pollution and uninsurance remain associated beyond the minimal set. |
| A3 | 13.8 | Alternative adjustment set limited to the minimal set (density, deprivation, race/ethnicity) for every outcome; the second cancer set {% aged 65+, deprivation, race} dropped. | Before fitting | The minimal set alone answers whether results depend on the covariates added beyond what the diagrams require. |
| A4 | 13.4 | Surveillance check reframed around the measurement process (no longer around the version 1 result); pollutant estimates from these models also compared with the primary estimates. | Not recorded | The check's premise stands without version 1, and the primary result needs the check too. |
| A5 | 4.4, App. B | Land area for density documented as coming from the 2019 cartographic boundary files (same 2010 tract definitions); ACS table codes and education-index weights added to the data dictionary. | Documentation only (no change to the analysis) | The 2010 cartographic files have no `ALAND` field; the data dictionary was incomplete. |
| A6 | 11.3 (new) | Rule for judging a primary result across its sensitivity analyses: robust if the direction is consistent; isolated deviations reported but not interpreted unless they occur in the most relevant checks (surveillance check for cancer; two-pollutant model for all outcomes). | Before fitting | Many planned checks need a planned way to combine them, so deviations can't be weighed selectively. |
| A7 | 13.7 | Boundary-file sensitivity analysis dropped. | Before fitting | Affects only a few island tracts; would require six more models and hand-connected islands. Disclosed as a limitation. |
| A8 | 8.2 | Convergence fallback revised: low ESS or high R-hat without divergences → rerun with 12,000 iterations (3,000 warm-up); `adapt_delta` raised only for divergent transitions. | Before estimates viewed | First run: two primary models failed on ESS with zero divergences; the original fallback did not match the failure type. |
| A9 | 8.5 | Pareto k fallback tiers: 0–6 flagged tracts, LOO stands; 7–30, exact refits; more than 30, 10-fold cross-validation. | Before estimates viewed (before any k value was seen) | BYM2 can flag many tracts; the single threshold could have required dozens of refits per model. |
| A10 | 8.5 | Held-out tracts given zero likelihood weight (kept on the neighbor map) for exact refits and 10-fold CV. | Before estimates viewed | `brms` cannot predict new locations in CAR models. |
| A11 | 8.5 | Refits held to the primary convergence criteria and fallback. | Before estimates viewed | First CV run: six refits narrowly failed convergence. |
| A12 | 12 | Spatial interaction models sampled at 12,000 iterations (3,000 warm-up) from the start. | Before fitting (interaction models) | Two primary models had needed this fallback. |
| A13 | 13 | Sensitivity models: 12,000 iterations; fits not saved to disk; estimates and diagnostics logged per fit. | Before fitting (sensitivity models) | Consistency with the interaction models; storage. |
| A14 | 13.6 | Single-year (2019) exposure analysis dropped. | After results | Annual CACES data not available locally; judged low value. **Reversed during revision (see R5).** |
| A15 | 13.13 (new) | Exploratory PLACES-adjusted models added for all six pairs: % non-Hispanic Black, % Hispanic and % aged 65+ replaced by the PLACES model predictors (age, sex, race/ethnicity and education shares) plus a county indicator. | After results | Follows from the PLACES smoothing result. Labeled exploratory in the manuscript. |
| A16 | 13.12 | OLS power statement (f² = 0.0132) replaced by a simulation-based signed power analysis (see R3). | Revision | The analytic calculation assumed independent tracts and did not reflect the spatial model. |

## R. Analyses added during revision (November–December 2026)

All are reported in the manuscript as additional analyses, not as planned ones. (R numbers are this log's own; the analysis code labels R6 and R7 "B5" and "B8".)

| # | Analysis | Purpose | Reported in |
|---|---|---|---|
| R1 | Exposure spatial structure: each pollutant regressed on a thin-plate spline of tract coordinates (k = 50, 100, 150) | How much exposure variation is explained by location | S-R1 Table |
| R2 | Spatial+ (Dupont et al., 2022), compared with non-spatial and standard spatial GAMs | Whether associations persist using only non-spatial exposure variation | S-R2 Table |
| R3 | Null simulation (200 simulations per pair, no true pollutant effect) and signed power simulation (true AMEs 0.05–0.45 pp per IQR, 100 simulations per cell) | Bias and power of the spatial model | S-R3, S-R6 Tables |
| R4 | 6-nearest-neighbor graph (replacing queen contiguity) and within-county NO₂ models | Dependence on the neighbor definition and on between-county differences | S-R4, S-R5 Tables |
| R5 | Single-year 2019 exposure (514 tracts with complete CACES data), with the 2015–2019 mean on the same tracts | Exposure window vs. sample; also checks the 84 imputed tracts | S1 Table |
| R6 | Long-term exposure (1999–2010 CACES mean), cancer models only | Exposure window relevant to cancer latency | S1 Table |
| R7 | Added covariates: % housing built before 1960 (ACS) and road distance and density (TIGER/Line) | Potential confounders not in the primary models | S1 Table |

## C. Data corrections after the plan

| # | Correction | When | Effect |
|---|---|---|---|
| C1 | 84 eastern Suffolk tracts lacked CACES estimates for 2016–2019 (missing predictor data in the source); their 2015–2019 means were imputed from 2015 values by regression fitted on complete tracts, and the full pipeline was rerun. | Revision | No classification changed; estimates shifted slightly. The 514-tract analysis (R5) excludes the imputed tracts. |
