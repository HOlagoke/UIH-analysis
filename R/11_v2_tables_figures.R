# ============================================================
# 11_v2_tables_figures.R — v2 manuscript tables and figures
# Tables are written to output/manuscript/tables_v2.docx, each in its own
# section (so each starts on a new page); figures are saved as 300 dpi LZW
# TIFFs (PLOS) with PNG copies for quick viewing.
#   Table 1  : census tract exclusions (04)
#   Table 2  : tract characteristics, overall and by county (05)
#   Table 3  : primary results (06d)
#   S1 Table : sensitivity analyses (06f, 06h, 06i, 06l)
#   S2 Table : smoking coefficient in the surveillance models (06f)
#   S3 Table : pollutant x deprivation interactions (06e)
#   S4 Table : residual Moran's I and model comparison (06b, 06c)
#   S5 Table : convergence of every fitted model
#   S6 Table : priors (SAP §7.3)
#   S7 Table : E-values (06f) and PLACES smoothing check (06g)
#   S8 Table : tests of the DAGs' implied conditional independencies (05b)
#   S-R1-S-R7 Tables : additional analyses: exposure variance
#              explained by location and spatial+ (13a), null simulation (13e),
#              6-nearest-neighbour BYM2 (13b), NO2 urbanicity (13c), simulated
#              power (13d), BYM2 parameters of the primary models (12)
#   S1 File  : data dictionary and data sources (separate document,
#              output/manuscript/s1_file_data_dictionary.docx)
#   Figure 1 : forest plot of spatial vs non-spatial AMEs
#   S1 Fig   : mental health DAG (05b)
#   S2 Fig   : cancer DAG (05b)
#   UIH_supporting_information_v2.docx : S1-S8 Tables, S1-S2 Figs and S1 File
#              combined in one document
# ============================================================

source(here::here("R", "00_setup.R"))
library(flextable)
library(officer)
library(ragg)

path_manuscript <- function(...) here("output", "manuscript", ...)
dir.create(path_manuscript(), showWarnings = FALSE, recursive = TRUE)

OUTCOME_LABELS   <- c(cancer     = "Cancer",
                      depression = "Depression",
                      fmd        = "Frequent mental distress")
POLLUTANT_LABELS <- c(pm25 = "PM2.5", no2 = "NO2")
# Subscripted display labels for the S tables
S_POLLUTANT_LABELS <- c(pm25 = "PM₂.₅", no2 = "NO₂")

# Palette and theme from the descriptive-layer figures
# (Descriptive_updated code/06_integrate_corrected_bladder.R, section 5).
# There they are objects inside a script that reruns the descriptive pipeline,
# not a function that can be sourced, so they are copied here unchanged.
youshi_cols  <- c(navy = "#22577A", orange = "#C26B38")
common_theme <- ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = 'bold', size = 14),
    panel.grid.minor = ggplot2::element_blank(),
    legend.position = 'bottom',
    plot.caption = ggplot2::element_text(size = 9, colour = 'grey35'),
    strip.text = ggplot2::element_text(face = 'bold'),
    plot.margin = ggplot2::margin(12, 14, 12, 10)
  )

# ---- Formatting helpers ----
# Fixed decimals with a true minus sign; values that round to zero print as 0
fmt_num <- function(x, digits = 2) {
  out <- sprintf(paste0("%.", digits, "f"), if_else(abs(x) < 0.5 * 10^-digits, 0, x))
  str_replace(out, "^-", "−")
}
fmt_cri <- function(m, lo, hi, digits = 2) {
  sprintf("%s (%s, %s)", fmt_num(m, digits), fmt_num(lo, digits), fmt_num(hi, digits))
}
fmt_int  <- function(x) formatC(round(x), format = "d", big.mark = ",")
format_p <- function(p) if_else(p < 0.001, "<0.001", sprintf("%.3f", p))
fmt_i_p  <- function(i, p) sprintf("%s (%s)", fmt_num(i, 3), format_p(p))

lab_outcome   <- function(x) unname(OUTCOME_LABELS[x])
# Handles two-pollutant ids such as "pm25+no2"
lab_pollutant <- function(x, labels = POLLUTANT_LABELS) {
  map_chr(str_split(x, "\\+"), \(p) paste(labels[p], collapse = " + "))
}
# Outcome then pollutant order, after any leading sort keys given in ...
order_pairs <- function(d, ...) {
  arrange(d, ...,
          factor(outcome,   levels = names(OUTCOME_LABELS)),
          factor(pollutant, levels = c(names(POLLUTANT_LABELS), "pm25+no2")))
}

# ---- Page layouts and table style ----
# US Letter with 1-inch margins: 9 in of usable width in landscape, 6.5 in
# in portrait. Each section's type "nextPage" starts it on a new page.
LANDSCAPE <- prop_section(
  page_size    = page_size(width = 8.5, height = 11, orient = "landscape"),
  page_margins = page_mar(top = 1, bottom = 1, left = 1, right = 1),
  type         = "nextPage"
)
PORTRAIT <- prop_section(
  page_size    = page_size(width = 8.5, height = 11, orient = "portrait"),
  page_margins = page_mar(top = 1, bottom = 1, left = 1, right = 1),
  type         = "nextPage"
)
WIDTH <- c(landscape = 9, portrait = 6.5)

# Table 3 style: Times New Roman, the first n_text columns left-aligned and
# the rest centred, fixed column widths and a footer line spanning all
# columns, so the footnote wraps within the table width. Without explicit
# widths, columns are autofitted and then scaled down to max_width. The
# footnote is a string or an as_paragraph(); NULL adds no footer.
style_table <- function(ft, footnote, max_width, widths = NULL,
                        n_text = 2, size = 10) {
  ft <- align(ft, j = seq_len(n_text), align = "left", part = "all")
  if (n_text < ncol_keys(ft)) {
    ft <- align(ft, j = (n_text + 1):ncol_keys(ft), align = "center", part = "all")
  }
  ft <- ft |>
    fontsize(size = size, part = "all") |>
    font(fontname = "Times New Roman", part = "all")
  if (is.null(widths)) {
    widths <- dim(autofit(ft))$widths
    widths <- widths * min(1, max_width / sum(widths))
  }
  stopifnot(sum(widths) <= max_width + 1e-8)
  ft <- width(ft, width = widths)
  if (!is.null(footnote)) {
    ft <- ft |>
      add_footer_lines(footnote) |>
      fontsize(size = size, part = "footer") |>
      font(fontname = "Times New Roman", part = "footer")
  }
  set_table_properties(ft, layout = "fixed")
}

table_title <- function(text) fpar(ftext(text, fp_text_lite(bold = TRUE)))

# ---- Inputs ----
primary <- read_csv(path_table("primary_results.csv"), show_col_types = FALSE) |>
  order_pairs()

stopifnot(nrow(primary) == 6,
          all(primary$outcome %in% names(OUTCOME_LABELS)),
          all(primary$pollutant %in% names(POLLUTANT_LABELS)))

# The footnote quotes the IQRs; check they match the data
iqrs <- primary |> distinct(pollutant, iqr)
stopifnot(sprintf("%.2f", iqrs$iqr[iqrs$pollutant == "pm25"]) == "0.89",
          sprintf("%.2f", iqrs$iqr[iqrs$pollutant == "no2"])  == "3.93")

SENS_LABELS <- c("13.2"              = "Two-pollutant",
                 "13.3"              = "Cancer + smoking",
                 "13.4_checkup"      = "+ Routine checkup",
                 "13.4_colon_screen" = "+ Colorectal screening",
                 "13.4_mammouse"     = "+ Mammography",
                 "13.5"              = "Wider priors",
                 "2019"              = "2019 exposure (514 tracts)",
                 "2019_ref"          = "2015–2019 exposure, same 514 tracts",
                 "B5"                = "1999–2010 exposure",
                 "B5_own_iqr"        = "1999–2010 exposure, per its own IQR",
                 "13.8"              = "Minimal adjustment set",
                 "B8"                = "+ Housing age and road proximity",
                 "places"            = "PLACES-adjusted, exploratory")

# 06f logs convergence reruns under the analysis label with the suffix _24k;
# the rerun replaces the original fit.
sens <- read_csv(path_table("sens_estimates.csv"),
                 col_types = cols(analysis = col_character(), .default = col_guess())) |>
  mutate(rerun    = str_ends(analysis, "_24k"),
         analysis = str_remove(analysis, "_24k$")) |>
  arrange(desc(rerun)) |>
  distinct(analysis, outcome, pollutant, .keep_all = TRUE)

# 06i: 2019 exposure and 2015-2019 exposure on the 514 tracts with 2019
# estimates; one row per pair and analysis (the final fit of the rerun ladder)
sens_2019 <- read_csv(path_table("sens_2019_estimates.csv"),
                      col_types = cols(analysis = col_character(), .default = col_guess()))
stopifnot(nrow(sens_2019) == 12, !anyDuplicated(sens_2019[c("analysis", "outcome", "pollutant")]))
sens <- bind_rows(sens, sens_2019)

# 06l: B5 long-term (1999-2010) exposure, cancer models, per the primary IQRs
# ("B5") and per the long-term exposures' own IQRs ("B5_own_iqr"); B8 primary
# models plus housing age and road proximity. One row per pair and analysis
# (the final fit of the rerun ladder).
sens_b5_b8 <- read_csv(path_table("sens_b5_b8_estimates.csv"),
                       col_types = cols(analysis = col_character(), .default = col_guess()))
stopifnot(nrow(sens_b5_b8) == 10,
          !anyDuplicated(sens_b5_b8[c("analysis", "outcome", "pollutant")]))
sens <- bind_rows(sens, sens_b5_b8)

# Long-term exposure IQRs, quoted in the S1 footnote
b5_iqr <- read_csv(path_table("sens_b5_b8_exposure_comparison.csv"), show_col_types = FALSE) |>
  select(pollutant, iqr_1999_2010) |>
  deframe()

# 06h estimate rows carry no fit_id. A completed _24k rerun is the last row
# written for its pair; otherwise the first row is the 12000-iteration fit.
expl_diagnostics <- read_csv(path_table("exploratory_places_diagnostics.csv"),
                             show_col_types = FALSE)
expl_has_24k <- str_remove(str_subset(expl_diagnostics$fit_id, "_24k$"), "_24k$")

expl <- read_csv(path_table("exploratory_places_estimates.csv"), show_col_types = FALSE) |>
  group_by(outcome, pollutant) |>
  slice(if (paste(cur_group()$outcome, cur_group()$pollutant, sep = "_") %in% expl_has_24k)
          n() else 1) |>
  ungroup() |>
  mutate(analysis = "places")

stopifnot(all(sens$analysis %in% names(SENS_LABELS)), nrow(expl) == 6)

# ---- Table 1: census tract exclusions ----
# As written by 04 and rendered by 10_latex_tables.R (row 4 in bold); the
# counts are shown as they are, with a true minus sign.
table1 <- read_csv(path_table("table1_tract_flow.csv"), show_col_types = FALSE) |>
  transmute(Stage = stage, N = str_replace(as.character(n), "^-", "−"))

ft_table1 <- flextable(table1) |>
  bold(i = ~ Stage == "Final analytic universe") |>
  style_table("FMD, frequent mental distress.", WIDTH[["portrait"]], n_text = 1)

# ---- Table 2: tract characteristics ----
# As written by 05 (values already formatted there; density as median
# (Q1–Q3) in the mean column) and rendered by 10_latex_tables.R.
table2 <- read_csv(path_table("table2_sample_characteristics.csv"),
                   col_types = cols(.default = col_character())) |>
  mutate(across(-variable, \(x) str_replace(coalesce(x, ""), "^-", "−")))

# Display labels for the pollutant units (the CSV is left unchanged)
TABLE2_RELABEL <- c("PM2.5 (ug/m3)" = "PM₂.₅ (µg/m³)",
                    "NO2 (ppb)"     = "NO₂ (ppb)")
stopifnot(all(names(TABLE2_RELABEL) %in% table2$variable))
table2 <- table2 |>
  mutate(variable = coalesce(unname(TABLE2_RELABEL[variable]), variable))

TABLE2_FOOTNOTE <- paste(
  "Ozone (O3) was not modeled due to minimal spatial variation.",
  "Smoking prevalence was used only in sensitivity analyses.",
  "Population density is shown as median (Q1–Q3)."
)

ft_table2 <- flextable(table2) |>
  set_header_labels(variable     = "Variable",
                    overall_mean = "Mean", overall_sd = "SD",
                    nassau_mean  = "Mean", nassau_sd  = "SD",
                    suffolk_mean = "Mean", suffolk_sd = "SD") |>
  add_header_row(values = c("", "Overall", "Nassau", "Suffolk"),
                 colwidths = c(1, 2, 2, 2)) |>
  style_table(TABLE2_FOOTNOTE, WIDTH[["landscape"]], n_text = 1)

# ---- Table 3: primary results ----
table3 <- primary |>
  transmute(Outcome                         = lab_outcome(outcome),
            Pollutant                       = lab_pollutant(pollutant),
            `Spatial AME\n(95% CrI)`        = fmt_cri(ame_median, ame_q025, ame_q975),
            `Spatial\nBH-adjusted p`        = format_p(p_bh),
            `Non-spatial AME\n(95% CrI)`    = fmt_cri(ns_ame_median, ns_ame_q025, ns_ame_q975),
            `Non-spatial\nBH-adjusted p`    = format_p(ns_p_bh),
            Classification                  = str_to_sentence(label))

TABLE3_FOOTNOTE <- paste(
  "AME, average marginal effect: change in prevalence (percentage points) per IQR",
  "increase in the pollutant (PM2.5: 0.89 µg/m³; NO2: 3.93 ppb), holding",
  "covariates at observed values. All models adjusted for log population density,",
  "deprivation index, % non-Hispanic Black, % Hispanic, % aged 65+ and % uninsured.",
  "BH, Benjamini–Hochberg; CrI, credible interval."
)

ft_table3 <- flextable(table3) |>
  merge_v(j = "Outcome") |>
  valign(j = "Outcome", valign = "top") |>
  style_table(TABLE3_FOOTNOTE, WIDTH[["landscape"]],
              widths = c(1.5, 0.9, 1.6, 1.0, 1.6, 1.0, 1.0))

# ---- S1 Table: sensitivity analyses ----
primary_ame <- primary |>
  transmute(outcome, pollutant,
            primary_ame = fmt_cri(ame_median, ame_q025, ame_q975))

s1 <- bind_rows(sens, expl) |>
  left_join(primary_ame, by = c("outcome", "pollutant")) |>
  order_pairs(factor(analysis, levels = names(SENS_LABELS))) |>
  transmute(Analysis                 = unname(SENS_LABELS[analysis]),
            Outcome                  = lab_outcome(outcome),
            Pollutant                = lab_pollutant(pollutant, S_POLLUTANT_LABELS),
            `AME\n(95% CrI)`         = fmt_cri(ame_median, ame_q025, ame_q975),
            `Primary AME\n(95% CrI)` = primary_ame)

stopifnot(!anyNA(s1))

S1_FOOTNOTE <- paste(
  "AME, average marginal effect: change in prevalence (percentage points) per IQR",
  "increase in the pollutant, from spatial (BYM2) models. Two-pollutant: PM₂.₅ and NO₂",
  "in the same model (one AME per pollutant). Cancer + smoking: adds smoking",
  "prevalence; each + row adds one detection measure to the cancer + smoking model.",
  "Wider priors: Normal(0, 5) on all regression coefficients. Minimal adjustment set:",
  "omits % aged 65+ and % uninsured. PLACES-adjusted: replaces % non-Hispanic Black,",
  "% Hispanic and % aged 65+ with the PLACES model predictors (age, sex,",
  "race/ethnicity and education shares) and county; this exploratory analysis was",
  "not pre-specified. 2019 exposure: CACES 2019 annual estimates in place of the",
  "2015–2019 means; CACES has no 2019 estimates for 84 Suffolk County tracts, so",
  "these models use the remaining 514 tracts (queen graph restricted to them), and the",
  "2015–2019 exposure was refitted on the same 514 tracts for comparison.",
  "1999–2010 exposure: CACES 1999–2010 tract means in place of the 2015–2019 means",
  "(cancer models only). + Housing age and road proximity: adds % of housing built",
  "before 1960, log distance to the nearest primary or secondary road and primary",
  "and secondary road density, each standardized; % urban was not added because",
  "548 of the 598 tracts are 100% urban. AMEs in all rows use the primary IQRs",
  "(PM₂.₅: 0.89 µg/m³; NO₂: 3.93 ppb), except the row per its own IQR, which uses",
  sprintf("the 1999–2010 IQRs (PM₂.₅: %.2f µg/m³; NO₂: %.2f ppb). BYM2,",
          b5_iqr[["pm25"]], b5_iqr[["no2"]]),
  "Besag–York–Mollié 2; CrI, credible interval; IQR, interquartile range."
)

ft_s1 <- flextable(s1) |>
  merge_v(j = "Analysis") |>
  valign(j = "Analysis", valign = "top") |>
  style_table(S1_FOOTNOTE, WIDTH[["portrait"]], n_text = 3)

# ---- S2 Table: surveillance check ----
s2 <- sens |>
  filter(analysis %in% c("13.3", "13.4_checkup", "13.4_colon_screen", "13.4_mammouse")) |>
  arrange(factor(analysis, levels = names(SENS_LABELS))) |>
  transmute(Model = unname(SENS_LABELS[analysis]), pollutant,
            smoking = fmt_cri(smoking_median, smoking_q025, smoking_q975, digits = 3)) |>
  pivot_wider(names_from = pollutant, values_from = smoking) |>
  transmute(Model, `PM₂.₅ model` = pm25, `NO₂ model` = no2)

stopifnot(nrow(s2) == 4, !anyNA(s2))

S2_FOOTNOTE <- paste(
  "Smoking coefficient (95% CrI): change in the logit of cancer prevalence per SD of",
  "smoking prevalence, from the cancer + smoking model and from that model with one",
  "detection measure added (+ rows). Each model includes one pollutant (column).",
  "CrI, credible interval; SD, standard deviation."
)

ft_s2 <- flextable(s2) |>
  style_table(S2_FOOTNOTE, WIDTH[["portrait"]], n_text = 1)

# ---- S3 Table: interactions ----
# 06e Part B output (the v1 interaction_results.csv is the betareg model)
interactions <- read_csv(path_table("interaction_results_spatial.csv"),
                         show_col_types = FALSE) |>
  order_pairs()

s3 <- interactions |>
  transmute(Outcome                              = lab_outcome(outcome),
            Pollutant                            = lab_pollutant(pollutant, S_POLLUTANT_LABELS),
            `Interaction\n(95% CrI)`             = fmt_cri(int_median, int_q025, int_q975, digits = 4),
            `BH-adjusted p`                      = format_p(p_bh),
            `Non-spatial interaction\n(95% CrI)` = fmt_cri(ns_int_median, ns_int_q025,
                                                           ns_int_q975, digits = 4),
            `Non-spatial\nBH-adjusted p`         = format_p(ns_p_bh),
            Classification                       = str_to_sentence(label),
            `AME, 25th\npercentile`              = fmt_cri(ame_p25_median, ame_p25_q025, ame_p25_q975),
            `AME, 50th\npercentile`              = fmt_cri(ame_p50_median, ame_p50_q025, ame_p50_q975),
            `AME, 75th\npercentile`              = fmt_cri(ame_p75_median, ame_p75_q025, ame_p75_q975))

S3_FOOTNOTE <- paste(
  "Interaction: coefficient for pollutant × deprivation index (standardized) on the",
  "logit scale, per unit of pollutant (µg/m³ or ppb) per SD of deprivation. BH",
  "adjustment within each set of six interaction tests. Classification:",
  "attenuated if the spatial BH-adjusted p ≥ 0.05; otherwise retained if the spatial",
  "and non-spatial estimates share a sign, and reversed if they do not. AME columns:",
  "change in prevalence (percentage points, 95% CrI) per IQR increase in the pollutant",
  "from the spatial model, with every tract set to the 25th, 50th or 75th percentile",
  "of the deprivation index. AME, average marginal effect; BH, Benjamini–Hochberg;",
  "CrI, credible interval; IQR, interquartile range; SD, standard deviation."
)

ft_s3 <- flextable(s3) |>
  merge_v(j = "Outcome") |>
  valign(j = "Outcome", valign = "top") |>
  style_table(S3_FOOTNOTE, WIDTH[["landscape"]], size = 9)

# ---- S4 Table: model checks ----
METHOD_LABELS <- c(psis        = "PSIS-LOO",
                   exact_refit = "PSIS-LOO with exact refits",
                   kfold10     = "10-fold CV")

checks <- read_csv(path_table("spatial_checks_primary.csv"), show_col_types = FALSE) |>
  select(outcome, pollutant, starts_with("moran_")) |>
  left_join(read_csv(path_table("spatial_checks_primary_final.csv"), show_col_types = FALSE) |>
              select(outcome, pollutant, method, elpd_diff_sp_minus_ns, elpd_diff_se),
            by = c("outcome", "pollutant")) |>
  order_pairs()

s4 <- checks |>
  transmute(Outcome                         = lab_outcome(outcome),
            Pollutant                       = lab_pollutant(pollutant, S_POLLUTANT_LABELS),
            `Moran’s I, spatial\n(p)`      = fmt_i_p(moran_i_spatial, moran_p_spatial),
            `Moran’s I, non-spatial\n(p)`  = fmt_i_p(moran_i_nonspatial, moran_p_nonspatial),
            `elpd difference\n(SE)`         = sprintf("%s (%s)", fmt_num(elpd_diff_sp_minus_ns, 1),
                                                      fmt_num(elpd_diff_se, 1)),
            Method                          = unname(METHOD_LABELS[method]))

stopifnot(nrow(s4) == 6, !anyNA(s4))

S4_FOOTNOTE <- paste(
  "Moran’s I of the model residuals (observed minus posterior mean fitted",
  "prevalence), queen contiguity with row-standardized weights. elpd difference:",
  "spatial minus non-spatial model (positive values favour the spatial model), with",
  "the SE of the pointwise differences. PSIS-LOO was used as is when few tracts had",
  "Pareto k > 0.7; those tracts were refit exactly when there were 7–30 of them,",
  "and 10-fold CV was used when there were more than 30. CV, cross-validation; elpd,",
  "expected log pointwise predictive density; PSIS-LOO, Pareto-smoothed importance",
  "sampling leave-one-out cross-validation; SE, standard error."
)

ft_s4 <- flextable(s4) |>
  merge_v(j = "Outcome") |>
  valign(j = "Outcome", valign = "top") |>
  style_table(S4_FOOTNOTE, WIDTH[["landscape"]])

# ---- S5 Table: convergence ----
# Final fit for each model: reruns (primary _iter12k, 06f/06h _24k) replace
# the original fit. Non-spatial models ran 6000 iterations (06b); warmup is
# 3000 for every model.
CONV_SETS <- c("Primary, spatial", "Primary, non-spatial",
               "Interaction, spatial", "Interaction, non-spatial",
               unname(SENS_LABELS))

pair_of <- function(model) {
  m <- str_match(model, "_(cancer|depression|fmd)_(pm25|no2)$")
  tibble(outcome = m[, 2], pollutant = m[, 3])
}

conv <- bind_rows(
  read_csv(path_table("spatial_convergence_primary.csv"), show_col_types = FALSE) |>
    mutate(pair_of(model), set = "Primary, spatial"),
  read_csv(path_table("nonspatial_convergence.csv"), show_col_types = FALSE) |>
    mutate(pair_of(model), set = "Primary, non-spatial", iter = 6000),
  read_csv(path_table("interaction_convergence.csv"), show_col_types = FALSE) |>
    mutate(pair_of(model),
           set = if_else(str_starts(model, "interaction_ns_"),
                         "Interaction, non-spatial", "Interaction, spatial")),
  read_csv(path_table("sens_diagnostics.csv"),
           col_types = cols(analysis = col_character(), .default = col_guess())) |>
    mutate(rerun     = str_ends(analysis, "_24k"),
           iter      = if_else(rerun, 24000, 12000),
           set       = unname(SENS_LABELS[str_remove(analysis, "_24k$")]),
           pollutant = pollutants) |>
    arrange(desc(rerun)) |>
    distinct(set, outcome, pollutant, .keep_all = TRUE),
  # 06i rerun ladder: suffix "" (12000), "_24k" and "_24k_ad99" (24000); the
  # last fit written for a pair is the one reported
  read_csv(path_table("sens_2019_diagnostics.csv"),
           col_types = cols(analysis = col_character(), .default = col_guess())) |>
    mutate(iter      = if_else(str_detect(fit_id, "_24k"), 24000, 12000),
           set       = unname(SENS_LABELS[analysis]),
           pollutant = pollutants) |>
    group_by(analysis, outcome, pollutant) |>
    slice_tail(n = 1) |>
    ungroup(),
  # 06l: same rerun ladder as 06i
  read_csv(path_table("sens_b5_b8_diagnostics.csv"),
           col_types = cols(analysis = col_character(), .default = col_guess())) |>
    mutate(iter      = if_else(str_detect(fit_id, "_24k"), 24000, 12000),
           set       = unname(SENS_LABELS[analysis]),
           pollutant = pollutants) |>
    group_by(analysis, outcome, pollutant) |>
    slice_tail(n = 1) |>
    ungroup(),
  expl_diagnostics |>
    mutate(rerun = str_ends(fit_id, "_24k"),
           iter  = if_else(rerun, 24000, 12000),
           set   = SENS_LABELS[["places"]]) |>
    arrange(desc(rerun)) |>
    distinct(outcome, pollutant, .keep_all = TRUE)
) |>
  order_pairs(factor(set, levels = CONV_SETS))

stopifnot(!anyNA(conv[c("set", "outcome", "pollutant", "iter")]))

s5 <- conv |>
  transmute(Model             = set,
            Outcome           = lab_outcome(outcome),
            Pollutant         = lab_pollutant(pollutant, S_POLLUTANT_LABELS),
            `Max\nR-hat`      = fmt_num(max_rhat, 3),
            `Min bulk\nESS`   = fmt_int(min_ess_bulk),
            `Min tail\nESS`   = fmt_int(min_ess_tail),
            Divergences       = as.character(divergences),
            Iterations        = fmt_int(iter))

S5_FOOTNOTE <- paste(
  "All models were fit with 4 chains and 3,000 warmup iterations; Iterations is the",
  "number per chain, including warmup. Fits that did not meet the convergence",
  "criteria were rerun with more iterations, and the rerun is shown. Cross-validation",
  "refits (S4 Table) are not shown. ESS, effective sample size."
)

ft_s5 <- flextable(s5) |>
  merge_v(j = "Model") |>
  valign(j = "Model", valign = "top") |>
  style_table(S5_FOOTNOTE, WIDTH[["landscape"]], n_text = 3, size = 9)

# ---- S6 Table: priors ----
# As set in make_priors() (06b); reasons from SAP §7.3.
s6 <- tribble(
  ~Parameter,                               ~Prior,                 ~Reason,
  "Pollutant coefficient",                  "Normal(0, 1)",
    "Centered on no effect; wide on the raw pollutant scale, so the data determine the exposure estimate.",
  "Covariate coefficients (standardized)",  "Normal(0, 0.5)",
    "A one-SD change multiplying the odds of prevalence by more than about 2.7 is implausible at the tract level.",
  "Intercept",                              "Normal(−2, 1)",
    "Centers on about 12% prevalence and covers about 2–50%, consistent with national prevalence of these conditions.",
  "φ (precision)",                     "Exponential(0.001)",
    "Allows tracts to vary from under one to several percentage points around their predicted value.",
  "ρ (BYM2 mixing proportion)",        "Beta(1, 1)",
    "No preference between spatially structured and unstructured variation.",
  "σ (BYM2 spatial SD)",                    "Half-Normal(0, 0.5)",
    "Allows spatial effects far larger than plausible; improves sampling."
)

S6_FOOTNOTE <- paste(
  "Non-spatial models use the same priors without the spatial terms. Priors were",
  "checked by prior predictive simulation; a sensitivity analysis used Normal(0, 5)",
  "on all coefficients with brms defaults otherwise (S1 Table). BYM2,",
  "Besag–York–Mollié 2; SD, standard deviation."
)

ft_s6 <- flextable(s6) |>
  style_table(S6_FOOTNOTE, WIDTH[["portrait"]], widths = c(2.0, 1.4, 3.1), n_text = 3)

# ---- S7 Table: E-values and PLACES smoothing ----
evalues <- read_csv(path_table("evalues_primary.csv"), show_col_types = FALSE) |>
  order_pairs()

s7a <- evalues |>
  transmute(Outcome                       = lab_outcome(outcome),
            Pollutant                     = lab_pollutant(pollutant, S_POLLUTANT_LABELS),
            `Prevalence ratio\n(95% CrI)` = fmt_cri(rr_median, rr_q025, rr_q975, digits = 3),
            `E-value,\nestimate`          = fmt_num(evalue_point),
            `E-value,\nCrI limit`         = fmt_num(evalue_ci))

S7A_FOOTNOTE <- paste(
  "Prevalence ratio: mean predicted prevalence with the pollutant increased by one IQR",
  "divided by mean predicted prevalence at observed values, from the spatial model;",
  "ratios below 1 are inverted to compute E-values. The CrI-limit E-value uses the",
  "limit closest to 1, and is 1 when the interval includes 1. CrI, credible interval;",
  "IQR, interquartile range."
)

ft_s7a <- flextable(s7a) |>
  merge_v(j = "Outcome") |>
  valign(j = "Outcome", valign = "top") |>
  style_table(S7A_FOOTNOTE, WIDTH[["portrait"]])

s7b <- read_csv(path_table("places_smoothing.csv"), show_col_types = FALSE) |>
  arrange(factor(outcome, levels = names(OUTCOME_LABELS))) |>
  transmute(Outcome                              = lab_outcome(outcome),
            `R²`                            = fmt_num(r2, 3),
            `Adjusted R²`                   = fmt_num(adj_r2, 3),
            `Moran’s I, outcome\n(p)`       = fmt_i_p(moran_i_raw, p_raw),
            `Moran’s I, residual\n(p)`      = fmt_i_p(moran_i_resid, p_resid))

S7B_FOOTNOTE <- paste(
  "Linear regression of each PLACES outcome on the PLACES model predictors (adult age",
  "shares, % female, race/ethnicity shares and educational attainment shares) and",
  "county. Moran’s I of the outcome and of the regression residuals, queen",
  "contiguity with row-standardized weights."
)

ft_s7b <- flextable(s7b) |>
  style_table(S7B_FOOTNOTE, WIDTH[["portrait"]], n_text = 1)

# ---- S8 Table: DAG conditional independence tests ----
# localTests() output from 05b, with dagitty's abbreviated variable names.
# Names follow the DAG figures (S1 and S2 Figs).
DAG_TEST_NAMES <- c(ar_p = "Air pollution",
                    dnst = "Population density",
                    dprv = "Area deprivation",
                    race = "Racial/ethnic composition",
                    a_65 = "% aged 65+",
                    unns = "% uninsured",
                    smkn = "Smoking",
                    cnc_ = "PLACES estimate (cancer)")

# "A _||_ B | C, D" -> "A ⊥ B | C, D" with plain-language names
lab_independence <- function(x) {
  parts <- str_match(x, "^(\\S+) _\\|\\|_ (\\S+)(?: \\| (.+))?$")
  stopifnot(!anyNA(parts[, 2:3]))
  lab <- function(v) {
    stopifnot(all(v %in% names(DAG_TEST_NAMES)))
    unname(DAG_TEST_NAMES[v])
  }
  given <- map_chr(str_split(parts[, 4], ", "), \(z) {
    if (all(is.na(z))) "" else paste(" |", paste(lab(z), collapse = ", "))
  })
  paste0(lab(parts[, 2]), " ⊥ ", lab(parts[, 3]), given)
}

read_dag_tests <- function(file) {
  d <- read_csv(path_table(file), show_col_types = FALSE) |>
    rename(test = 1, q025 = `2.5%`, q975 = `97.5%`)
  d |>
    transmute(`Implied independence` = lab_independence(test),
              Correlation            = fmt_num(estimate, 3),
              `95% CI`               = sprintf("(%s, %s)", fmt_num(q025, 3), fmt_num(q975, 3)),
              Result                 = if_else(q025 <= 0 & q975 >= 0, "Passed", "Failed"))
}

# One footnote for the whole table, under Part B; PM2.5 with a subscript
S8_FOOTNOTE <- as_paragraph(
  "Correlation-based tests (dagitty localTests) on tract-level data. In these ",
  "tests, air pollution was represented by PM", as_sub("2.5"), " and racial/ethnic ",
  "composition by % non-Hispanic Black. ⊥, independent of; |, given; CI, ",
  "confidence interval. A failed test (95% CI excluding 0) indicates an ",
  "association the diagram does not explain."
)
S8_WIDTHS <- c(3.6, 0.9, 1.3, 0.7)

ft_s8a <- flextable(read_dag_tests("dag_tests_mental_health.csv")) |>
  style_table(NULL, WIDTH[["portrait"]], widths = S8_WIDTHS, n_text = 1)
ft_s8b <- flextable(read_dag_tests("dag_tests_cancer.csv")) |>
  style_table(S8_FOOTNOTE, WIDTH[["portrait"]], widths = S8_WIDTHS, n_text = 1)

# ---- S-R Tables: additional analyses (12, 13a-13e) ----
# Spatial GAMs (13a, 13c-13e) use a thin-plate smooth of projected tract
# interior points (st_point_on_surface; 13_setup_centroids.R); their 95% intervals come from 4,000 draws
# of the coefficient sampling distribution, so they are not Bayesian CrIs.
GAM_NOTE <- paste(
  "Spatial GAM: beta regression (mgcv) with a thin-plate smooth of projected tract",
  "interior points (point on surface; EPSG:32118). GAM intervals are from 4,000 draws of the estimated coefficient",
  "distribution."
)
PCT <- function(x) sprintf("%.1f", 100 * x)

# S-R1: exposure variance explained by location (13a)
s_r1 <- read_csv(path_table("spatialplus_exposure_r2.csv"), show_col_types = FALSE) |>
  arrange(factor(pollutant, levels = names(POLLUTANT_LABELS)), k) |>
  transmute(Pollutant                              = lab_pollutant(pollutant, S_POLLUTANT_LABELS),
            `Basis dimension (k)`                  = as.character(k),
            `Variance explained\nby location (%)`  = PCT(r2_explained_by_space),
            `SD, total`                            = fmt_num(sd_total),
            `SD, non-spatial\nremainder`           = fmt_num(sd_nonspatial))

stopifnot(nrow(s_r1) == 6, !anyNA(s_r1))

S_R1_FOOTNOTE <- paste(
  "Each pollutant regressed on a thin-plate smooth of projected tract interior points",
  "(point on surface; EPSG:32118) with",
  "k basis functions; variance explained is the adjusted R² of that model, and the",
  "non-spatial remainder is the SD of its residuals. SDs in µg/m³ (PM₂.₅) and ppb",
  "(NO₂). SD, standard deviation."
)

ft_s_r1 <- flextable(s_r1) |>
  merge_v(j = "Pollutant") |>
  valign(j = "Pollutant", valign = "top") |>
  style_table(S_R1_FOOTNOTE, WIDTH[["portrait"]], n_text = 1)

# S-R2: non-spatial, spatial GAM and spatial+ estimates at k = 50/100/150 (13a)
# The non-spatial model has no spatial smooth, so it is the same at every k;
# it is shown once (the k = 100 run).
spatialplus <- read_csv(path_table("spatialplus_results.csv"), show_col_types = FALSE) |>
  mutate(est = fmt_cri(ame_median, ame_q025, ame_q975))

s_r2 <- spatialplus |>
  filter(model != "non-spatial") |>
  select(k, outcome, pollutant, model, est) |>
  pivot_wider(names_from = model, values_from = est) |>
  left_join(spatialplus |> filter(model == "non-spatial", k == 100) |>
              select(outcome, pollutant, nonspatial = est),
            by = c("outcome", "pollutant")) |>
  arrange(factor(outcome, levels = names(OUTCOME_LABELS)),
          factor(pollutant, levels = names(POLLUTANT_LABELS)), k) |>
  transmute(Outcome                  = lab_outcome(outcome),
            Pollutant                = lab_pollutant(pollutant, S_POLLUTANT_LABELS),
            `Non-spatial\n(95% CI)`  = nonspatial,
            `Basis dimension (k)`    = as.character(k),
            `Spatial GAM\n(95% CI)`  = `spatial GAM`,
            `Spatial+\n(95% CI)`     = `spatial+`)

stopifnot(nrow(s_r2) == 18, !anyNA(s_r2))

S_R2_FOOTNOTE <- paste(
  "AME: change in prevalence (percentage points) per IQR increase in the pollutant",
  "(PM₂.₅: 0.89 µg/m³; NO₂: 3.93 ppb). All models adjusted for the primary covariates.",
  GAM_NOTE, "Spatial+: the outcome model uses only the part of the pollutant not",
  "explained by the spatial smooth (S-R1 Table), with its own smooth of the same",
  "dimension k (Dupont et al., 2022). The non-spatial model has no smooth and is",
  "shown once. AME, average marginal effect; CI, 95% interval; GAM, generalized additive",
  "model; IQR, interquartile range."
)

ft_s_r2 <- flextable(s_r2) |>
  merge_v(j = c("Outcome", "Pollutant"), target = c("Pollutant", "Non-spatial\n(95% CI)"),
          combine = TRUE) |>
  merge_v(j = "Outcome") |>
  valign(j = 1:3, valign = "top") |>
  style_table(S_R2_FOOTNOTE, WIDTH[["landscape"]]) |>
  # 18 body rows: with the default 5 pt cell padding the footer spilled onto a
  # second page (with a repeated header), so body rows are padded 1 pt
  padding(padding.top = 1, padding.bottom = 1, part = "body")

# S-R3: estimates under a true null effect (13e)
s_r3 <- read_csv(path_table("null_simulation.csv"), show_col_types = FALSE) |>
  left_join(primary_ame, by = c("outcome", "pollutant")) |>
  order_pairs() |>
  transmute(Outcome                              = lab_outcome(outcome),
            Pollutant                            = lab_pollutant(pollutant, S_POLLUTANT_LABELS),
            `Primary AME\n(95% CrI)`             = primary_ame,
            `Mean AME\nunder null`               = fmt_num(mean_ame_under_null),
            `Central 95%\nunder null`            = sprintf("%s to %s", fmt_num(q025), fmt_num(q975)),
            `Significant\nunder null (%)`        = PCT(false_pos_rate),
            `Significant and\nnegative (%)`      = PCT(share_negative_sig))

stopifnot(nrow(s_r3) == 6, !anyNA(s_r3))

S_R3_FOOTNOTE <- paste(
  "Outcomes were simulated 200 times per outcome–pollutant pair from a spatial GAM",
  "with the primary covariates and no pollutant term, then refitted with the",
  "pollutant added. Mean and central 95% range of the AME per IQR across",
  "simulations; significant: pollutant p < 0.05 (expected 5% if the model were",
  "unbiased). Primary AME from the spatial (BYM2) model (Table 3).", GAM_NOTE,
  "AME, average marginal effect; CrI, credible interval; GAM, generalized additive",
  "model; IQR, interquartile range."
)

ft_s_r3 <- flextable(s_r3) |>
  merge_v(j = "Outcome") |>
  valign(j = "Outcome", valign = "top") |>
  style_table(S_R3_FOOTNOTE, WIDTH[["landscape"]])

# S-R4: BYM2 with 6-nearest neighbours vs queen contiguity (13b, 12)
# The reported kNN fit is the last fit of 13b's rerun ladder.
bym2_params <- read_csv(path_table("bym2_parameters_primary.csv"), show_col_types = FALSE) |>
  mutate(outcome   = str_extract(model, "^[a-z]+"),
         pollutant = str_remove(model, "^[a-z]+_"))

parse_cri <- function(x) {
  m <- str_match(x, "^(-?[0-9.]+) \\[(-?[0-9.]+), (-?[0-9.]+)\\]$")
  stopifnot(!anyNA(m))
  tibble(median = as.numeric(m[, 2]), q025 = as.numeric(m[, 3]), q975 = as.numeric(m[, 4]))
}

knn <- read_csv(path_table("knn6_sensitivity.csv"), show_col_types = FALSE) |>
  left_join(read_csv(path_table("knn6_diagnostics.csv"), show_col_types = FALSE) |>
              select(fit_id, iter, min_ess_bulk, min_ess_tail, divergences),
            by = "fit_id") |>
  left_join(primary_ame, by = c("outcome", "pollutant")) |>
  left_join(bym2_params |> select(outcome, pollutant, rho_queen = rho_median),
            by = c("outcome", "pollutant")) |>
  order_pairs()

s_r4 <- knn |>
  transmute(Outcome                    = lab_outcome(outcome),
            Pollutant                  = lab_pollutant(pollutant, S_POLLUTANT_LABELS),
            `Queen AME\n(95% CrI)`     = primary_ame,
            `6-NN AME\n(95% CrI)`      = fmt_cri(ame_median, ame_q025, ame_q975),
            `ρ, queen`                 = fmt_num(rho_queen),
            `ρ, 6-NN`                  = fmt_num(rho),
            `Max\nR-hat`               = fmt_num(max_rhat, 3),
            `Min bulk\nESS`            = fmt_int(min_ess_bulk),
            `Min tail\nESS`            = fmt_int(min_ess_tail),
            Divergences                = as.character(divergences),
            Iterations                 = fmt_int(iter))

stopifnot(nrow(s_r4) == 6, !anyNA(s_r4), all(knn$passes_convergence))

S_R4_FOOTNOTE <- paste(
  "Primary spatial (BYM2) models refitted with a symmetric 6-nearest-neighbour",
  "graph of projected tract interior points (point on surface; EPSG:32118) in place",
  "of queen contiguity; formula, priors",
  "and seed unchanged. AME: change in prevalence (percentage points) per IQR increase",
  "in the pollutant. ρ: posterior median of the BYM2 mixing parameter (share of the",
  "random-effect variance that is spatially structured). Convergence diagnostics are",
  "for the 6-NN fits (4 chains, 3,000 warmup iterations; Iterations is the number per",
  "chain, including warmup); queen diagnostics are in S5 Table. 6-NN, 6 nearest",
  "neighbours; AME, average marginal effect; BYM2, Besag–York–Mollié 2; CrI, credible",
  "interval; ESS, effective sample size; IQR, interquartile range."
)

ft_s_r4 <- flextable(s_r4) |>
  merge_v(j = "Outcome") |>
  valign(j = "Outcome", valign = "top") |>
  style_table(S_R4_FOOTNOTE, WIDTH[["landscape"]], size = 9)

# S-R5: NO2 under alternative urbanicity adjustment (13c)
URBANICITY_LABELS <- c("Primary covariates"        = "All tracts, primary covariates",
                       "Flexible density + county" = "All tracts, flexible density + county",
                       "Nassau only"               = "Nassau only",
                       "Suffolk only"              = "Suffolk only")

s_r5 <- read_csv(path_table("no2_urbanicity.csv"), show_col_types = FALSE) |>
  arrange(factor(outcome, levels = names(OUTCOME_LABELS)),
          factor(model, levels = names(URBANICITY_LABELS))) |>
  transmute(Outcome                    = lab_outcome(outcome),
            Model                      = unname(URBANICITY_LABELS[model]),
            Tracts                     = as.character(n),
            `NO₂ AME\n(95% CI)`        = fmt_cri(ame_median, ame_q025, ame_q975))

stopifnot(nrow(s_r5) == 12, !anyNA(s_r5))

S_R5_FOOTNOTE <- paste(
  "Spatial GAMs for NO₂. Primary covariates: as in the primary models, with a",
  "spatial smooth (k = 100). Flexible density + county: log population density",
  "entered as a smooth term instead of linearly, plus a county indicator. Nassau",
  "only and Suffolk only: each county fitted separately (smooth k = 40 and 60).",
  "AME: change in prevalence (percentage points) per IQR increase in NO₂ (3.93",
  "ppb, the full-sample IQR in every model).", GAM_NOTE,
  "AME, average marginal effect; CI, 95% interval; GAM, generalized additive model;",
  "IQR, interquartile range."
)

ft_s_r5 <- flextable(s_r5) |>
  merge_v(j = "Outcome") |>
  valign(j = "Outcome", valign = "top") |>
  style_table(S_R5_FOOTNOTE, WIDTH[["portrait"]])

# S-R6: simulated power (13d)
power <- read_csv(path_table("power_spatial_sim.csv"), show_col_types = FALSE)

# Signed power (13d): p < 0.05 and an estimate of the simulated sign
stopifnot("power_signed" %in% names(power))

power_mde <- power |>
  group_by(outcome, pollutant) |>
  summarise(mde = if (any(power_signed >= 0.8)) sprintf("%.2f", min(ame_target_pp[power_signed >= 0.8]))
                  else sprintf("Not reached at %.2f", max(ame_target_pp)),
            .groups = "drop")

s_r6 <- power |>
  mutate(target = sprintf("%.2f", ame_target_pp)) |>
  select(outcome, pollutant, target, power_signed) |>
  pivot_wider(names_from = target, values_from = power_signed) |>
  left_join(power_mde, by = c("outcome", "pollutant")) |>
  order_pairs() |>
  mutate(across(matches("^0\\."), \(x) fmt_num(x))) |>
  transmute(Outcome   = lab_outcome(outcome),
            Pollutant = lab_pollutant(pollutant, S_POLLUTANT_LABELS),
            across(matches("^0\\.")),
            `Smallest AME with\n≥ 80% power` = mde)

stopifnot(nrow(s_r6) == 6, !anyNA(s_r6))

S_R6_FOOTNOTE <- paste(
  "Signed power to detect an association by true AME per IQR (column headers,",
  "percentage points), from 100 simulations per cell: the share of refits with",
  "pollutant p < 0.05 and an estimate in the direction of the simulated effect.",
  "An earlier version counted p < 0.05 in either direction; signed power excludes",
  "wrong-sign detections. Outcomes were simulated from a spatial GAM with the",
  "primary covariates and the pollutant effect added on the logit scale, then",
  "refitted with the same model.", GAM_NOTE,
  "The NO₂ rows for depression and frequent mental distress reflect bias rather",
  "than power: with these outcomes the NO₂ estimate is biased towards negative",
  "values (null simulation, S-R3 Table), so positive simulated effects are pulled",
  "towards zero and detection does not rise steadily with effect size.",
  "AME, average marginal effect; GAM, generalized additive model; IQR, interquartile",
  "range."
)

ft_s_r6 <- flextable(s_r6) |>
  merge_v(j = "Outcome") |>
  valign(j = "Outcome", valign = "top") |>
  style_table(S_R6_FOOTNOTE, WIDTH[["landscape"]])

# S-R7: BYM2 parameters of the primary (queen) models (12)
s_r7 <- bym2_params |>
  mutate(rho_c = parse_cri(rho), sd_c = parse_cri(sdcar), phi_c = parse_cri(precision)) |>
  order_pairs() |>
  transmute(Outcome                      = lab_outcome(outcome),
            Pollutant                    = lab_pollutant(pollutant, S_POLLUTANT_LABELS),
            `ρ\n(95% CrI)`               = fmt_cri(rho_c$median, rho_c$q025, rho_c$q975),
            `Spatial SD\n(95% CrI)`      = fmt_cri(sd_c$median, sd_c$q025, sd_c$q975),
            `φ\n(95% CrI)`               = sprintf("%s (%s, %s)", fmt_int(phi_c$median),
                                                   fmt_int(phi_c$q025), fmt_int(phi_c$q975)))

stopifnot(nrow(s_r7) == 6, !anyNA(s_r7))

S_R7_FOOTNOTE <- paste(
  "Posterior medians (95% CrI) from the primary spatial (BYM2, queen contiguity)",
  "models. ρ: BYM2 mixing parameter, the share of the random-effect variance that is",
  "spatially structured (0, all unstructured; 1, all spatial). Spatial SD: SD of the",
  "combined BYM2 random effect, logit scale. φ: precision of the beta likelihood",
  "(not a BYM2 parameter; larger values mean less residual variation). BYM2,",
  "Besag–York–Mollié 2; CrI, credible interval; SD, standard deviation."
)

ft_s_r7 <- flextable(s_r7) |>
  merge_v(j = "Outcome") |>
  valign(j = "Outcome", valign = "top") |>
  style_table(S_R7_FOOTNOTE, WIDTH[["portrait"]])

# ---- Write tables ----
# Each table is its own section, closed by body_end_block_section() with its
# page layout; the last one becomes the document's default section, so no
# blank page follows it. A character element in content is a sub-heading.
TABLES <- list(
  list(title = "Table 1. Census tract exclusions.",
       content = list(ft_table1), layout = PORTRAIT),
  list(title = "Table 2. Tract characteristics, overall and by county.",
       content = list(ft_table2), layout = LANDSCAPE),
  list(title = "Table 3. Primary results",
       content = list(ft_table3), layout = LANDSCAPE),
  list(title = "S1 Table. Sensitivity analyses",
       content = list(ft_s1), layout = PORTRAIT),
  list(title = "S2 Table. Smoking coefficient in the surveillance models",
       content = list(ft_s2), layout = PORTRAIT),
  list(title = "S3 Table. Pollutant × deprivation interactions",
       content = list(ft_s3), layout = LANDSCAPE),
  list(title = "S4 Table. Residual spatial autocorrelation and model comparison",
       content = list(ft_s4), layout = LANDSCAPE),
  list(title = "S5 Table. Convergence diagnostics",
       content = list(ft_s5), layout = LANDSCAPE),
  list(title = "S6 Table. Prior distributions",
       content = list(ft_s6), layout = PORTRAIT),
  list(title = "S7 Table. E-values and PLACES smoothing check",
       content = list("A. E-values for the primary associations", ft_s7a,
                      "B. PLACES smoothing check", ft_s7b),
       layout = PORTRAIT),
  list(title = "S8 Table. Tests of the conditional independencies implied by the causal diagrams",
       content = list("A. Mental health diagram", ft_s8a,
                      "B. Cancer diagram", ft_s8b),
       layout = PORTRAIT),
  list(title = "S-R1 Table. Variation in tract pollutant levels explained by location",
       content = list(ft_s_r1), layout = PORTRAIT),
  list(title = "S-R2 Table. Spatial confounding check: non-spatial, spatial GAM and spatial+ estimates",
       content = list(ft_s_r2), layout = LANDSCAPE),
  list(title = "S-R3 Table. Estimates under a true null effect",
       content = list(ft_s_r3), layout = LANDSCAPE),
  list(title = "S-R4 Table. Primary spatial models with queen contiguity and 6 nearest neighbours",
       content = list(ft_s_r4), layout = LANDSCAPE),
  list(title = "S-R5 Table. NO₂ associations under alternative urbanicity adjustment",
       content = list(ft_s_r5), layout = PORTRAIT),
  list(title = "S-R6 Table. Simulated signed power by true effect size",
       content = list(ft_s_r6), layout = LANDSCAPE),
  list(title = "S-R7 Table. BYM2 parameters of the primary spatial models",
       content = list(ft_s_r7), layout = PORTRAIT)
)

doc <- read_docx()
for (i in seq_along(TABLES)) {
  tab <- TABLES[[i]]
  doc <- body_add_fpar(doc, table_title(tab$title))
  for (x in tab$content) {
    doc <- if (is.character(x)) {
      doc |> body_add_par("") |> body_add_fpar(table_title(x))
    } else {
      body_add_flextable(doc, x)
    }
  }
  doc <- if (i < length(TABLES)) {
    body_end_block_section(doc, block_section(tab$layout))
  } else {
    body_set_default_section(doc, tab$layout)
  }
}

print(doc, target = path_manuscript("tables_v2.docx"))

# ---- S1 File: data dictionary and data sources ----
# A separate document, landscape throughout, in the same table style.
s1f_a <- tribble(
  ~`Variable (code name)`, ~Description, ~Source, ~Year, ~`Units and transformation`, ~Role,
  "cancer_prop", "Cancer prevalence (excluding skin cancer), adults",
    "CDC PLACES (CANCER)", "2019", "Proportion (% ÷ 100)", "Outcome",
  "depression_prop", "Depression prevalence, adults",
    "CDC PLACES (DEPRESSION)", "2019", "Proportion", "Outcome",
  "fmd_prop", "Frequent mental distress prevalence, adults",
    "CDC PLACES (MHLTH)", "2019", "Proportion", "Outcome",
  "pm25", "Annual mean PM2.5",
    "CACES", "2015–2019 mean", "µg/m³, unscaled", "Exposure",
  "no2", "Annual mean NO2",
    "CACES", "2015–2019 mean", "ppb, unscaled", "Exposure",
  "density", "Population density",
    "ACS total population ÷ tract land area (2019 cartographic boundary files, 2010 tract definitions)",
    "2015–2019", "People/km²; log-transformed, standardized", "Covariate",
  "deprivation_index", "Neighborhood deprivation index (Yost)",
    "ACS; first principal component of six inputs (Part B)",
    "2015–2019", "Index; standardized", "Covariate and effect modifier",
  "pct_nh_black", "% non-Hispanic Black",
    "ACS", "2015–2019", "%; standardized", "Covariate",
  "pct_hispanic", "% Hispanic",
    "ACS", "2015–2019", "%; standardized", "Covariate",
  "pct_age65", "% aged 65 and older",
    "ACS", "2015–2019", "%; standardized", "Covariate",
  "pct_uninsured", "% of civilian non-institutionalized population without health insurance",
    "ACS", "2015–2019", "%; standardized", "Covariate",
  "csmoking", "Current smoking prevalence",
    "CDC PLACES (CSMOKING)", "2019", "%; standardized", "Sensitivity analyses only",
  "checkup", "Routine checkup in past year",
    "CDC PLACES (CHECKUP)", "2019", "%; standardized", "Surveillance check",
  "colon_screen", "Colorectal cancer screening, ages 50–75",
    "CDC PLACES (COLON_SCREEN)", "2018", "%; standardized", "Surveillance check",
  "mammouse", "Mammography, women 50–74",
    "CDC PLACES (MAMMOUSE)", "2018", "%; standardized", "Surveillance check",
  "geoid", "Census tract identifier",
    "U.S. Census Bureau", "2010 tract vintage", "11-character code", "Identifier"
)

s1f_b <- tribble(
  ~Variable, ~`ACS table`, ~`Numerator lines`, ~`Denominator line`,
  "% non-Hispanic Black", "B03002", "004", "001",
  "% Hispanic", "B03002", "012", "001",
  "% aged 65+", "B01001", "020–025 (male), 044–049 (female)", "001",
  "% uninsured", "B27001",
    "“No health insurance” lines for each sex and age group (005, 008 … 057)",
    "001 (civilian non-institutionalized)",
  "% below 150% of poverty", "C17002", "002–005", "001",
  "% blue-collar employment", "C24010", "030, 034 (male); 066, 070 (female)",
    "001 (civilian employed, 16+)",
  "% unemployed", "B23025", "005", "003 (civilian labor force)",
  "Education index", "B15003",
    paste("002–025, grouped as less than high school (002–016), high school/GED",
          "(017–018), some college/associate’s (019–021), bachelor’s (022), graduate",
          "or professional (023–025); group shares weighted 10, 12, 14, 16 and 18",
          "years and summed"),
    "001 (population 25+)",
  "Median household income", "B19013", "001", "—",
  "Median home value", "B25077", "001", "—",
  "Total population", "B01003", "001", "—",
  "Group quarters population (exclusions)", "B26001", "001", "—"
)

S1F_B_FOOTNOTE <- paste(
  "Deprivation index inputs: log median household income, log median home value,",
  "% below 150% of poverty, education index, % blue-collar employment, % unemployed.",
  "Median gross rent (B25064) was excluded because 10.7% of tracts were missing it."
)

S1F_C <- c(
  paste("CDC PLACES, 2021 release (2019 BRFSS; 2018 for the screening measures):",
        "model-based small-area estimates; publicly available from CDC."),
  paste("CACES (Kim et al., 2020; Lu et al., 2025): empirical model estimates of",
        "annual tract-level pollutant concentrations; publicly available."),
  paste("American Community Survey 2015–2019 5-year estimates, accessed with",
        "tidycensus; publicly available."),
  paste("Census cartographic boundary files (2010 for neighbor definitions; 2019",
        "for land area), accessed with tigris."),
  paste("County cancer incidence: New York State Cancer Registry public-use data",
        "(NYSPACED), accessed through SEER*Stat under its public-use data agreement;",
        "not redistributed."),
  "County cancer mortality: CDC WONDER; publicly available."
)

ft_s1f_a <- flextable(s1f_a) |>
  style_table(NULL, WIDTH[["landscape"]],
              widths = c(1.3, 2.0, 2.2, 0.9, 1.6, 1.0), n_text = 6)
ft_s1f_b <- flextable(s1f_b) |>
  style_table(S1F_B_FOOTNOTE, WIDTH[["landscape"]],
              widths = c(1.8, 0.8, 4.4, 2.0), n_text = 4)

s1f_text <- fp_text_lite(font.family = "Times New Roman", font.size = 10)

s1_file <- read_docx() |>
  body_add_fpar(table_title("S1 File. Data dictionary and data sources")) |>
  body_add_par("") |>
  body_add_fpar(table_title("A. Analysis variables")) |>
  body_add_flextable(ft_s1f_a) |>
  body_add_par("") |>
  body_add_fpar(table_title(
    "B. ACS table codes (ACS 2015–2019 5-year estimates; estimate columns only)")) |>
  body_add_flextable(ft_s1f_b) |>
  body_add_par("") |>
  body_add_fpar(table_title("C. Data sources and access"))
for (x in S1F_C) {
  s1_file <- body_add_fpar(s1_file, fpar(ftext(x, s1f_text),
                                         fp_p = fp_par(padding.bottom = 6)))
}
s1_file <- body_set_default_section(s1_file, LANDSCAPE)

print(s1_file, target = path_manuscript("s1_file_data_dictionary.docx"))

# ---- Figure 1: forest plot ----
MODEL_LABELS <- c(spatial = "Spatial (BYM2)", nonspatial = "Non-spatial")

forest <- primary |>
  select(outcome, pollutant,
         spatial_median    = ame_median,    spatial_q025    = ame_q025,
         spatial_q975      = ame_q975,
         nonspatial_median = ns_ame_median, nonspatial_q025 = ns_ame_q025,
         nonspatial_q975   = ns_ame_q975) |>
  pivot_longer(-c(outcome, pollutant),
               names_to = c("model", ".value"), names_sep = "_") |>
  mutate(model   = factor(model, levels = names(MODEL_LABELS), labels = MODEL_LABELS),
         outcome = factor(lab_outcome(outcome), levels = OUTCOME_LABELS),
         # PM2.5 on the upper row; spatial just above, non-spatial just below
         y       = if_else(pollutant == "pm25", 2, 1) +
                   if_else(model == MODEL_LABELS[["spatial"]], 0.15, -0.15))

figure1 <- ggplot(forest, aes(x = median, y = y, colour = model, shape = model)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_linerange(aes(xmin = q025, xmax = q975), linewidth = 0.6) +
  geom_point(size = 2.5) +
  facet_grid(outcome ~ ., switch = "y") +
  scale_x_continuous(breaks = scales::breaks_width(0.1),
                     labels = scales::label_number(accuracy = 0.1,
                                                   style_negative = "minus")) +
  scale_y_continuous(breaks = c(1, 2), labels = POLLUTANT_LABELS[c("no2", "pm25")],
                     limits = c(0.5, 2.5)) +
  # Spatial in navy, non-spatial in orange (the descriptive-layer palette)
  scale_colour_manual(values = unname(youshi_cols[c("navy", "orange")])) +
  scale_shape_manual(values = c(16, 17)) +
  labs(x = "Change in prevalence (percentage points) per IQR increase",
       y = NULL, colour = "Model", shape = "Model") +
  common_theme +
  # Axis and legend titles at the axis-text size (rel(0.8) of base_size)
  theme(strip.placement   = "outside",
        strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold"),
        axis.title        = element_text(size = rel(0.8)),
        legend.title      = element_text(size = rel(0.8)))

ggsave(path_manuscript("figure4_forest.tiff"), figure1, device = agg_tiff,
       width = 7.5, height = 5, units = "in", dpi = 300, compression = "lzw")
ggsave(path_manuscript("figure4_forest.png"), figure1, device = agg_png,
       width = 7.5, height = 5, units = "in", dpi = 300)

# ---- S1 and S2 Figs: causal diagrams ----
library(dagitty)
library(ggdag)

# dag_mh and dag_cancer from the DAG definitions section of 05b only;
# the rest of 05b runs the conditional independence tests and writes CSVs.
lines_05b <- readLines(here("R", "05b_dags.R"))
dag_start <- grep("^# ---- DAG definitions", lines_05b)
dag_end   <- grep("^# ---- Adjustment sets", lines_05b) - 1
stopifnot(length(dag_start) == 1, length(dag_end) == 1)
eval(parse(text = lines_05b[dag_start:dag_end]), envir = globalenv())
stopifnot(inherits(dag_mh, "dagitty"), inherits(dag_cancer, "dagitty"))

# Node labels and styles. Minimal adjustment set: density, deprivation, race;
# added covariates: age 65+ and uninsured (06b COVARS_SPATIAL).
DAG_NODES <- tribble(
  ~name,               ~label,                                ~type,
  "air_pollution",     "Air pollution\n(PM2.5, NO2)",         "exposure",
  "places_estimate",   "PLACES estimate\n(depression, FMD)",  "outcome",
  "cancer_recorded",   "PLACES estimate\n(cancer)",           "outcome",
  "density",           "Population\ndensity",                 "minimal",
  "deprivation",       "Area\ndeprivation",                   "minimal",
  "race",              "Racial/ethnic\ncomposition",          "minimal",
  "age_65plus",        "% aged 65+",                          "added",
  "uninsured",         "% uninsured",                         "added",
  "smoking",           "Smoking",                             "measured",
  "mental_health",     "Mental health\n(true prevalence)",    "unmeasured",
  "cancer",            "Cancer\n(true prevalence)",           "unmeasured",
  "industrialization", "Industrial\nactivity",                "unmeasured",
  "mh_utilization",    "Mental health\ncare use",             "unmeasured",
  "hc_utilization",    "Health care\nuse",                    "unmeasured",
  "crime",             "Crime",                               "unmeasured",
  "noise",             "Noise",                               "unmeasured",
  "green_space",       "Green space",                         "unmeasured",
  "marital_status",    "Marital\nstatus",                     "unmeasured",
  "phone_use",         "Phone use",                           "unmeasured",
  "binge_alcohol",     "Binge\ndrinking",                     "unmeasured"
)

NODE_STYLES <- tribble(
  ~type,        ~legend,                       ~fill,                       ~linetype, ~text_col,
  "exposure",   "Exposure",                    youshi_cols[["navy"]],       "solid",   "white",
  "outcome",    "Outcome",                     youshi_cols[["orange"]],     "solid",   "white",
  "minimal",    "Minimal adjustment set",      "#A9BFCE",                   "solid",   "black",
  "added",      "Added covariates",            "#E2EAF0",                   "solid",   "black",
  "measured",   "Measured, not adjusted for",  "white",                     "solid",   "black",
  "unmeasured", "Unmeasured",                  "white",                     "dashed",  "grey40"
)

# Fixed coordinates (05b stores none). Exposure, true prevalence and the
# PLACES estimate on y = 0; measured covariates staggered above; unmeasured
# variables in rows above and below. Nodes shared by both DAGs sit in the
# same place in both.
DAG_XY_SHARED <- tribble(
  ~name,               ~x,   ~y,
  "air_pollution",      0,    0,
  "density",            0,    3.4,
  "race",               2.6,  2.2,
  "deprivation",        5.2,  3.4,
  "age_65plus",         7.4,  2.2,
  "uninsured",         10.8,  3.4,
  "industrialization",  2.2,  5.2
)

DAG_XY_MH <- bind_rows(DAG_XY_SHARED, tribble(
  ~name,               ~x,   ~y,
  "mental_health",      7.2,  0,
  "places_estimate",   11.6,  0,
  "mh_utilization",    10.4,  5.2,
  # Crime left of green space, so density -> crime runs straight and clear
  # of green space; at least 0.3 units between neighbouring boxes
  "noise",              2.4, -2.0,
  "crime",              3.8, -2.4,
  "green_space",        5.8, -2.4,
  "marital_status",     8.6, -2.4,
  "phone_use",         10.6, -2.4,
  # Collider: arrows from deprivation, age 65+ and mental health converge
  # on it from the left, clear of the PLACES estimate below
  "smoking",           12.4,  2.0
))

DAG_XY_CANCER <- bind_rows(DAG_XY_SHARED, tribble(
  ~name,               ~x,   ~y,
  "cancer",             7.2,  0,
  "cancer_recorded",   11.6,  0,
  # Between the covariate row and the outcome row, so the arrows from
  # deprivation, race, age 65+ and uninsured stay clear of the cancer box
  "hc_utilization",    12.2,  1.2,
  "smoking",            2.4, -2.4,
  "binge_alcohol",      4.6, -2.4
))

# Edges drawn as arcs because a straight line would cross another node.
# Positive curvature bends to the right of the direction of the arrow.
DAG_CURVED <- tribble(
  ~from,         ~to,               ~curvature,
  "deprivation", "air_pollution",   -0.5,
  "race",        "mh_utilization",   0.25,
  "density",     "green_space",      0.2,
  "deprivation", "hc_utilization",  -0.15    # cancer DAG: clears % aged 65+
)

# Arrows aim at the target's centre, or at this offset from it, so that
# arrowheads entering the same node do not overlap. Per DAG, because
# deprivation -> smoking and age 65+ -> smoking are in both.
DAG_ANCHORS_MH <- tribble(
  ~from,           ~to,       ~dx,  ~dy,
  "deprivation",   "smoking",  0,    0.3,    # enters the top edge
  "mental_health", "smoking",  0,   -0.3     # enters the bottom edge
)

DAG_FIG_WIDTH <- 7.5            # inches
DAG_TEXT_PT   <- 9.6            # Figure 1 axis text: rel(0.8) of base_size 12
DAG_XLIM      <- c(-1.6, 14.0)  # shared, so boxes are the same size in both figures

draw_dag <- function(dag, xy, anchors = NULL) {
  stopifnot(setequal(names(dag), xy$name),
            all(xy$name %in% DAG_NODES$name),
            # Room for half a box either side within the shared x range
            min(xy$x) - 1 >= DAG_XLIM[1], max(xy$x) + 1 <= DAG_XLIM[2])

  # Box sizes in data units, from the label text at the printed size
  xlim    <- DAG_XLIM
  in_unit <- DAG_FIG_WIDTH / diff(xlim)
  char_in <- 0.55 * DAG_TEXT_PT / 72
  line_in <- 1.25 * DAG_TEXT_PT / 72
  nodes <- xy |>
    left_join(DAG_NODES, by = "name") |>
    left_join(NODE_STYLES, by = "type") |>
    mutate(n_chars = map_int(str_split(label, "\n"), \(l) max(nchar(l))),
           n_lines = str_count(label, "\n") + 1,
           w = (n_chars * char_in + 0.16) / in_unit,
           h = (n_lines * line_in + 0.12) / in_unit,
           legend = factor(legend, levels = NODE_STYLES$legend))

  # Point where the line from (px, py) towards (ax, ay) enters the box
  # centred at (cx, cy)
  box_entry <- function(px, py, ax, ay, cx, cy, hw, hh) {
    dx <- ax - px
    dy <- ay - py
    tx <- case_when(dx > 0 ~ (cx - hw - px) / dx, dx < 0 ~ (cx + hw - px) / dx, TRUE ~ -Inf)
    ty <- case_when(dy > 0 ~ (cy - hh - py) / dy, dy < 0 ~ (cy + hh - py) / dy, TRUE ~ -Inf)
    t  <- pmax(tx, ty)
    list(x = px + t * dx, y = py + t * dy)
  }

  # Edge list from ggdag (its automatic layout is ignored). Each arrow runs
  # from the source centre towards the target's anchor and is cut to start
  # and end just outside the two boxes.
  gap <- 0.06
  if (is.null(anchors)) anchors <- tibble(from = character(), to = character(),
                                          dx = numeric(), dy = numeric())
  edges <- tidy_dagitty(dag) |>
    as_tibble() |>
    filter(!is.na(to)) |>
    select(from = name, to) |>
    left_join(nodes |> select(from = name, x0 = x, y0 = y, w0 = w, h0 = h), by = "from") |>
    left_join(nodes |> select(to = name, x1 = x, y1 = y, w1 = w, h1 = h), by = "to") |>
    left_join(anchors, by = c("from", "to")) |>
    mutate(ax = x1 + coalesce(dx, 0), ay = y1 + coalesce(dy, 0)) |>
    left_join(DAG_CURVED, by = c("from", "to"))

  start <- with(edges, box_entry(ax, ay, x0, y0, x0, y0, w0 / 2 + gap, h0 / 2 + gap))
  end   <- with(edges, box_entry(x0, y0, ax, ay, x1, y1, w1 / 2 + gap, h1 / 2 + gap))
  edges <- edges |> mutate(xs = start$x, ys = start$y, xe = end$x, ye = end$y)

  # Points along an arrow. Curves are approximated by a quadratic Bezier with
  # the bulge geom_curve() draws: curvature x half the chord, to the right of
  # the direction of travel for positive curvature.
  arrow_path <- function(xs, ys, xe, ye, curvature, n = 200) {
    t <- seq(0, 1, length.out = n)
    if (is.na(curvature)) {
      return(list(x = xs + t * (xe - xs), y = ys + t * (ye - ys)))
    }
    # Control point at twice the bulge from the chord's midpoint
    qx  <- (xs + xe) / 2 + curvature * (ye - ys)
    qy  <- (ys + ye) / 2 - curvature * (xe - xs)
    list(x = (1 - t)^2 * xs + 2 * t * (1 - t) * qx + t^2 * xe,
         y = (1 - t)^2 * ys + 2 * t * (1 - t) * qy + t^2 * ye)
  }

  # Report arrows, straight or curved, that pass through a third node's box,
  # so the coordinates, DAG_CURVED or the anchors can be adjusted
  for (i in seq_len(nrow(edges))) {
    e   <- edges[i, ]
    pts <- arrow_path(e$xs, e$ys, e$xe, e$ye, e$curvature)
    hit <- nodes |>
      filter(!name %in% c(e$from, e$to)) |>
      filter(pmap_lgl(list(x, y, w, h), \(cx, cy, cw, ch)
               any(abs(pts$x - cx) < cw / 2 & abs(pts$y - cy) < ch / 2)))
    if (nrow(hit) > 0) {
      message(sprintf("DAG edge %s -> %s crosses: %s", e$from, e$to,
                      paste(hit$name, collapse = ", ")))
    }
  }

  arrow_head <- arrow(length = unit(2.2, "mm"), type = "closed")
  straight   <- filter(edges, is.na(curvature))
  curved     <- filter(edges, !is.na(curvature))

  p <- ggplot() +
    geom_segment(data = straight, aes(x = xs, y = ys, xend = xe, yend = ye),
                 colour = "grey30", linewidth = 0.45, arrow = arrow_head)
  # geom_curve() takes one curvature per layer
  for (k in seq_len(nrow(curved))) {
    p <- p + geom_curve(data = curved[k, ], aes(x = xs, y = ys, xend = xe, yend = ye),
                        curvature = curved$curvature[k], colour = "grey30",
                        linewidth = 0.45, arrow = arrow_head)
  }

  p +
    geom_tile(data = nodes,
              aes(x = x, y = y, width = w, height = h, fill = legend, linetype = legend),
              colour = "grey25", linewidth = 0.4) +
    geom_text(data = nodes, aes(x = x, y = y, label = label, colour = text_col),
              size = DAG_TEXT_PT / .pt, lineheight = 0.95) +
    scale_fill_manual(values = setNames(NODE_STYLES$fill, NODE_STYLES$legend),
                      drop = FALSE, name = NULL) +
    scale_linetype_manual(values = setNames(NODE_STYLES$linetype, NODE_STYLES$legend),
                          drop = FALSE, name = NULL) +
    scale_colour_identity() +
    coord_fixed(xlim = xlim, ylim = range(xy$y) + c(-1.2, 1.2), expand = FALSE,
                clip = "off") +
    theme_dag(base_size = 12) +
    theme(legend.position = "bottom",
          legend.text     = element_text(size = rel(0.8)),
          plot.margin     = margin(12, 14, 12, 10)) +
    # Identical guides for fill and linetype merge into one legend
    guides(fill     = guide_legend(nrow = 2, byrow = TRUE),
           linetype = guide_legend(nrow = 2, byrow = TRUE))
}

save_dag <- function(p, xy, file) {
  # Height follows the fixed aspect ratio, plus room for the legend
  ylim   <- range(xy$y) + c(-1.2, 1.2)
  height <- DAG_FIG_WIDTH * diff(ylim) / diff(DAG_XLIM) + 0.9
  ggsave(path_manuscript(paste0(file, ".tiff")), p, device = agg_tiff,
         width = DAG_FIG_WIDTH, height = height, units = "in", dpi = 300,
         compression = "lzw")
  ggsave(path_manuscript(paste0(file, ".png")), p, device = agg_png,
         width = DAG_FIG_WIDTH, height = height, units = "in", dpi = 300)
}

save_dag(draw_dag(dag_mh, DAG_XY_MH, DAG_ANCHORS_MH), DAG_XY_MH, "s1_fig_dag_mental_health")
save_dag(draw_dag(dag_cancer, DAG_XY_CANCER), DAG_XY_CANCER, "s2_fig_dag_cancer")

# ---- Supporting information document ----
# S1-S8 Tables, S1-S2 Figs and S1 File in one document, each item starting on
# a new page with its caption above it: bold label, plain title, Times New
# Roman 12 pt. Tables are the objects written to tables_v2.docx, set to
# single-spaced here, at 10 pt except S3 (9 pt, as in tables_v2.docx; S5 is
# 9 pt there and 10 pt here); figures
# are the PNGs saved above; S1 File is rebuilt from the objects written to
# s1_file_data_dictionary.docx.
si_caption <- function(label, title) {
  fpar(ftext(label, fp_text_lite(bold = TRUE, font.family = "Times New Roman",
                                 font.size = 12)),
       ftext(paste0(" ", title), fp_text_lite(font.family = "Times New Roman",
                                              font.size = 12)))
}
# Sub-headings such as "A. Mental health diagram": letter in bold
si_subheading <- function(text) {
  si_caption(str_extract(text, "^[A-Z]\\."), str_remove(text, "^[A-Z]\\. "))
}
si_table <- function(ft, size = 10) {
  ft |> fontsize(size = size, part = "all") |> line_spacing(space = 1, part = "all")
}

SI_ITEMS <- list(
  list(label = "S1 Table.", layout = PORTRAIT, content = list(ft_s1),
       title = "Sensitivity analyses: pollutant associations under each sensitivity specification, compared with the primary estimates."),
  list(label = "S2 Table.", layout = PORTRAIT, content = list(ft_s2),
       title = "Surveillance check: smoking coefficient in cancer models with and without detection measures."),
  list(label = "S3 Table.", layout = LANDSCAPE, content = list(ft_s3), size = 9,
       title = "Effect modification by deprivation: interaction coefficients and conditional effects."),
  list(label = "S4 Table.", layout = LANDSCAPE, content = list(ft_s4),
       title = "Model checks: residual Moran’s I and out-of-sample model comparison."),
  list(label = "S5 Table.", layout = LANDSCAPE, content = list(ft_s5),
       title = "Convergence diagnostics for all fitted models."),
  list(label = "S6 Table.", layout = PORTRAIT, content = list(ft_s6),
       title = "Prior distributions."),
  list(label = "S7 Table.", layout = PORTRAIT,
       content = list("A. E-values for the primary associations", ft_s7a,
                      "B. PLACES smoothing check", ft_s7b),
       title = "E-values and PLACES smoothing check."),
  list(label = "S8 Table.", layout = PORTRAIT,
       content = list("A. Mental health diagram", ft_s8a,
                      "B. Cancer diagram", ft_s8b),
       title = "DAG implied-independence tests."),
  list(label = "S-R1 Table.", layout = PORTRAIT, content = list(ft_s_r1),
       title = "Spatial structure of the exposures: variation in tract pollutant levels explained by location."),
  list(label = "S-R2 Table.", layout = LANDSCAPE, content = list(ft_s_r2),
       title = "Spatial confounding check: non-spatial, spatial GAM and spatial+ estimates at three smooth dimensions."),
  list(label = "S-R3 Table.", layout = LANDSCAPE, content = list(ft_s_r3),
       title = "Null simulation: pollutant estimates from the spatial model when the true effect is zero."),
  list(label = "S-R4 Table.", layout = LANDSCAPE, content = list(ft_s_r4), size = 9,
       title = "Neighbour definition: primary spatial models with queen contiguity and 6 nearest neighbours."),
  list(label = "S-R5 Table.", layout = PORTRAIT, content = list(ft_s_r5),
       title = "Urbanicity: NO₂ associations with flexible density and county adjustment, and within each county."),
  list(label = "S-R6 Table.", layout = LANDSCAPE, content = list(ft_s_r6),
       title = "Simulation-based signed power by true effect size."),
  list(label = "S-R7 Table.", layout = PORTRAIT, content = list(ft_s_r7),
       title = "BYM2 parameters of the primary spatial models."),
  list(label = "S1 Fig.", layout = PORTRAIT,
       content = list(external_img(path_manuscript("s1_fig_dag_mental_health.png"))),
       title = "Causal diagram for the mental health outcomes."),
  list(label = "S2 Fig.", layout = PORTRAIT,
       content = list(external_img(path_manuscript("s2_fig_dag_cancer.png"))),
       title = "Causal diagram for cancer."),
  list(label = "S1 File.", layout = LANDSCAPE,
       content = c(list("A. Analysis variables", ft_s1f_a,
                        "B. ACS table codes (ACS 2015–2019 5-year estimates; estimate columns only)",
                        ft_s1f_b, "C. Data sources and access"),
                   map(S1F_C, \(x) fpar(ftext(x, s1f_text),
                                        fp_p = fp_par(padding.bottom = 6)))),
       title = "Data dictionary, ACS table codes and data sources.")
)

# Figures at 6.5 in wide, keeping the PNG's aspect ratio (width and height
# are big-endian integers at bytes 17-24 of the PNG header)
si_add_img <- function(doc, img) {
  con <- file(as.character(img), "rb")
  header <- readBin(con, "raw", 24)
  close(con)
  px <- readBin(header[17:24], "integer", n = 2, size = 4, endian = "big")
  body_add_img(doc, src = as.character(img), width = 6.5, height = 6.5 * px[2] / px[1])
}

si <- read_docx()
for (i in seq_along(SI_ITEMS)) {
  item <- SI_ITEMS[[i]]
  si <- body_add_fpar(si, si_caption(item$label, item$title))
  for (x in item$content) {
    si <- if (is.character(x) && inherits(x, "external_img")) {
      si_add_img(si, x)
    } else if (is.character(x)) {
      si |> body_add_par("") |> body_add_fpar(si_subheading(x))
    } else if (inherits(x, "fpar")) {
      body_add_fpar(si, x)
    } else {
      body_add_flextable(si, si_table(x, size = item$size %||% 10))
    }
  }
  si <- if (i < length(SI_ITEMS)) {
    body_end_block_section(si, block_section(item$layout))
  } else {
    body_set_default_section(si, item$layout)
  }
}

print(si, target = path_manuscript("UIH_supporting_information_v2.docx"))
