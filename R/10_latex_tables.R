# ============================================================
# 10_latex_tables.R — Publication-ready LaTeX tables
#
# Reads the CSVs written by scripts 04-08 and renders them as
# booktabs LaTeX matching the manuscript's Tables 1-6.
#
# Output: output/tables/all_tables.tex
# ============================================================

source(here::here("R", "00_setup.R"))
library(knitr)
library(kableExtra)

fmt <- function(x, digits = 4) {
  ifelse(is.na(x), "", formatC(x, format = "f", digits = digits))
}

fmt_p <- function(p) {
  ifelse(is.na(p), "",
    ifelse(p < 0.0001, "$< 0.0001$",
      ifelse(p < 0.001, "$< 0.001$", formatC(p, format = "f", digits = 3))))
}

ci <- function(lo, hi, digits = 4) {
  paste0("(", fmt(lo, digits), ", ", fmt(hi, digits), ")")
}

read_table <- function(f) read_csv(path_table(f), show_col_types = FALSE)

tex <- character()
add <- function(x) tex <<- c(tex, x, "")

# ---- Table 1 -----------------------------------------------

t1 <- read_table("table1_tract_flow.csv")
add(kable(t1, format = "latex", booktabs = TRUE, escape = FALSE,
          col.names = c("Stage", "N"), align = c("l", "r"),
          caption = "Tract Exclusion Flow and Per-Outcome Analytic Sample Size") |>
      row_spec(4, bold = TRUE) |>
      footnote(general = "FMD = frequent mental distress.",
               general_title = "Note.", footnote_as_chunk = TRUE, escape = FALSE))

# ---- Table 2 -----------------------------------------------

# Values are already formatted to 2 decimals by 05_descriptives.R
t2 <- read_csv(path_table("table2_sample_characteristics.csv"),
               col_types = cols(.default = col_character())) |>
  mutate(across(-variable, \(x) coalesce(x, ""))) |>
  transmute(Variable = variable,
            `Mean` = overall_mean, `SD` = overall_sd,
            `Mean ` = nassau_mean, `SD ` = nassau_sd,
            `Mean  ` = suffolk_mean, `SD  ` = suffolk_sd)

add(kable(t2, format = "latex", booktabs = TRUE, escape = TRUE, align = c("l", rep("r", 6)),
          caption = "Sample Characteristics of Analytic Tracts, Overall and by County") |>
      add_header_above(c(" " = 1, "Overall" = 2, "Nassau" = 2, "Suffolk" = 2)) |>
      footnote(general = paste("Ozone (O3) was not modeled due to minimal spatial variation.",
                               "Smoking prevalence was used only in sensitivity analyses."),
               general_title = "Note.", footnote_as_chunk = TRUE, escape = FALSE))

# ---- Table 3 -----------------------------------------------

t3 <- read_table("table3_single_pollutant.csv") |>
  transmute(Outcome = outcome, Pollutant = pollutant,
            `$\\beta$` = fmt(coefficient),
            `95\\% CI` = ci(ci_low, ci_high),
            `$p$-value` = fmt_p(p_value))

add(kable(t3, format = "latex", booktabs = TRUE, escape = FALSE,
          align = c("l", "l", "r", "c", "r"),
          caption = "Adjusted Single-Pollutant Beta Regression Results, by Outcome") |>
      footnote(general = paste("Models adjusted for \\\\% age 65+, \\\\% non-Hispanic Black,",
                               "and \\\\% Hispanic; cancer models additionally adjusted for",
                               "smoking prevalence. FMD = frequent mental distress."),
               general_title = "Note.", footnote_as_chunk = TRUE, escape = FALSE))

# ---- Table 4 -----------------------------------------------

t4 <- read_table("table4_multipollutant_vif.csv") |>
  transmute(Outcome = outcome, Pollutant = pollutant,
            `$\\beta$ (single)` = fmt(single_pollutant_coef),
            `$\\beta$ (multi)`  = fmt(multipollutant_coef),
            `$p$ (multi)`       = fmt_p(multipollutant_p),
            VIF = fmt(vif, 2))

add(kable(t4, format = "latex", booktabs = TRUE, escape = FALSE,
          align = c("l", "l", rep("r", 4)),
          caption = "Multipollutant Beta Regression Results and Variance Inflation Factors") |>
      footnote(general = paste("VIF = variance inflation factor; all values $< 5$,",
                               "indicating no meaningful collinearity.",
                               "FMD = frequent mental distress."),
               general_title = "Note.", footnote_as_chunk = TRUE, escape = FALSE))

# ---- Table 5 -----------------------------------------------

t5 <- read_table("table5_uninsured_sensitivity.csv") |>
  transmute(Outcome = outcome, Pollutant = pollutant,
            `$\\beta$ original` = fmt(original_coef),
            `$p$` = fmt_p(original_p),
            `$\\beta$ w/ uninsured` = fmt(with_uninsured_coef),
            `$p$ ` = fmt_p(with_uninsured_p),
            `$\\beta_{unins}$` = fmt(uninsured_coef),
            `$p_{unins}$` = fmt_p(uninsured_p))

add(kable(t5, format = "latex", booktabs = TRUE, escape = FALSE,
          align = c("l", "l", rep("r", 6)),
          caption = paste("Sensitivity of Adjusted Model Pollutant Coefficients to",
                          "Inclusion of Percent Uninsured ($n = 598$)")) |>
      kable_styling(latex_options = "scale_down") |>
      footnote(general = paste("FMD = frequent mental distress."),
               general_title = "Note.", footnote_as_chunk = TRUE, escape = FALSE))

# ---- Table 6 -----------------------------------------------

t6 <- read_table("table6_smoking_sensitivity.csv") |>
  transmute(Pollutant = pollutant,
            `$\\beta$ with smoking` = fmt(with_smoking_coef),
            `$p$` = fmt_p(with_smoking_p),
            `$\\beta$ without smoking` = fmt(without_smoking_coef),
            `$p$ ` = fmt_p(without_smoking_p))

add(kable(t6, format = "latex", booktabs = TRUE, escape = FALSE,
          align = c("l", rep("r", 4)),
          caption = paste("Sensitivity of Cancer Model Pollutant Coefficients to",
                          "Exclusion of Smoking Prevalence")) |>
      footnote(general = paste("Cancer models were refit excluding smoking prevalence",
                               "to assess whether its counterintuitive coefficient was",
                               "distorting pollutant estimates. Both models otherwise",
                               "adjusted for \\\\% age 65+, \\\\% non-Hispanic Black,",
                               "and \\\\% Hispanic."),
               general_title = "Note.", footnote_as_chunk = TRUE, escape = FALSE))

# ---- Write --------------------------------------------------

writeLines(tex, path_table("all_tables.tex"))
message("LaTeX tables written to output/tables/all_tables.tex")
message("Requires in your preamble: \\usepackage{booktabs,threeparttable,graphicx}")
