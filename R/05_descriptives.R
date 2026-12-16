# ============================================================
# 05_descriptives.R — TABLE 2: Sample characteristics of analytic
# tracts, overall and stratified by county.
#
# Output: output/tables/table2_sample_characteristics.csv
# ============================================================

source(here::here("R", "00_setup.R"))

analytic <- read_analytic()

TABLE2_VARS   <- c(names(VARIABLE_LABELS), "pct_uninsured")
TABLE2_LABELS <- c(VARIABLE_LABELS, pct_uninsured = "% Uninsured")

summarise_vars <- function(df) {
  df |>
    summarise(across(all_of(TABLE2_VARS),
                     list(mean = ~mean(.x, na.rm = TRUE),
                          sd   = ~sd(.x, na.rm = TRUE)),
                     .names = "{.col}__{.fn}"))
}

overall <- analytic |>
  summarise_vars() |>
  pivot_longer(everything(), names_to = c("variable", "stat"), names_sep = "__") |>
  pivot_wider(names_from = stat, values_from = value) |>
  rename(overall_mean = mean, overall_sd = sd)

by_county <- analytic |>
  group_by(county_name) |>
  summarise_vars() |>
  pivot_longer(-county_name, names_to = c("variable", "stat"), names_sep = "__") |>
  pivot_wider(names_from = stat, values_from = value)

table2 <- overall |>
  left_join(by_county |> filter(county_name == "Nassau") |>
              select(variable, nassau_mean = mean, nassau_sd = sd), by = "variable") |>
  left_join(by_county |> filter(county_name == "Suffolk") |>
              select(variable, suffolk_mean = mean, suffolk_sd = sd), by = "variable") |>
  mutate(variable = coalesce(unname(TABLE2_LABELS[variable]), variable))

# Two decimals throughout; values that round to zero print as 0.00, not -0.00
fmt2 <- function(x) {
  ifelse(is.na(x), NA_character_, sprintf("%.2f", if_else(abs(x) < 0.005, 0, x)))
}
table2 <- table2 |> mutate(across(-variable, fmt2))

# Density is skewed, so it is shown as "median (Q1–Q3)" in the mean column,
# with thousands separators; the SD column is left blank for this row.
density_summary <- function(df) {
  q <- quantile(df$density, c(0.5, 0.25, 0.75), names = FALSE)
  q <- formatC(q, format = "f", digits = 0, big.mark = ",")
  sprintf("%s (%s–%s)", q[1], q[2], q[3])
}

table2 <- bind_rows(
  table2,
  tibble(variable     = "Population density (people/km²), median (Q1–Q3)",
         overall_mean = density_summary(analytic),
         overall_sd   = NA_character_,
         nassau_mean  = density_summary(filter(analytic, county_name == "Nassau")),
         nassau_sd    = NA_character_,
         suffolk_mean = density_summary(filter(analytic, county_name == "Suffolk")),
         suffolk_sd   = NA_character_)
)

# Prepend the tract counts row (whole numbers, not formatted to 2 decimals)
tract_counts <- analytic |> count(county_name)

table2 <- bind_rows(
  tibble(variable     = "Number of census tracts",
         overall_mean = as.character(nrow(analytic)),  overall_sd = NA_character_,
         nassau_mean  = as.character(tract_counts$n[tract_counts$county_name == "Nassau"]),
         nassau_sd    = NA_character_,
         suffolk_mean = as.character(tract_counts$n[tract_counts$county_name == "Suffolk"]),
         suffolk_sd   = NA_character_),
  table2
)

print(table2, n = Inf)
write_csv(table2, path_table("table2_sample_characteristics.csv"))