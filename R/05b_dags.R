# ============================================================
# 05b_dags.R — Causal diagrams for the mental health and cancer models
# Defines the two DAGs, reports their adjustment sets, runs the implied
# conditional independence tests against the data, and draws the figures.
#
# Input:   analytic_final via read_analytic()
#          (density comes from 04_merge_and_deprivation.R)
# Outputs: output/tables/dag_tests_mental_health.csv
#          output/tables/dag_tests_cancer.csv
#          output/figures/dag_mental_health.png
#          output/figures/dag_cancer.png
# ============================================================

library(dagitty)
library(dplyr)
library(ggdag)
library(ggplot2)

source("R/00_setup.R")

analytic_final <- read_analytic()

# ---- DAG definitions ---------------------------------------

dag_mh <- dagitty('dag {
  deprivation -> air_pollution
  deprivation -> smoking
  deprivation -> mh_utilization
  deprivation -> uninsured
  deprivation -> crime
  deprivation -> mental_health
  industrialization -> air_pollution
  industrialization -> deprivation
  race -> mh_utilization
  race -> air_pollution
  race -> deprivation
  race -> uninsured
  age_65plus -> mh_utilization
  age_65plus -> mental_health
  age_65plus -> smoking
  age_65plus -> uninsured
  mh_utilization -> mental_health
  marital_status -> mental_health
  density -> air_pollution
  density -> noise
  density -> green_space
  density -> crime
  density -> age_65plus
  density -> industrialization
  density -> race
  density -> deprivation
  air_pollution -> mental_health
  green_space -> mental_health
  crime -> mental_health
  noise -> mental_health
  uninsured -> mh_utilization
  uninsured -> mental_health
  phone_use -> mental_health
  mental_health -> smoking
  mental_health -> places_estimate

  air_pollution [exposure]
  places_estimate [outcome]
}')

dag_cancer <- dagitty('dag {
  deprivation -> smoking
  deprivation -> binge_alcohol
  deprivation -> hc_utilization
  deprivation -> uninsured
  deprivation -> cancer
  deprivation -> air_pollution
  race -> deprivation
  race -> hc_utilization
  race -> uninsured
  density -> age_65plus
  density -> race
  density -> air_pollution
  density -> industrialization
  density -> deprivation
  industrialization -> air_pollution
  industrialization -> deprivation
  uninsured -> hc_utilization
  age_65plus -> hc_utilization
  age_65plus -> cancer
  age_65plus -> smoking
  age_65plus -> uninsured
  smoking -> cancer
  binge_alcohol -> cancer
  air_pollution -> cancer
  hc_utilization -> cancer_recorded
  cancer -> cancer_recorded

  air_pollution [exposure]
  cancer_recorded [outcome]
}')

# ---- Adjustment sets ---------------------------------------

print(adjustmentSets(dag_mh))
print(adjustmentSets(dag_cancer))

stopifnot(isAdjustmentSet(dag_mh,
  c("density", "deprivation", "race", "age_65plus", "uninsured")))
stopifnot(isAdjustmentSet(dag_cancer,
  c("density", "deprivation", "race", "age_65plus", "uninsured")))

# ---- Implied conditional independence tests ----------------

# Mental health
dag_df_mh <- analytic_final |>
  transmute(
    air_pollution   = pm25,
    deprivation     = deprivation_index,
    density         = density,
    race            = pct_nh_black,
    age_65plus      = pct_age65,
    uninsured       = pct_uninsured,
    places_estimate = depression_crude_prev / 100
  ) |> na.omit()

cis  <- impliedConditionalIndependencies(dag_mh)
keep <- Filter(function(ci) all(c(ci$X, ci$Y, ci$Z) %in% names(dag_df_mh)), cis)
t_mh <- localTests(dag_mh, data = dag_df_mh, tests = keep, type = "cis")
print(t_mh[order(abs(t_mh$estimate), decreasing = TRUE), ])

# Cancer
dag_df_can <- analytic_final |>
  transmute(
    air_pollution   = pm25,
    deprivation     = deprivation_index,
    density         = density,
    race            = pct_nh_black,
    age_65plus      = pct_age65,
    uninsured       = pct_uninsured,
    smoking         = csmoking_crude_prev,
    cancer_recorded = cancer_crude_prev / 100
  ) |> na.omit()

cis2  <- impliedConditionalIndependencies(dag_cancer)
keep2 <- Filter(function(ci) all(c(ci$X, ci$Y, ci$Z) %in% names(dag_df_can)), cis2)
t_can <- localTests(dag_cancer, data = dag_df_can, tests = keep2, type = "cis")
print(t_can[order(abs(t_can$estimate), decreasing = TRUE), ])

write.csv(t_mh,  "output/tables/dag_tests_mental_health.csv")
write.csv(t_can, "output/tables/dag_tests_cancer.csv")

# ---- Figures -----------------------------------------------

# Mental health
p_mh <- ggdag_status(dag_mh, text = FALSE, use_labels = "name",
                     node_size = 10, text_size = 3) +
  theme_dag() +
  labs(title = "Figure 1. Causal diagram — mental health outcomes") +
  theme(legend.position = "bottom")

ggsave("output/figures/dag_mental_health.png", p_mh,
       width = 11, height = 8, dpi = 300)

# Cancer
p_can <- ggdag_status(dag_cancer, text = FALSE, use_labels = "name",
                      node_size = 10, text_size = 3) +
  theme_dag() +
  labs(title = "Figure 2. Causal diagram — cancer outcomes") +
  theme(legend.position = "bottom")

ggsave("output/figures/dag_cancer.png", p_can,
       width = 11, height = 8, dpi = 300)
