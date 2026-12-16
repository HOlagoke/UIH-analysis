# UIH - Descriptive Analysis Pipeline
# Run from the UIH repository root.
#
# Restore package dependencies with renv::restore() before running.
#
# Restricted NYSPACED raw data must be placed locally in:
# data/raw/nyspaced/
#
# Script 01 generates:
# data/clean/desc_incidence_clean.csv
#
# Neither the raw NYSPACED export nor the restricted cleaned
# incidence file should be committed to GitHub.
#
# Historical scripts in archive/ are not part of this pipeline.

local({

  scripts <- c(
    "01_clean_nyspaced_incidence.R",
    "02_clean_cdc_wonder_mortality.R",
    "03_age_standardization.R",
    "04_correct_bladder_counts.R",
    "05_calculate_rates_ci_se.R",
    "06_plot_rates_ci.R",
    "07_integrate_bladder_mi.R",
    "08_weighted_joinpoint.R",
    "09_finalize_joinpoint.R"
  )

  paths <- file.path("R/descriptive", scripts)

  missing <- paths[!file.exists(paths)]

  if (length(missing) > 0) {
    stop(
      "Missing scripts: ",
      paste(missing, collapse = ", ")
    )
  }

  for (i in seq_along(paths)) {

    message("\n========================================")
    message("[", i, "/", length(paths), "] Running: ",
            scripts[i])
    message("========================================")

    source(
      paths[i],
      local = new.env(parent = globalenv()),
      chdir = FALSE
    )

    message("Completed: ", scripts[i])
  }

  message("\n========================================")
  message("Descriptive analysis completed.")
  message("========================================")

})
