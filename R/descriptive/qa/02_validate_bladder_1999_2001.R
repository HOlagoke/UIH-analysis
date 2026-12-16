# UIH descriptive revisions — Task 1, first pooled block (1999–2001)
# Run from the UIH repository root in RStudio.
# Requires base R only. Does not overwrite existing data or scripts.

path_65_84 <- "Descriptive_data_raw/CDC_bladder_1999_2001_65_84.csv"
path_85plus <- "Descriptive_data_raw/CDC_bladder_1999_2001_85plus.csv"
old_path <- "Descriptive_data_clean/desc_bladder_3yr_65plus_rates.csv"

for (p in c(path_65_84, path_85plus, old_path)) {
  if (!file.exists(p)) stop("Missing file: ", p, "\nCheck the RStudio project folder and filenames.")
}

read_wonder_export <- function(path, age_field, expected_ages, group_label) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  boundary <- which(trimws(lines) %in% c('"---"', '---'))
  if (length(boundary) == 0L) stop("Cannot find the CDC footer boundary in ", path)
  data_lines <- lines[seq_len(boundary[1] - 1L)]
  footer <- paste(lines, collapse = "\n")

  if (!grepl("Year/Month: 1999; 2000; 2001", footer, fixed = TRUE)) {
    stop("The selected years are not exactly 1999, 2000, 2001: ", path)
  }
  if (!grepl("ICD-10 Codes: C67.0", footer, fixed = TRUE)) {
    stop("ICD-10 C67 query was not confirmed in: ", path)
  }
  if (!grepl(paste0("Group By: County; ", group_label), footer, fixed = TRUE)) {
    stop("Unexpected CDC grouping in: ", path)
  }
  if (!grepl("Underlying Cause of Death, 1999-2020", footer, fixed = TRUE)) {
    stop("Unexpected CDC dataset in: ", path)
  }
  if (!grepl("States: Nassau County, NY (36059); Suffolk County, NY (36103)",
             footer, fixed = TRUE)) {
    stop("The required counties were not confirmed in: ", path)
  }

  tab <- read.csv(text = paste(data_lines, collapse = "\n"),
                  check.names = FALSE, colClasses = "character")
  required <- c("County Code", age_field, "Deaths", "Population")
  if (!all(required %in% names(tab))) {
    stop("CDC table is missing a required column: ", path)
  }
  age <- trimws(tab[[age_field]])
  keep <- !is.na(age) & nzchar(age) # Removes CDC Total rows
  tab <- tab[keep, , drop = FALSE]
  age <- trimws(tab[[age_field]])
  age <- sub(" years$", "", age)
  if (!all(age %in% expected_ages)) stop("Unexpected age group(s) in ", path)
  if (!all(tab[["County Code"]] %in% c("36059", "36103"))) {
    stop("Unexpected county in ", path)
  }
  output <- data.frame(
    county_fips = tab[["County Code"]],
    age_group = age,
    deaths_raw = trimws(tab[["Deaths"]]),
    population_raw = trimws(tab[["Population"]]),
    stringsAsFactors = FALSE
  )
  if (anyDuplicated(output[c("county_fips", "age_group")])) {
    stop("Duplicate county-age rows in: ", path)
  }
  output
}

part_a <- read_wonder_export(path_65_84,
  age_field = "Five-Year Age Groups",
  expected_ages = c("65-69", "70-74", "75-79", "80-84"),
  group_label = "Five-Year Age Groups")
part_b <- read_wonder_export(path_85plus,
  age_field = "Ten-Year Age Groups",
  expected_ages = "85+",
  group_label = "Ten-Year Age Groups")

observed <- rbind(part_a, part_b)
if (anyDuplicated(observed[c("county_fips", "age_group")])) {
  stop("Duplicate county-age observations across the two exports")
}
expected <- expand.grid(
  county_fips = c("36059", "36103"),
  age_group = c("65-69", "70-74", "75-79", "80-84", "85+"),
  stringsAsFactors = FALSE
)
qa <- merge(expected, observed, by = c("county_fips", "age_group"), all.x = TRUE, sort = FALSE)
qa$county_name <- ifelse(qa$county_fips == "36059", "Nassau", "Suffolk")
qa$deaths <- suppressWarnings(as.integer(qa$deaths_raw))
qa$population_cdc <- suppressWarnings(as.numeric(qa$population_raw))
qa$status <- ifelse(is.na(qa$deaths_raw), "absent_or_unreported",
                    ifelse(grepl("Suppressed", qa$deaths_raw, ignore.case = TRUE), "suppressed",
                           ifelse(!is.na(qa$deaths), "reported", "unrecognized")))
qa <- qa[order(match(qa$county_fips, c("36059", "36103")),
               match(qa$age_group, c("65-69", "70-74", "75-79", "80-84", "85+"))), ]

old <- read.csv(old_path, colClasses = c(county_fips = "character"), stringsAsFactors = FALSE)
old <- old[old$measure == "mortality" & old$site == "bladder" &
             old$period == "1999-2001", ]
if (nrow(old) != 2L) stop("Expected 2 old 1999–2001 mortality rows")

summary <- data.frame(county_fips = c("36059", "36103"),
                      county_name = c("Nassau", "Suffolk"),
                      stringsAsFactors = FALSE)
summary$visible_cells <- vapply(summary$county_fips,
  function(f) sum(qa$status[qa$county_fips == f] == "reported"), integer(1))
summary$unresolved_cells <- 5L - summary$visible_cells
summary$new_3yr_deaths <- vapply(summary$county_fips,
  function(f) if (all(qa$status[qa$county_fips == f] == "reported"))
    sum(qa$deaths[qa$county_fips == f]) else NA_integer_, integer(1))
summary$cdc_3yr_population <- vapply(summary$county_fips,
  function(f) if (all(!is.na(qa$population_cdc[qa$county_fips == f])))
    sum(qa$population_cdc[qa$county_fips == f]) else NA_real_, numeric(1))
summary$old_deaths_zero_filled <- old$count[match(summary$county_fips, old$county_fips)]
summary$original_population <- old$pop[match(summary$county_fips, old$county_fips)]
summary$recovered_deaths <- summary$new_3yr_deaths - summary$old_deaths_zero_filled
summary$old_rate_per_100k <- 1e5 * summary$old_deaths_zero_filled / summary$original_population
# Keep original denominator fixed for numerator-only comparison.
summary$corrected_rate_original_pop <- 1e5 * summary$new_3yr_deaths / summary$original_population
summary$cdc_pop_difference <- summary$cdc_3yr_population - summary$original_population

cat("\nTASK 1 — 1999–2001 CDC query validation\n")
print(qa[c("county_name", "age_group", "deaths", "population_cdc", "status")], row.names = FALSE)
cat("\nSummary (the original denominator is held fixed for rate comparison):\n")
print(summary, row.names = FALSE)

if (!dir.exists("docs")) dir.create("docs", recursive = TRUE)
if (!dir.exists("Descriptive_data_clean")) dir.create("Descriptive_data_clean", recursive = TRUE)

# Intermediate QA from CDC WONDER files, which are not included in this repository
# and must be downloaded (see README).
write.csv(qa, "Descriptive_data_clean/desc_bladder_1999_2001_qa_local.csv", row.names = FALSE, na = "")
summary_lines <- c(
  "# Task 1 — CDC WONDER pooled bladder mortality: first-block validation",
  "",
  "Period: **1999–2001**, counties Nassau (36059) and Suffolk (36103), ICD-10 C67.",
  "Grouping confirmed in the CDC export footer: County × age group, no year in Group By.",
  "Ages 65–84: five-year categories; 85+: independently pooled CDC 85+ category.",
  "",
  sprintf("Reported cells: %d / 10; unresolved cells: %d / 10.",
          sum(qa$status == "reported"), sum(qa$status != "reported")),
  "",
  "| County | Old zero-filled deaths | New three-year deaths | Recovered deaths | Original 65+ population | CDC pooled population | Old crude rate | Corrected crude rate (original population) |",
  "|---|---:|---:|---:|---:|---:|---:|---:|"
)
for (i in seq_len(nrow(summary))) {
  r <- summary[i, ]
  summary_lines <- c(summary_lines, sprintf(
    "| %s | %d | %s | %s | %.0f | %.0f | %.2f | %s |",
    r$county_name, r$old_deaths_zero_filled,
    ifelse(is.na(r$new_3yr_deaths), "NA", as.character(r$new_3yr_deaths)),
    ifelse(is.na(r$recovered_deaths), "NA", as.character(r$recovered_deaths)),
    r$original_population, r$cdc_3yr_population, r$old_rate_per_100k,
    ifelse(is.na(r$corrected_rate_original_pop), "NA",
           sprintf("%.2f", r$corrected_rate_original_pop))))
}
summary_lines <- c(summary_lines, "",
  "The original mortality pipeline sourced population from the cleaned incidence grid,",
  "whereas the new files report CDC WONDER pooled population figures.",
  "These denominators are slightly different; rates above retain the original",
  "denominator to isolate the effect of previously hidden deaths.",
  "Do not overwrite annual counts or assume the full 1999–2022 bladder analysis is resolved.",
  "Remaining periods: 2002–2004, 2005–2007, 2008–2010, 2011–2013,",
  "2014–2016, 2017–2019, and 2020–2022.")
writeLines(summary_lines, "docs/desc_task1_first_block_qa.md", useBytes = TRUE)
cat("\nSaved CDC WONDER QA to Descriptive_data_clean/desc_bladder_1999_2001_qa_local.csv\n")
cat("Saved shareable summary to docs/desc_task1_first_block_qa.md\n")
