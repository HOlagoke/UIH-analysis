# UIH descriptive revisions: Task 2 (Part A)
# Annual direct age-standardized rates, Gamma-Tiwari 95% CIs, and analytic SEs.
# Scope: Nassau/Suffolk x 1999-2022 x all-cancer/lung x incidence/mortality.
# Input: incidence data under data/clean/ and other cleaned data under Descriptive_data_clean/. Never overwrites those files.
# Output: output/tables/desc_rates_ci.csv.
# Run from the UIH repository root.

if (!dir.exists('Descriptive_data_clean')) {
  stop('Project root not found. Run from the UIH repository root.')
}
if (!requireNamespace('dsrTest', quietly = TRUE)) {
  stop('Package dsrTest is missing. Run renv::restore() first.')
}

files <- c(
  incidence = 'data/clean/desc_incidence_clean.csv',
  mortality = 'Descriptive_data_clean/desc_mortality_clean.csv'
)
missing_files <- files[!file.exists(files)]
if (length(missing_files)) stop('Missing input file(s): ', paste(missing_files, collapse = '; '))
old_rates_file <- 'Descriptive_data_clean/desc_annual_age_adjusted_rates_lung_all_sites.csv'
if (!file.exists(old_rates_file)) stop('Missing old rates baseline: ', old_rates_file)

dir.create('output/tables', recursive = TRUE, showWarnings = FALSE)
dir.create('docs', recursive = TRUE, showWarnings = FALSE)

age_levels <- c('<1', '1-4', '5-9', '10-14', '15-19', '20-24',
                '25-29', '30-34', '35-39', '40-44', '45-49',
                '50-54', '55-59', '60-64', '65-69', '70-74',
                '75-79', '80-84', '85+')
std_pop <- c(13818, 55317, 72533, 73032, 72169,
             66478, 64529, 71044, 80762, 81851,
             72118, 62716, 48454, 38793, 34264,
             31773, 26999, 17842, 15508)
stopifnot(length(std_pop) == 19L, length(age_levels) == 19L,
          all(std_pop > 0))
w <- std_pop / sum(std_pop)

read_clean <- function(path, expected_measure) {
  x <- utils::read.csv(path, colClasses = 'character', check.names = FALSE)
  needed <- c('measure', 'county_fips', 'county_name', 'site', 'year',
              'age_group', 'count_for_rate', 'pop', 'suppressed')
  if (!all(needed %in% names(x))) {
    stop('Columns missing from ', path, ': ', paste(setdiff(needed, names(x)), collapse = ', '))
  }
  x <- x[x$site %in% c('all_sites', 'lung'), needed, drop = FALSE]
  if (!all(x$measure == expected_measure)) stop('Unexpected measure values in ', path)
  x$year <- as.integer(x$year)
  x$count_for_rate <- as.numeric(x$count_for_rate)
  x$pop <- as.numeric(x$pop)
  x$suppressed <- tolower(trimws(x$suppressed)) == 'true'
  x
}

clean <- rbind(
  read_clean(files[['incidence']], 'incidence'),
  read_clean(files[['mortality']], 'mortality')
)
if (anyNA(clean[, c('measure', 'county_fips', 'county_name', 'site',
                    'year', 'age_group', 'count_for_rate', 'pop', 'suppressed')])) {
  stop('Unexpected NA in required cleaned-data columns')
}
if (any(clean$count_for_rate < 0) || any(clean$pop <= 0)) {
  stop('Invalid counts or population denominators')
}
if (any(abs(clean$count_for_rate - round(clean$count_for_rate)) > 1e-8)) {
  stop('Count_for_rate contains non-integer event counts')
}
if (!setequal(unique(clean$county_fips), c('36059', '36103')) ||
    !setequal(unique(clean$year), 1999:2022) ||
    !setequal(unique(clean$age_group), age_levels) ||
    !setequal(unique(clean$site), c('all_sites', 'lung'))) {
  stop('County, year, site or age definitions differ from the original design')
}

# EXACTLY one record per combination of year, county, measure, site and age group.
keys <- with(clean, paste(measure, county_fips, site, year, age_group, sep = '|'))
if (anyDuplicated(keys) || nrow(clean) != 192L * 19L) {
  stop('Expected 3,648 unique age-group records for 192 rates')
}
if (any(clean$county_fips == '36059' & clean$county_name != 'Nassau') ||
    any(clean$county_fips == '36103' & clean$county_name != 'Suffolk')) {
  stop('County names do not match county FIPS values')
}

# Group directly using the original count/pop/standard-pop definitions.
series_keys <- with(clean, paste(measure, county_fips, site, year, sep = '|'))
groups <- split(seq_len(nrow(clean)), series_keys)
if (length(groups) != 192L) stop('Expected exactly 192 annual groups')

calc_one <- function(ii) {
  x <- clean[ii, , drop = FALSE]
  age_order <- match(age_levels, x$age_group)
  if (nrow(x) != 19L || anyNA(age_order)) stop('Age grouping mismatch')
  x <- x[age_order, , drop = FALSE]
  counts <- x$count_for_rate
  populations <- x$pop

  # Directly standardized point estimate in cases/deaths per 100,000.
  rate <- 1e5 * sum(w * counts / populations)
  # Analytic SE from the directly standardized rate variance (NOT CI width).
  se <- 1e5 * sqrt(sum(w^2 * counts / populations^2))

  # Tiwari-Clegg-Zou (tcz) modified Gamma interval.
  ci <- dsrTest::dsrTest(
    x = counts, n = populations, w = std_pop,
    mult = 100000, conf.level = 0.95,
    method = 'gamma', control = list(wmtype = 'tcz')
  )
  c_rate <- as.numeric(ci$estimate)
  lci <- as.numeric(ci$conf.int[1L])
  uci <- as.numeric(ci$conf.int[2L])
  if (!is.finite(c_rate) || !is.finite(lci) || !is.finite(uci) ||
      abs(rate - c_rate) > 1e-6 || lci > rate || uci < rate || se < 0) {
    stop('CI calculation failed or does not match direct rate in ',
         paste(x$measure[1], x$county_name[1], x$site[1], x$year[1]))
  }

  data.frame(
    county_fips = as.character(x$county_fips[1L]),
    county_name = x$county_name[1L],
    site = if (x$site[1L] == 'all_sites') 'all_cancer' else 'lung',
    measure = x$measure[1L],
    year = as.integer(x$year[1L]),
    rate = rate, lci = lci, uci = uci, se = se,
    stringsAsFactors = FALSE
  )
}

result <- do.call(rbind, lapply(groups, calc_one))
row.names(result) <- NULL
result <- result[order(result$county_fips, result$site,
                       result$measure, result$year), , drop = FALSE]

# Critical safeguard: verify the new point estimates against original Script 03.
old <- utils::read.csv(old_rates_file, colClasses = 'character')
old$year <- as.integer(old$year)
old$age_adjusted_rate <- as.numeric(old$age_adjusted_rate)
old$site[old$site == 'all_sites'] <- 'all_cancer'
old <- old[, c('county_fips', 'site', 'measure', 'year', 'age_adjusted_rate'),
           drop = FALSE]
if (anyDuplicated(old[, c('county_fips', 'site', 'measure', 'year')])) {
  stop('Duplicate keys in old annual rates baseline')
}
check <- merge(result, old,
               by = c('county_fips', 'site', 'measure', 'year'),
               all = TRUE, sort = FALSE)
if (nrow(check) != 192L || anyNA(check$age_adjusted_rate) || anyNA(check$rate)) {
  stop('The 192 new annual rates do not match all 192 old records')
}
check$rate_difference <- check$rate - check$age_adjusted_rate
max_abs_difference <- max(abs(check$rate_difference))
if (!is.finite(max_abs_difference) || max_abs_difference > 1e-6) {
  bad <- check[order(-abs(check$rate_difference)), ][1:5, ]
  print(bad)
  stop('Rate mismatch with original Script 03! Review inputs before exporting.')
}
if (any(!is.finite(as.matrix(result[, c('rate', 'lci', 'uci', 'se')]))) ||
    any(result$lci < 0) || any(result$lci > result$rate) ||
    any(result$uci < result$rate)) {
  stop('Invalid confidence interval or standard error values')
}

# Export only the requested nine columns. No person-level or restricted raw data.
output_file <- 'output/tables/desc_rates_ci.csv'
utils::write.csv(result, output_file, row.names = FALSE, quote = TRUE)

suppressed_counts <- aggregate(suppressed ~ measure + site, clean, sum)
notes <- c(
  '# Task 2: annual rate, CI and SE validation', '',
  '- Scope: Nassau and Suffolk, 1999-2022, all-cancer and lung.',
  '- 192 annual county x site x measure x year standardized rates, 19 age groups each.',
  '- Standard population: original Script 03 2000 US standard population weights, normalized to sum to 1.',
  '- Point estimates: direct standardization of cleaned age-specific event counts by their population denominators; units per 100,000.',
  '- 95% CI: `dsrTest::dsrTest`, Gamma method, Tiwari-Clegg-Zou modification (`wmtype="tcz"`).',
  '- SE: sqrt(sum_i(w_i^2 * counts_i / population_i^2)) * 100000; calculated independently from CI.',
  '- Input counts follow the original cleaning convention (`count_for_rate`), including the original zero-filling of unreturned mortality records. This methodological limitation remains and should be disclosed.',
  sprintf('- Validation: all 192 rates matched old Script 03 to within 1e-6; maximum absolute difference = %.12g per 100,000.', max_abs_difference),
  sprintf('- R version: %s', getRversion()),
  sprintf('- dsrTest version: %s', as.character(utils::packageVersion('dsrTest'))),
  '', '## Original missing/zero-filled flags in selected age-group inputs', '',
  paste(capture.output(print(suppressed_counts, row.names = FALSE)), collapse = '\n'),
  '', '## Next', '',
  '- Update trend figures using the new rate, lci, and uci columns (CI ribbons).',
  '- Use SE in Joinpoint analysis only after verifying supported weighted-model API.',
  '- Separately incorporate corrected 3-year bladder data; this script intentionally excludes bladder.', ''
)
writeLines(notes, 'docs/desc_task2_rates_ci_method.md')

cat('\nTASK 2 (PART A): SUCCESS\n')
cat('Rates:', nrow(result), 'out of 192\n')
cat('Rate matches original: YES\n')
cat('Maximum absolute rate difference:', format(max_abs_difference, digits = 8), '\n')
cat('Interval: Gamma / Tiwari-Clegg-Zou (wmtype=tcz)\n')
cat('SE: direct-standardization variance formula\n')
cat('Created:', output_file, '\n')
cat('Created: docs/desc_task2_rates_ci_method.md\n')
cat('\nPreview:\n')
print(utils::head(result, 6L), row.names = FALSE)
