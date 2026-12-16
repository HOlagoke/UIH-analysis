# UIH / Descriptive revision / Task 1
# FIXED VERSION (Oct 9, 2026): Exclude CDC county Total rows with blank age codes.
# Verify 16 original CDC WONDER three-year exports and compare their pooled death counts
# with the old bladder mortality series. Base R only; never overwrite existing scripts.
# Public CDC WONDER source data are stored under Descriptive_data_raw/.

stopifnot(dir.exists('Descriptive_data_raw'))
dir.create('docs', showWarnings = FALSE, recursive = TRUE)

period_starts <- seq(1999, 2020, by = 3)
expected_ages <- c('65-69', '70-74', '75-79', '80-84', '85+')
expected_counties <- c('36059', '36103')
records <- list()
source_check <- character(0)

for (begin_year in period_starts) {
  end_year <- begin_year + 2
  period <- sprintf('%d-%d', begin_year, end_year)

  for (age_set in c('65_84', '85plus')) {
    filename <- sprintf('CDC_bladder_%d_%d_%s.csv', begin_year, end_year, age_set)
    filepath <- file.path('Descriptive_data_raw', filename)
    if (!file.exists(filepath)) stop('Missing file: ', filepath)

    lines <- readLines(filepath, warn = FALSE, encoding = 'UTF-8')
    end_marker <- grep('^"---"', lines)[1]
    if (is.na(end_marker)) stop('CDC footer separator not found: ', filename)

    # Keep only the data table, not the query notes/footer.
    dat <- utils::read.csv(
      text = paste(lines[seq_len(end_marker - 1L)], collapse = '\n'),
      check.names = FALSE, colClasses = 'character', stringsAsFactors = FALSE
    )
    if (!('Deaths' %in% names(dat)) || !('County Code' %in% names(dat))) {
      stop('Required CDC columns not found in ', filename)
    }
    if ('Year' %in% names(dat)) {
      stop('Individual years were grouped instead of pooled in ', filename)
    }

    # Confirm the years are pooled at CDC query time, using its embedded footer.
    metadata_year <- grep('Year/Month:', lines, value = TRUE, fixed = TRUE)
    if (length(metadata_year) != 1L) stop('Cannot verify queried years: ', filename)
    years_found <- as.integer(regmatches(
      metadata_year, gregexpr('[0-9]{4}', metadata_year)
    )[[1]])
    if (!identical(years_found, as.integer(begin_year:end_year))) {
      stop('Year metadata mismatch: ', filename)
    }
    if (!any(grepl('ICD-10 Codes: C67.0', lines, fixed = TRUE)) ||
        !any(grepl('C67.9', lines, fixed = TRUE))) {
      stop('Bladder ICD-10 C67.x metadata mismatch: ', filename)
    }
    if ((begin_year == 2020) != any(grepl('Dataset: Underlying Cause of Death, 2018-2024', lines, fixed = TRUE))) {
      stop('CDC dataset vintage mismatch: ', filename)
    }

    if (age_set == '65_84') {
      age_col <- 'Five-Year Age Groups Code'
      expected_age_here <- expected_ages[1:4]
    } else {
      age_col <- 'Ten-Year Age Groups Code'
      expected_age_here <- '85+'
    }
    if (!(age_col %in% names(dat))) stop('Age grouping mismatch: ', filename)

    # CDC inserts 'Total' rows for each county with BLANK age-group codes.
    # A blank string is not NA in R. Exclude both NA and blank age codes.
    keep <- !is.na(dat[['County Code']]) &
      trimws(as.character(dat[['County Code']])) %in% expected_counties &
      !is.na(dat[[age_col]]) &
      nzchar(trimws(as.character(dat[[age_col]])))
    dat <- dat[keep, , drop = FALSE]

    age_group <- trimws(as.character(dat[[age_col]]))
    county_fips <- trimws(as.character(dat[['County Code']]))
    deaths <- suppressWarnings(as.integer(trimws(as.character(dat[['Deaths']]))))
    if (length(deaths) != length(expected_age_here) * 2L ||
        anyNA(deaths) || !setequal(unique(age_group), expected_age_here)) {
      stop('Unexpected missing/suppressed or malformed records in ', filename,
           ': found ', length(deaths), ' rows, expected ',
           length(expected_age_here) * 2L, '; age codes: ',
           paste(unique(age_group), collapse = ', '),
           '; raw deaths: ', paste(dat[['Deaths']], collapse = ', '))
    }
    keys <- paste(county_fips, age_group, sep = '_')
    if (anyDuplicated(keys) ||
        !setequal(unique(county_fips), expected_counties)) {
      stop('Incorrect counties / duplicated rows: ', filename)
    }

    records[[length(records) + 1L]] <- data.frame(
      period = period,
      year_midpoint = begin_year + 1L,
      county_fips = county_fips,
      county_name = ifelse(county_fips == '36059', 'Nassau', 'Suffolk'),
      age_group = age_group,
      deaths = deaths,
      stringsAsFactors = FALSE
    )
    source_check <- c(source_check,
                      sprintf('OK: %s (%d reported cells)', filename, length(deaths)))
  }
}

age_counts <- do.call(rbind, records)
expected_keys <- expand.grid(
  period = sprintf('%d-%d', period_starts, period_starts + 2),
  county_fips = expected_counties,
  age_group = expected_ages, stringsAsFactors = FALSE
)
observed_keys <- paste(age_counts$period, age_counts$county_fips, age_counts$age_group)
reference_keys <- paste(expected_keys$period, expected_keys$county_fips, expected_keys$age_group)
stopifnot(nrow(age_counts) == 80L, !anyDuplicated(observed_keys),
          setequal(observed_keys, reference_keys), !anyNA(age_counts$deaths))
age_counts <- age_counts[order(age_counts$period, age_counts$county_fips,
                                match(age_counts$age_group, expected_ages)), ]

# These age-cell counts come from CDC WONDER files, which are not included in this
# repository and must be downloaded (see README).
utils::write.csv(age_counts, 'Descriptive_data_raw/desc_bladder_3yr_counts_local.csv', row.names = FALSE)

pooled <- aggregate(deaths ~ period + county_fips + county_name,
                    data = age_counts, FUN = sum)
pooled <- pooled[order(pooled$period, pooled$county_fips), ]

# Keep the OLD project's population denominator for the BEFORE/AFTER comparison.
# Do not interpret it as having settled the final manuscript's denominator choice.
old_path <- 'Descriptive_data_clean/desc_bladder_3yr_65plus_rates.csv'
if (file.exists(old_path)) {
  old <- utils::read.csv(old_path, stringsAsFactors = FALSE)
  old <- old[old$measure == 'mortality' & old$site == 'bladder',
             c('period', 'county_fips', 'count', 'pop', 'crude_rate_65plus')]
  old$county_fips <- as.character(old$county_fips)
  old$period <- as.character(old$period)
  old <- merge(pooled, old, by = c('period', 'county_fips'), all.x = TRUE)
  if (nrow(old) != 16L || anyNA(old$pop)) {
    stop('Old mortality baseline is incomplete; check old CSV before comparing')
  }
  old$corrected_crude_rate_65plus_per_100k <- old$deaths / old$pop * 100000
  old$additional_deaths_after_requery <- old$deaths - old$count
  old <- old[order(old$period, old$county_fips), ]
  # This comparison uses CDC WONDER files, which are not included in this repository
  # and must be downloaded (see README).
  utils::write.csv(old, 'Descriptive_data_raw/desc_bladder_3yr_comparison_local.csv', row.names = FALSE)
}

lines_out <- c(
  '# Task 1 — Bladder Cancer Mortality Suppression Review', '',
  'Scope: Nassau (36059) and Suffolk (36103), ages 65+, ICD-10 C67, 1999–2022.',
  '', '## CDC WONDER retrieval check', '',
  '- Three-year aggregation took place inside CDC WONDER, before export.',
  '- 8 three-year blocks × 2 counties × 5 age groups = **80 expected cells**.',
  '- **80 of 80** cells contain publicly reported numeric death counts.',
  '- **0 of 80** cells remain suppressed or absent in the new grouped queries.',
  '- 1999–2019 data use Underlying Cause of Death 1999–2020; the 2020–2022 block uses Underlying Cause of Death 2018–2024 (Single Race).',
  '', '## Three-year death totals for ages 65+', '',
  '| Period | Nassau | Suffolk |', '|---|---:|---:|'
)
for (p in sort(unique(pooled$period))) {
  part <- pooled[pooled$period == p, ]
  lines_out <- c(lines_out, sprintf('| %s | %d | %d |', p,
    part$deaths[part$county_fips == '36059'],
    part$deaths[part$county_fips == '36103']))
}
lines_out <- c(lines_out, '', '## Interpretation and next steps', '',
 'The three-year CDC re-query resolves observed suppression for all 80 targeted cells.',
 'The previously zero-filled bladder mortality series should not be used for final calculations.',
 'Important: The old Script 02 also collapsed age 85-89, 90-94, 95-99, 100+ into 85+. If some of those component rows were missing, the old 85+ total could be only a partial sum yet marked as observed. The old missing-count flags are therefore not a full accounting of underreported older-age subgroups.',
 'The old and new rates can only be compared after holding the denominator constant; the available old project denominator is used for the local comparison, not as a final methodological decision.',
 'Open question at this step: whether to report bladder as 65+ crude three-year rates or as rates age-adjusted within 65+. Bladder mortality and mortality-to-incidence ratios follow from that choice.',
 'The CDC WONDER files are not included in this repository and must be downloaded (see README). Restricted NYSPACED data must not be committed.', '')
writeLines(lines_out, 'docs/desc_task1_bladder_suppression_review.md', useBytes = TRUE)
cat(paste(source_check, collapse = '\n'), '\n')
cat('\nSUCCESS: 16 source files validated; 80/80 cells have counts; no suppressed cells.\n')
cat('Created: Descriptive_data_raw/desc_bladder_3yr_counts_local.csv\n')
cat('Created: docs/desc_task1_bladder_suppression_review.md\n')
if (file.exists(old_path)) cat('Created: Descriptive_data_raw/desc_bladder_3yr_comparison_local.csv\n')
