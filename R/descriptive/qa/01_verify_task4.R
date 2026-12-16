# UIH descriptive revision - Task 4 verification
# Run from the UIH repository root.
# Reads cleaned CSVs, maintained scripts, and CDC WONDER export footers.
# Writes only docs/desc_task4_methods_verification.md. No data are modified.

needed <- c(
  'data/clean/desc_incidence_clean.csv',
  'Descriptive_data_clean/desc_mortality_clean.csv',
  'R/descriptive/01_clean_nyspaced_incidence.R',
  'R/descriptive/02_clean_cdc_wonder_mortality.R',
  'R/descriptive/03_age_standardization.R'
)
absent <- needed[!file.exists(needed)]
if (length(absent)) stop('Missing project files: ', paste(absent, collapse = ', '))

inc <- read.csv(needed[1], stringsAsFactors = FALSE, colClasses = c(county_fips = 'character'))
mort <- read.csv(needed[2], stringsAsFactors = FALSE, colClasses = c(county_fips = 'character'))
inc$suppressed <- as.logical(inc$suppressed)
mort$suppressed <- as.logical(mort$suppressed)
stopifnot(all(!is.na(mort$suppressed)), all(!is.na(inc$suppressed)))
stopifnot(all(mort$count_for_rate[mort$suppressed] == 0))
stopifnot(all(inc$count_for_rate[inc$suppressed] == 0))
stopifnot(all(is.na(mort$count) == mort$suppressed))
stopifnot(all(is.na(inc$count) == inc$suppressed))

site_levels <- c('all_sites', 'lung', 'bladder')
older_ages <- c('65-69', '70-74', '75-79', '80-84', '85+')
whole <- sapply(site_levels, function(s) sum(mort$suppressed[mort$site == s]))
old <- sapply(site_levels, function(s) sum(mort$suppressed[mort$site == s & mort$age_group %in% older_ages]))
whole_n <- sapply(site_levels, function(s) sum(mort$site == s))
old_n <- sapply(site_levels, function(s) sum(mort$site == s & mort$age_group %in% older_ages))
stopifnot(all(whole_n == 912), all(old_n == 240))

# All observed age categories with at least one missing mortality cell.
age_ranges <- sapply(site_levels, function(s) {
  ix <- mort$site == s & mort$suppressed
  paste(unique(mort$age_group[ix]), collapse = ', ')
})

# Check whether code patterns and source labels are present in actual source scripts.
s1 <- readLines(needed[3], warn = FALSE)
s2 <- readLines(needed[4], warn = FALSE)
s3 <- readLines(needed[5], warn = FALSE)
stopifnot(
  any(grepl('All Sites', s1, fixed = TRUE)),
  any(grepl('Lung and Bronchus', s1, fixed = TRUE)),
  any(grepl('Urinary Bladder', s1, fixed = TRUE)),
  any(grepl('suppressed = is.na(count)', s2, fixed = TRUE)),
  any(grepl('count_for_rate = if_else(suppressed, 0, count)', s2, fixed = TRUE)),
  any(grepl('ageadjust.direct(', s3, fixed = TRUE)),
  any(grepl('count = sum(count_for_rate, na.rm = TRUE)', s3, fixed = TRUE))
)

# CDC WONDER original downloads have 'ICD-10 Codes:' in the exported footnotes.
files <- c(
  all_old = 'Descriptive_data_raw/CDC_all_cancer_mortality_1999_2020.csv',
  all_new = 'Descriptive_data_raw/CDC_all_cancer_mortality_2018_2024.csv',
  lung_old = 'Descriptive_data_raw/CDC_lung_cancer_mortality_1999_2020.csv',
  lung_new = 'Descriptive_data_raw/CDC_lung_cancer_mortality_2018_2024.csv',
  bladder_old = 'Descriptive_data_raw/CDC_bladder_cancer_mortality_1999_2020.csv',
  bladder_new = 'Descriptive_data_raw/CDC_bladder_cancer_mortality_2018_2024.csv'
)
status <- rep('file not present', length(files)); names(status) <- names(files)
patterns <- c(all_old = 'C00-C97', all_new = 'C00-C97',
              lung_old = 'C34.', lung_new = 'C34.',
              bladder_old = 'C67.', bladder_new = 'C67.')
for (key in names(files)) {
  f <- files[[key]]
  if (!file.exists(f)) next
  all_lines <- readLines(f, warn = FALSE, encoding = 'UTF-8')
  foot <- grep('ICD-10 Codes:', all_lines, fixed = TRUE)
  status[key] <- if (!length(foot)) 'no ICD footer found' else
    if (grepl(patterns[key], all_lines[foot[1]], fixed = TRUE)) 'verified in footer' else
      'footer found; code not matched'
}

rows <- c(
  '# Task 4 — Descriptive Methods Verification',
  '',
  'Project: *Unveiling Invisible Hazards* | Counties: Nassau (36059) and Suffolk (36103) | Years: 1999–2022.',
  '',
  '## 4a. Missing/suppressed-count handling',
  '',
  'Original script 01 flags missing incidence counts and defines `count_for_rate = if_else(suppressed, 0L, count)` (lines 77–80).',
  'Original script 02 constructs a complete county/site/year/age grid from incidence data (lines 30–33), joins the observed CDC mortality rows (lines 166–170), and applies `suppressed = is.na(count)` plus `count_for_rate = if_else(suppressed, 0, count)` (lines 171–178).',
  'Original script 03 sends the modified counts into `epitools::ageadjust.direct()` (lines 62–86). Its bladder analysis sums already-imputed yearly counts into three-year 65+ crude rates (lines 126–152).',
  '',
  '### Observed missing-count flags in the existing cleaned files',
  '',
  '| Site | All ages: flagged / total | Age 65+: flagged / total |',
  '|---|---:|---:|',
  sprintf('| All-cancer | %d / %d | %d / %d |', whole['all_sites'], whole_n['all_sites'], old['all_sites'], old_n['all_sites']),
  sprintf('| Lung | %d / %d | %d / %d |', whole['lung'], whole_n['lung'], old['lung'], old_n['lung']),
  sprintf('| Bladder | %d / %d | %d / %d |', whole['bladder'], whole_n['bladder'], old['bladder'], old_n['bladder']),
  '',
  sprintf('All incidence sites combined: %d missing-count flags across %d records.', sum(inc$suppressed), nrow(inc)),
  '',
  '### Important qualification',
  '',
  'The existing variable `suppressed` really means *count absent after the CSV import/join*. These rows can include truly zero counts, confidentiality suppression and potentially other omitted cells. The original code does not distinguish those mechanisms. Therefore counts above should be called *missing/flagged cells*, not confirmed non-zero suppressed deaths.',
  'The assumption that zero-filling negligibly affects all-cancer/lung rates has not yet been quantified. Standard-population weights alone do not establish negligible rate impact; consider sensitivity checks or a bound-based discussion.',
  '',
  '## 4b. Cancer site coding',
  '',
  'Original script 01 maps incidence source labels: `All Sites` → `all_sites`; `Lung and Bronchus` → `lung`; `Urinary Bladder` → `bladder` (lines 47–53).',
  'Original CDC WONDER exports retain their ICD-10 selection in an `ICD-10 Codes:` footer. These footers support the matching death-cause filters: all malignancies C00–C97; lung C34.x; bladder C67.x.',
  '',
  '### Raw CDC export footer checks',
  '',
  '| File key | Verification |',
  '|---|---|'
)
for (key in names(status)) rows <- c(rows, sprintf('| %s | %s |', key, status[[key]]))
rows <- c(rows,
  '',
  '### Limitations note for the manuscript',
  '',
  'Incidence groups are defined by the NYSPACED/registry ICD-O-3 site-recode classifications, whereas mortality groups are defined by ICD-10 underlying-cause-of-death codes. Because these definitions are not perfectly identical, mortality-to-incidence ratios may contain classification differences.',
  '',
  '## Next step',
  '',
  'Task 1: Obtain new three-year bladder mortality aggregates in CDC WONDER **before** confidentiality filtering; verify that ages 85+ are aggregated within CDC rather than by summing small, suppressed older age cells downstream.',
  'Do not overwrite annual raw files or include raw protected incidence data in Git commits.'
)

dir.create('docs', recursive = TRUE, showWarnings = FALSE)
output <- 'docs/desc_task4_methods_verification.md'
writeLines(rows, output, useBytes = TRUE)
cat('Task 4 note created:', output, '\n')
cat('Incidence missing flags:', sum(inc$suppressed), '\n')
cat('Mortality missing flags: ', paste(names(whole), whole, collapse='; '), '\n')
cat('65+ missing flags: ', paste(names(old), old, collapse='; '), '\n')
cat('CDC raw footer checks:\n'); print(status)
