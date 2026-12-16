# Unveiling Invisible Hazards - local baseline verification
# READ-ONLY. No packages, internet, GitHub access, or file writes required.
# Run from the UIH repository root in RStudio.

cat('\n=== UIH LOCAL BASELINE CHECK ===\n')
cat('Working directory:', getwd(), '\n')

required <- c(
  'R/descriptive/01_clean_nyspaced_incidence.R',
  'R/descriptive/02_clean_cdc_wonder_mortality.R',
  'R/descriptive/03_age_standardization.R',
  'R/descriptive/04_correct_bladder_counts.R',
  'R/descriptive/05_calculate_rates_ci_se.R',
  'R/descriptive/06_plot_rates_ci.R',
  'R/descriptive/07_integrate_bladder_mi.R',
  'R/descriptive/08_weighted_joinpoint.R',
  'R/descriptive/09_finalize_joinpoint.R',
  'data/clean/desc_incidence_clean.csv',
  'Descriptive_data_clean/desc_mortality_clean.csv',
  'Descriptive_data_clean/desc_annual_age_adjusted_rates_lung_all_sites.csv',
  'Descriptive_data_clean/desc_bladder_3yr_65plus_rates.csv'
)
missing <- required[!file.exists(required)]
if (length(missing) > 0) {
  cat('Missing project files:\n')
 stop('Required files missing. Run from the UIH repository root after scripts 01-03.')
  stop('Open the .Rproj file from the extracted project folder before running this check.')
}
cat('PASS: all required project files found.\n')

read_clean <- function(path) {
  x <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  if ('county_fips' %in% names(x)) x$county_fips <- as.character(x$county_fips)
  x
}

inc <- read_clean('data/clean/desc_incidence_clean.csv')
mort <- read_clean('Descriptive_data_clean/desc_mortality_clean.csv')
rates <- read_clean('Descriptive_data_clean/desc_annual_age_adjusted_rates_lung_all_sites.csv')
bladder <- read_clean('Descriptive_data_clean/desc_bladder_3yr_65plus_rates.csv')

cat('\n--- Existing file sizes ---\n')
print(data.frame(
  dataset = c('incidence_clean', 'mortality_clean', 'annual_rates', 'bladder_3year'),
  rows = c(nrow(inc), nrow(mort), nrow(rates), nrow(bladder))
), row.names = FALSE)

cat('\n--- Annual rates (county x site x measure) ---\n')
print(with(rates, table(county_name, site, measure)))
cat('Distinct annual years:', length(unique(rates$year)), '\n')
cat('Rows with both CI bounds:', sum(!is.na(rates$lower_ci) & !is.na(rates$upper_ci)), '\n')
cat('Rows with missing rate:', sum(is.na(rates$age_adjusted_rate)), '\n')
cat('Existing SE column?', 'se' %in% names(rates), '\n')

cat('\n--- Original mortality cells missing/flagged as suppressed ---\n')
print(aggregate(suppressed ~ site, data = mort, FUN = function(x) sum(as.logical(x), na.rm = TRUE)))

older_ages <- c('65-69', '70-74', '75-79', '80-84', '85+')
mort_65 <- mort[mort$age_group %in% older_ages, ]
cat('\n--- Age 65+: missing/flagged cells by site ---\n')
print(aggregate(suppressed ~ site, data = mort_65, FUN = function(x) sum(as.logical(x), na.rm = TRUE)))
cat('Old annual age-65+ bladder grid cells:', nrow(mort_65[mort_65$site == 'bladder', ]), '\n')

cat('\n--- Age groups ---\n')
print(sort(unique(as.character(inc$age_group))))
cat('Number of incidence age groups:', length(unique(inc$age_group)), '\n')
cat('\n--- Local reproducibility prerequisites ---\n')
cat('renv.lock exists?', file.exists('renv.lock'), '\n')
cat('Git directory exists?', dir.exists('.git'), '\n')
cat('\nFinished. This script did not change any file.\n')
