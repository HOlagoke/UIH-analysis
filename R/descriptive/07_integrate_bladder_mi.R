# UIH Descriptive Revision — corrected bladder integration
# Run from the UIH repository root.
# Prerequisites:
#   04_correct_bladder_counts.R has run successfully (80/80 cells).
#   05_calculate_rates_ci_se.R has run successfully (192 annual rate rows).
#   ggplot2 is available through renv.
# This script DOES NOT overwrite old Descriptive_data_clean/ tables or original figures.
# It makes an annual-only backup before updating the required desc_rates_ci.csv.
# Bladder follows the ORIGINAL study definition: 65+ three-year pooled CRUDE rates.
# Both bladder incidence and mortality receive EXACT POISSON CIs.
# All-cancer/lung continue as ANNUAL AGE-ADJUSTED Gamma-Tiwari results.

if (!dir.exists('Descriptive_data_clean')) {
  stop('Run this script from the UIH repository root.')
}
if (!requireNamespace('ggplot2', quietly = TRUE)) {
  stop('Package ggplot2 is missing. Run renv::restore() first.')
}
inputs <- c(
  count_cells = 'Descriptive_data_raw/desc_bladder_3yr_counts_local.csv',
  original_bladder = 'Descriptive_data_clean/desc_bladder_3yr_65plus_rates.csv',
  annual_rates = 'output/tables/desc_rates_ci.csv'
)
if (any(!file.exists(inputs))) {
  stop('Missing prerequisites: ', paste(inputs[!file.exists(inputs)], collapse = ', '),
       '\nRun 04_correct_bladder_counts.R and 05_calculate_rates_ci_se.R first.')
}
dir.create('output/tables', recursive = TRUE, showWarnings = FALSE)
dir.create('output/figures', recursive = TRUE, showWarnings = FALSE)
dir.create('docs', recursive = TRUE, showWarnings = FALSE)

# ------------------------- 1. Read & validate input --------------------------
cells <- utils::read.csv(inputs[['count_cells']],
                         colClasses = c(county_fips = 'character'),
                         stringsAsFactors = FALSE)
expected_ages <- c('65-69', '70-74', '75-79', '80-84', '85+')
starts <- seq(1999L, 2020L, by = 3L)
expected_periods <- sprintf('%d-%d', starts, starts + 2L)
needed_cells <- c('period', 'year_midpoint', 'county_fips',
                  'county_name', 'age_group', 'deaths')
if (!all(needed_cells %in% names(cells))) stop('Cell file lacks required columns.')
cells$county_fips <- as.character(cells$county_fips)
cells$deaths <- suppressWarnings(as.numeric(cells$deaths))
cells$year_midpoint <- suppressWarnings(as.integer(cells$year_midpoint))
cell_keys <- with(cells, paste(period, county_fips, age_group, sep = '|'))
ref_grid <- expand.grid(period = expected_periods,
                        county_fips = c('36059', '36103'),
                        age_group = expected_ages, stringsAsFactors = FALSE)
ref_keys <- with(ref_grid, paste(period, county_fips, age_group, sep = '|'))
if (nrow(cells) != 80L || anyDuplicated(cell_keys) ||
    !setequal(cell_keys, ref_keys) || anyNA(cells[, needed_cells]) ||
    any(!is.finite(cells$deaths)) || any(cells$deaths < 0) ||
    any(cells$deaths != floor(cells$deaths))) {
  stop('Bladder CDC input is not a valid set of 80 non-suppressed 3-year cells.')
}
if (any(cells$year_midpoint != as.integer(substr(cells$period, 1L, 4L)) + 1L) ||
    any(cells$county_name != ifelse(cells$county_fips == '36059', 'Nassau', 'Suffolk'))) {
  stop('County names or period midpoints do not match expected values.')
}
new_totals <- stats::aggregate(deaths ~ county_fips + period, data = cells, FUN = sum)
stopifnot(nrow(new_totals) == 16L)

old_bl <- utils::read.csv(inputs[['original_bladder']],
                          colClasses = c(county_fips = 'character'),
                          stringsAsFactors = FALSE)
required_old <- c('measure', 'county_fips', 'county_name', 'site',
                  'period', 'year_midpoint', 'count', 'pop', 'crude_rate_65plus')
if (!all(required_old %in% names(old_bl))) stop('Original bladder table lacks columns.')
if (nrow(old_bl) != 32L || anyDuplicated(old_bl[c('measure','county_fips','period')]) ||
    !setequal(unique(old_bl$period), expected_periods) ||
    !setequal(unique(old_bl$measure), c('incidence', 'mortality')) ||
    !all(old_bl$site == 'bladder') || anyNA(old_bl[, required_old])) {
  stop('Original bladder table failed structure check (expected 32 rows).')
}
old_bl$count <- as.numeric(old_bl$count)
old_bl$pop <- as.numeric(old_bl$pop)
old_bl$crude_rate_65plus <- as.numeric(old_bl$crude_rate_65plus)
if (any(old_bl$pop <= 0) || any(old_bl$count < 0)) stop('Invalid original count/pop.')

inc_old <- old_bl[old_bl$measure == 'incidence', , drop = FALSE]
mort_old <- old_bl[old_bl$measure == 'mortality', , drop = FALSE]
# Match new deaths to original county/3-year blocks without changing denominator.
matched <- merge(mort_old[, c('county_fips', 'county_name', 'period',
                             'year_midpoint', 'count', 'pop')],
                 new_totals, by = c('county_fips', 'period'), all = TRUE,
                 sort = FALSE)
if (nrow(matched) != 16L || anyNA(matched) ||
    any(matched$deaths < matched$count)) {
  stop('New bladder deaths did not match 16 old county/period rows.')
}
mort_new <- matched
mort_new$measure <- 'mortality'
mort_new$site <- 'bladder'
mort_new$count <- mort_new$deaths
mort_new$deaths <- NULL
inc_new <- inc_old[, c('county_fips', 'county_name', 'period',
                       'year_midpoint', 'count', 'pop', 'measure', 'site')]
bladder_full <- rbind(inc_new[, c('county_fips', 'county_name','period','year_midpoint',
                                 'count','pop','measure','site')],
                      mort_new[, c('county_fips', 'county_name','period','year_midpoint',
                                  'count','pop','measure','site')])
if (nrow(bladder_full) != 32L || any(bladder_full$count < 0) ||
    any(bladder_full$pop <= 0)) stop('Combined bladder table invalid.')

# Original incidence counts and 65+ pooled denominator are preserved.
# Exact Poisson confidence intervals treat the summed three annual populations
# as the exposure denominator for a three-year pooled crude rate.
poisson_ci <- function(k, exposure) {
  as.numeric(stats::poisson.test(k, T = exposure, conf.level = 0.95)$conf.int) * 1e5
}
ci_list <- lapply(seq_len(nrow(bladder_full)), function(i) {
  poisson_ci(bladder_full$count[i], bladder_full$pop[i])
})
bladder_full$rate <- 1e5 * bladder_full$count / bladder_full$pop
bladder_full$lci <- vapply(ci_list, `[`, numeric(1), 1L)
bladder_full$uci <- vapply(ci_list, `[`, numeric(1), 2L)
bladder_full$se <- 1e5 * sqrt(bladder_full$count) / bladder_full$pop
bladder_full$year <- as.integer(bladder_full$year_midpoint)
bladder_rates <- bladder_full[, c('county_fips', 'county_name','site','measure',
                                  'year','rate','lci','uci','se')]

# Make a separate table identifying rate type and the three-year period.
bladder_detail <- bladder_full[, c('county_fips','county_name','site','measure',
                                   'period','year_midpoint','count','pop',
                                   'rate','lci','uci','se')]
bladder_detail <- bladder_detail[order(bladder_detail$county_fips,
                                       bladder_detail$measure,
                                       bladder_detail$year_midpoint), , drop=FALSE]

# --------------------- 2. Append to rates/CI table --------------------------
rate_cols <- c('county_fips','county_name','site','measure','year',
               'rate','lci','uci','se')
old_rates <- utils::read.csv(inputs[['annual_rates']],
                             colClasses = c(county_fips = 'character'),
                             stringsAsFactors = FALSE)
if (!all(rate_cols %in% names(old_rates))) stop('Annual rates table missing columns.')
annual <- old_rates[old_rates$site %in% c('all_cancer', 'lung'), rate_cols,
                    drop = FALSE]
if (nrow(annual) != 192L ||
    anyDuplicated(annual[c('county_fips','site','measure','year')]) ||
    !setequal(unique(annual$year), 1999:2022)) {
  stop('Expected 192 validated all-cancer/lung annual rows.')
}
final_rates <- rbind(annual, bladder_rates[, rate_cols])
final_rates <- final_rates[order(final_rates$county_fips, final_rates$site,
                                 final_rates$measure, final_rates$year), , drop=FALSE]
if (nrow(final_rates) != 224L ||
    anyDuplicated(final_rates[c('county_fips','site','measure','year')]) ||
    anyNA(final_rates[, rate_cols]) ||
    any(!is.finite(as.matrix(final_rates[, c('rate','lci','uci','se')]))) ||
    any(final_rates$lci < 0 | final_rates$lci > final_rates$rate |
        final_rates$rate > final_rates$uci | final_rates$se < 0)) {
  stop('Combined 224-row rate/CI result failed validation.')
}

# ---------------------- 3. Recalculate bladder M:I --------------------------
bl_inc <- bladder_detail[bladder_detail$measure == 'incidence', ]
bl_mort <- bladder_detail[bladder_detail$measure == 'mortality', ]
mi_bl <- merge(bl_inc[, c('county_fips','county_name','period','year_midpoint',
                          'count','pop','rate')],
               bl_mort[, c('county_fips','period','count','pop','rate')],
               by = c('county_fips','period'), suffixes = c('_incidence','_mortality'),
               sort = FALSE)
if (nrow(mi_bl) != 16L || anyNA(mi_bl) ||
    any(mi_bl$pop_incidence != mi_bl$pop_mortality) ||
    any(mi_bl$rate_incidence <= 0)) {
  stop('The 16 bladder M:I inputs are not correctly paired.')
}
mi_bl$mi_ratio <- mi_bl$rate_mortality / mi_bl$rate_incidence
mi_bl$site <- 'bladder'
mi_bl$rate_type <- '65+ three-year pooled crude rate'
mi_bl$year <- as.integer(mi_bl$year_midpoint)
mi_bl_tab <- data.frame(
  county_fips = mi_bl$county_fips, county_name = mi_bl$county_name,
  site = mi_bl$site, period = mi_bl$period, year = mi_bl$year,
  rate_type = mi_bl$rate_type,
  incidence_rate = mi_bl$rate_incidence,
  mortality_rate = mi_bl$rate_mortality,
  mi_ratio = mi_bl$mi_ratio,
  stringsAsFactors = FALSE
)

ann_inc <- annual[annual$measure == 'incidence', ]
ann_mort <- annual[annual$measure == 'mortality', ]
mi_ann <- merge(ann_inc[, c('county_fips','county_name','site','year','rate')],
                ann_mort[, c('county_fips','site','year','rate')],
                by = c('county_fips','site','year'),
                suffixes = c('_incidence','_mortality'), sort = FALSE)
if (nrow(mi_ann) != 96L || anyNA(mi_ann) || any(mi_ann$rate_incidence <= 0)) {
  stop('Annual M:I cannot be paired across all 96 records.')
}
mi_ann_tab <- data.frame(
  county_fips = mi_ann$county_fips, county_name = mi_ann$county_name,
  site = mi_ann$site, period = NA_character_, year = mi_ann$year,
  rate_type = 'annual age-adjusted rate',
  incidence_rate = mi_ann$rate_incidence,
  mortality_rate = mi_ann$rate_mortality,
  mi_ratio = mi_ann$rate_mortality / mi_ann$rate_incidence,
  stringsAsFactors = FALSE
)
mi_all <- rbind(mi_ann_tab, mi_bl_tab)
mi_all <- mi_all[order(mi_all$site, mi_all$county_fips, mi_all$year),]
stopifnot(nrow(mi_all) == 112L, all(is.finite(mi_all$mi_ratio)))

# ----------------------- 4. Export tables safely ----------------------------
backup <- 'output/tables/desc_rates_ci_annual_only_backup.csv'
if (!file.exists(backup)) {
  utils::write.csv(annual, backup, row.names = FALSE)
}
utils::write.csv(bladder_detail,
                 'output/tables/desc_bladder_3yr_rates_ci.csv', row.names = FALSE)
utils::write.csv(mi_all,
                 'output/tables/desc_mi_ratio_updated.csv', row.names = FALSE)
# Only after all validations above have succeeded:
utils::write.csv(final_rates, 'output/tables/desc_rates_ci.csv', row.names = FALSE)

# -------------------- 5. Publication-oriented figures ------------------------
county_cols <- c(Nassau = '#22577A', Suffolk = '#C26B38')
site_cols <- c('All cancers' = '#22577A', 'Lung cancer' = '#C26B38',
               'Bladder cancer' = '#378779')
common_theme <- ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = 'bold', size = 14),
    panel.grid.minor = ggplot2::element_blank(),
    legend.position = 'bottom',
    plot.caption = ggplot2::element_text(size = 9, colour = 'grey35'),
    strip.text = ggplot2::element_text(face = 'bold'),
    plot.margin = ggplot2::margin(12, 14, 12, 10)
  )
save_fig <- function(p, file, w = 10, h = 5.5) {
  out <- file.path('output/figures', file)
  ggplot2::ggsave(out, plot = p, width = w, height = h, units = 'in',
                  dpi = 300, bg = 'white')
  if (!file.exists(out) || file.info(out)$size == 0) {
    stop('Figure not created: ', out)
  }
  cat('Created figure:', out, '\n')
}
bladder_rates$county_name <- factor(bladder_rates$county_name,
                                    levels = c('Nassau', 'Suffolk'))
for (m in c('incidence','mortality')) {
  dd <- bladder_rates[bladder_rates$measure == m, ]
  p <- ggplot2::ggplot(dd, ggplot2::aes(
    x = year, y = rate, colour = county_name, fill = county_name,
    linetype = county_name, group = county_name
  )) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lci, ymax = uci),
                         alpha = 0.18, colour = NA, show.legend = FALSE) +
    ggplot2::geom_line(linewidth = 0.95) +
    ggplot2::geom_point(size = 2, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = county_cols) +
    ggplot2::scale_fill_manual(values = county_cols) +
    ggplot2::scale_linetype_manual(values = c(Nassau='solid',Suffolk='dashed')) +
    ggplot2::scale_x_continuous(breaks = starts+1L) +
    ggplot2::labs(
      title = paste('Bladder cancer',m,'among adults aged 65+, 1999–2022'),
      subtitle = 'Three-year pooled crude rates with 95% exact Poisson confidence intervals',
      x = 'Three-year period midpoint',
      y = paste(tools::toTitleCase(m), 'rate per 100,000 (ages 65+)'),
      colour = 'County', fill = 'County', linetype = 'County',
      caption = 'Shaded bands: exact Poisson 95% CI; population denominators from the original analysis.'
    ) + common_theme
  save_fig(p, sprintf('bladder_%s_65plus_by_county_ci.png',m))
}

plotdata <- final_rates
plotdata$county_name <- factor(plotdata$county_name, levels = c('Nassau','Suffolk'))
plotdata$site_label <- factor(
  ifelse(plotdata$site == 'all_cancer', 'All cancers',
         ifelse(plotdata$site == 'lung', 'Lung cancer', 'Bladder cancer')),
  levels = c('All cancers','Lung cancer','Bladder cancer')
)
for (m in c('incidence','mortality')) {
  dd <- plotdata[plotdata$measure == m, ]
  p <- ggplot2::ggplot(dd, ggplot2::aes(
    x = year, y = rate, colour = site_label, fill = site_label,
    group = interaction(county_name, site_label)
  )) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lci, ymax = uci),
                         alpha = 0.18, colour = NA) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::geom_point(size = 1.2) +
    ggplot2::facet_grid(site_label ~ county_name, scales = 'free_y') +
    ggplot2::scale_colour_manual(values = site_cols) +
    ggplot2::scale_fill_manual(values = site_cols) +
    ggplot2::scale_x_continuous(breaks = c(1999,2005,2011,2017,2022)) +
    ggplot2::labs(
      title = paste('Cancer',m,'trends in Nassau and Suffolk Counties'),
      subtitle = '1999–2022; annual all-cancer/lung and 3-year pooled bladder',
      x = 'Year / three-year midpoint',
      y = paste(tools::toTitleCase(m),'rate per 100,000'),
      caption = paste('All-cancer/lung: age-adjusted, Gamma–Tiwari CI.',
                      'Bladder: 65+ crude rate, exact Poisson CI.'),
      colour = 'Cancer site', fill = 'Cancer site'
    ) + common_theme + ggplot2::theme(legend.position = 'none')
  save_fig(p, sprintf('%s_trend_plot_ci.png',m), w=11.5, h=9.5)
}

mi_all$county_name <- factor(mi_all$county_name, levels = c('Nassau','Suffolk'))
mi_all$site_label <- factor(
  ifelse(mi_all$site == 'all_cancer', 'All cancers',
         ifelse(mi_all$site == 'lung','Lung cancer','Bladder cancer')),
  levels = c('All cancers','Lung cancer','Bladder cancer')
)
mi_overview <- ggplot2::ggplot(mi_all, ggplot2::aes(
  x = year, y = mi_ratio, colour = site_label,
  group = interaction(county_name,site_label)
)) +
  ggplot2::geom_line(linewidth = 0.95) +
  ggplot2::geom_point(size = 1.5) +
  ggplot2::facet_grid(site_label ~ county_name, scales='free_y') +
  ggplot2::scale_colour_manual(values = site_cols) +
  ggplot2::scale_x_continuous(breaks = c(1999,2005,2011,2017,2022)) +
  ggplot2::labs(
    title='Mortality-to-incidence ratios by cancer site and county, 1999–2022',
    subtitle='Updated bladder mortality counts from three-year CDC queries',
    x='Year / three-year midpoint', y='Mortality-to-incidence ratio',
    caption='All-cancer/lung: annual age-adjusted M:I. Bladder: 65+ three-year crude-rate M:I.'
  ) + common_theme + ggplot2::theme(legend.position='none')
save_fig(mi_overview, 'mi_ratio_overview_plot_updated.png', w=11.5,h=9.5)

mi_by_site <- ggplot2::ggplot(mi_all, ggplot2::aes(
  x = year, y = mi_ratio, colour = county_name,
  linetype = county_name, group = county_name
)) +
  ggplot2::geom_line(linewidth = 0.95) +
  ggplot2::geom_point(size=1.7, show.legend=FALSE) +
  ggplot2::facet_wrap(~site_label, scales='free_y',ncol=1) +
  ggplot2::scale_colour_manual(values=county_cols) +
  ggplot2::scale_linetype_manual(values=c(Nassau='solid',Suffolk='dashed')) +
  ggplot2::scale_x_continuous(breaks=c(1999,2005,2011,2017,2022)) +
  ggplot2::labs(
    title='Mortality-to-incidence ratios in Nassau and Suffolk Counties',
    subtitle='Revised 1999–2022 trends (bladder mortality corrected)',
    x='Year / three-year midpoint', y='Mortality-to-incidence ratio',
    colour='County',linetype='County',
    caption='All-cancer/lung: annual age-adjusted M:I. Bladder: 65+ three-year crude-rate M:I.'
  ) + common_theme
save_fig(mi_by_site, 'mi_ratio_by_site_plot_updated.png', w=10,h=9)

notes <- c(
  '# Task 1/2 — corrected bladder rate/CI/M:I integration', '',
  '## Analysis kept consistent with the original manuscript',
  '- Original bladder definition preserved: crude cancer rates among people aged 65+, in eight pooled three-year periods.',
  '- Bladder mortality numerator: the validated 80/80 observed age-group death counts from the new CDC WONDER three-year queries.',
  '- Bladder incidence numerator: original NYSPACED incidence counts, unchanged.',
  '- Population denominators: original project county-period 65+ summed populations, used for BOTH bladder incidence and mortality.',
  '- CIs: exact two-sided Poisson 95% CIs for BOTH bladder incidence and mortality; SE = 1e5 * sqrt(count)/pooled_population.',
  '- All-cancer/lung: retain the original validated annual age-adjusted rates, Gamma-Tiwari CIs and direct-standardization SEs.',
  '- Rate table now contains 224 rows (192 annual all-cancer/lung + 32 pooled bladder). The `year` field for bladder is the three-year block midpoint, not an annual observation.',
  '- Bladder M:I: corrected pooled crude mortality rate divided by pooled crude incidence rate; 16 county-period ratios.',
  '- A CI for the M:I ratio was NOT estimated; CIs apply to the individual rates only.',
  '- Differences in ICD-O-3 versus ICD-10 case definitions, population-denominator vintage, and the 2020–2022 CDC source should be discussed in manuscript limitations.',
  '- All-cancer/lung Joinpoint analysis MUST filter site to `all_cancer` and `lung`; bladder is excluded from Joinpoint.',
  '', '## Important rerun note',
  '- `06_plot_rates_ci.R` expects 192 annual-only rows. Run `05_calculate_rates_ci_se.R`, followed by `06_plot_rates_ci.R`, before rerunning this integration script.',
  '- Do not overwrite `Descriptive_data_clean/desc_bladder_3yr_65plus_rates.csv` or the original figures; they remain as old baselines.',
  '- The CDC WONDER files are not included in this repository and must be downloaded (see README). Restricted NYSPACED files must not be committed.',
  '', sprintf('- R version: %s', getRversion()),
  sprintf('- ggplot2 version: %s', as.character(utils::packageVersion('ggplot2'))),
  '', '## Files generated',
  '- `output/tables/desc_rates_ci.csv`',
  '- `output/tables/desc_rates_ci_annual_only_backup.csv`',
  '- `output/tables/desc_bladder_3yr_rates_ci.csv`',
  '- `output/tables/desc_mi_ratio_updated.csv`',
  '- Six new figures in `output/figures/`: bladder incidence, bladder mortality, two complete trend overviews and two updated M:I charts.', ''
)
writeLines(notes, 'docs/desc_bladder_integration_method.md', useBytes=TRUE)

cat('\nBLADDER INTEGRATION: SUCCESS\n')
cat('CDC 65+ age cells: ',nrow(cells),' / 80\n',sep='')
cat('Bladder rate rows: ',nrow(bladder_rates),' / 32\n',sep='')
cat('All-site rate rows: ',nrow(final_rates),' / 224\n',sep='')
cat('Updated M:I rows: ',nrow(mi_all),' / 112\n',sep='')
cat('New figures: 6\n')
cat('Updated rate file: output/tables/desc_rates_ci.csv\n')
cat('Documentation: docs/desc_bladder_integration_method.md\n')
