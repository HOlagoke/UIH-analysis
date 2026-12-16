# UIH — Task 2 (Part B): annual cancer trend plots with 95% confidence intervals
# Run from the UIH repository root in RStudio.
# Prerequisite: successful execution of R/descriptive/05_calculate_rates_ci_se.R
# Makes six CI figures for all-cancer and lung; DOES NOT use old bladder rates.
# Never overwrites original figures in output/ or original Script 05.

input <- 'output/tables/desc_rates_ci.csv'
if (!file.exists(input)) {
  stop('Missing ', input, '. First run: source("R/descriptive/05_calculate_rates_ci_se.R")')
}
if (!requireNamespace('ggplot2', quietly = TRUE)) {
  stop('Package ggplot2 is missing. Run renv::restore() first.')
}

dir.create('output/figures', recursive = TRUE, showWarnings = FALSE)
dir.create('docs', recursive = TRUE, showWarnings = FALSE)

rates <- utils::read.csv(
  input, colClasses = c(county_fips = 'character'),
  check.names = FALSE, stringsAsFactors = FALSE
)
req <- c('county_fips', 'county_name', 'site', 'measure',
         'year', 'rate', 'lci', 'uci', 'se')
if (!all(req %in% names(rates))) {
  stop('Missing columns in desc_rates_ci.csv: ',
       paste(setdiff(req, names(rates)), collapse = ', '))
}
rates <- rates[, req]
rates$year <- suppressWarnings(as.integer(rates$year))
for (nm in c('rate', 'lci', 'uci', 'se')) {
  rates[[nm]] <- suppressWarnings(as.numeric(rates[[nm]]))
}

# Validate ALL the expected county x year x site x measure records.
keys <- with(rates, paste(county_fips, site, measure, year, sep = '|'))
if (nrow(rates) != 192L || anyDuplicated(keys) ||
    !setequal(unique(rates$county_fips), c('36059', '36103')) ||
    !setequal(unique(rates$site), c('all_cancer', 'lung')) ||
    !setequal(unique(rates$measure), c('incidence', 'mortality')) ||
    !setequal(unique(rates$year), 1999:2022) ||
    anyNA(rates[, req]) ||
    !all(is.finite(as.matrix(rates[, c('rate', 'lci', 'uci', 'se')]))) ||
    any(rates$lci < 0 | rates$lci > rates$rate |
        rates$rate > rates$uci | rates$se < 0)) {
 stop('Rate/CI table did not pass validation. Review 05_calculate_rates_ci_se.R output.')
}
expected_grid <- expand.grid(
  county_fips = c('36059', '36103'),
  site = c('all_cancer', 'lung'),
  measure = c('incidence', 'mortality'),
  year = 1999:2022,
  stringsAsFactors = FALSE
)
reference <- with(expected_grid, paste(county_fips, site, measure, year, sep = '|'))
if (!setequal(keys, reference)) stop('Not all 192 combinations are present.')
if (any(rates$county_name[rates$county_fips == '36059'] != 'Nassau') ||
    any(rates$county_name[rates$county_fips == '36103'] != 'Suffolk')) {
  stop('County name/FIPS mismatch')
}

rates$county_name <- factor(rates$county_name, levels = c('Nassau', 'Suffolk'))
rates$site_label <- factor(
  ifelse(rates$site == 'all_cancer', 'All cancers', 'Lung cancer'),
  levels = c('All cancers', 'Lung cancer')
)

# Colour and line type identify county; ribbons are the actual 95% CI limits.
county_colors <- c('Nassau' = '#22577A', 'Suffolk' = '#C26B38')
common_theme <- ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = 'bold', size = 14),
    legend.position = 'bottom',
    panel.grid.minor = ggplot2::element_blank(),
    plot.caption = ggplot2::element_text(size = 9, color = 'grey35'),
    plot.margin = ggplot2::margin(12, 14, 12, 10)
  )

save_figure <- function(plot, filename, width, height) {
  path <- file.path('output/figures', filename)
  ggplot2::ggsave(path, plot = plot, width = width, height = height,
                  units = 'in', dpi = 300, bg = 'white')
  if (!file.exists(path) || file.info(path)$size <= 0L) {
    stop('Figure was not generated: ', path)
  }
  cat('Created:', path, '\n')
  invisible(path)
}

# Appendix-style: for each site x measure, compare Nassau and Suffolk.
make_county_plot <- function(site, measure) {
  dat <- rates[rates$site == site & rates$measure == measure, ]
  site_title <- if (site == 'all_cancer') 'All-cancer' else 'Lung cancer'
  meas_title <- if (measure == 'incidence') 'incidence' else 'mortality'

  ggplot2::ggplot(dat, ggplot2::aes(x = year, y = rate,
                                    group = county_name,
                                    color = county_name,
                                    fill = county_name,
                                    linetype = county_name)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lci, ymax = uci),
                         alpha = 0.17, color = NA, show.legend = FALSE) +
    ggplot2::geom_line(linewidth = 0.85) +
    ggplot2::geom_point(size = 1.15, show.legend = FALSE) +
    ggplot2::scale_color_manual(values = county_colors) +
    ggplot2::scale_fill_manual(values = county_colors) +
    ggplot2::scale_linetype_manual(values = c(Nassau = 'solid', Suffolk = 'dashed')) +
    ggplot2::scale_x_continuous(breaks = c(1999, 2003, 2007, 2011, 2015, 2019, 2022)) +
    ggplot2::labs(
      title = sprintf('%s %s trends by county, 1999–2022', site_title,
                      meas_title),
      subtitle = 'Annual age-adjusted rates with 95% confidence intervals',
      x = 'Year',
      y = sprintf('Age-adjusted %s rate per 100,000', meas_title),
      color = 'County', linetype = 'County',
      caption = 'Shaded band: 95% Gamma–Tiwari confidence interval'
    ) + common_theme
}

files_created <- character()
for (site in c('all_cancer', 'lung')) {
  for (measure in c('incidence', 'mortality')) {
    filename <- sprintf('%s_%s_by_county_ci.png', site, measure)
    p <- make_county_plot(site, measure)
    files_created <- c(files_created, save_figure(p, filename, 10, 5.5))
  }
}

# Draft main figures: two cancers only. The old main figures also contained
# bladder, but the old bladder series is biased; do NOT quietly reuse it.
# Each county/site has its own panel, so cancer categories with very different
# rate magnitudes do not obscure each other.
make_overview <- function(measure) {
  dat <- rates[rates$measure == measure, ]
  meas_title <- if (measure == 'incidence') 'incidence' else 'mortality'

  ggplot2::ggplot(dat, ggplot2::aes(x = year, y = rate,
                                    group = site_label,
                                    color = site_label,
                                    fill = site_label)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lci, ymax = uci),
                         color = NA, alpha = 0.18, show.legend = FALSE) +
    ggplot2::geom_line(linewidth = 0.9, show.legend = FALSE) +
    ggplot2::facet_grid(site_label ~ county_name, scales = 'free_y') +
    ggplot2::scale_color_manual(values = c('All cancers' = '#22577A',
                                           'Lung cancer' = '#C26B38')) +
    ggplot2::scale_fill_manual(values = c('All cancers' = '#22577A',
                                          'Lung cancer' = '#C26B38')) +
    ggplot2::scale_x_continuous(breaks = c(1999, 2005, 2011, 2017, 2022)) +
    ggplot2::labs(
      title = sprintf('Cancer %s trends in Nassau and Suffolk Counties', meas_title),
      subtitle = 'Annual age-adjusted rates, 1999–2022 (all cancers and lung only)',
      x = 'Year', y = sprintf('%s rate per 100,000',
                             if (measure == 'incidence') 'Incidence' else 'Mortality'),
      caption = 'Shaded band: 95% Gamma–Tiwari CI. Bladder cancer is excluded pending corrected figures.'
    ) + common_theme +
    ggplot2::theme(
      strip.text = ggplot2::element_text(face = 'bold'),
      legend.position = 'none'
    )
}

for (measure in c('incidence', 'mortality')) {
  filename <- sprintf('%s_trend_plot_ci_prebladder.png', measure)
  files_created <- c(files_created,
                     save_figure(make_overview(measure), filename, 11, 7))
}

# Record the deliberately limited scope for reproducibility.
notes <- c(
  '# Task 2 — Confidence interval trend figures', '',
 '- Input: `output/tables/desc_rates_ci.csv` from `R/descriptive/05_calculate_rates_ci_se.R`.',
  '- Validated 192 unique annual county × site × measure × year records (1999–2022).',
  '- CI ribbons are drawn from the stored `lci` and `uci` values (not estimated graphically).',
  '- Four by-county plots were produced for all-cancer/lung × incidence/mortality.',
  '- Two overview plots were produced for incidence/mortality, using separate site-by-county panels.',
  '- Bladder is intentionally not plotted with its old underestimated mortality counts.',
  '- The overview plots are **interim** until corrected bladder rates and CI are integrated.',
  '- All figures are saved under `output/figures/`; the old output files are untouched.',
  sprintf('- R version: %s', getRversion()),
  sprintf('- ggplot2 version: %s', as.character(utils::packageVersion('ggplot2'))),
  '', '## Generated figure files', '',
  paste('- `', basename(files_created), '`', sep = ''), ''
)
writeLines(notes, 'docs/desc_task2_ci_figures_method.md', useBytes = TRUE)

cat('\nTASK 2 (PART B): SUCCESS\n')
cat('Validated annual rates: ', nrow(rates), ' / 192\n', sep = '')
cat('Figures saved: ', length(files_created), ' / 6\n', sep = '')
cat('Bladder figures: pending corrected bladder rate / CI integration\n')
cat('Method note: docs/desc_task2_ci_figures_method.md\n')
