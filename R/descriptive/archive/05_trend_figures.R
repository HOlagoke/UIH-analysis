# Descriptive layer — county-level cancer incidence and mortality, 1999-2022
# Original author: Youshi Cheng. Restructured for reproducibility.
source(here::here("R", "00_setup.R"))

annual_rates <- read_csv(
  "data/clean/desc_annual_age_adjusted_rates_lung_all_sites.csv",
  col_types = cols(
    county_fips = col_character(),
    .default = col_guess()
  )
)

bladder_3yr_65plus <- read_csv(
  "data/clean/desc_bladder_3yr_65plus_rates.csv",
  col_types = cols(
    county_fips = col_character(),
    .default = col_guess()
  )
)

annual_plot <- annual_rates %>%
  mutate(
    site_label = case_when(
      site == "all_sites" ~ "All cancers",
      site == "lung" ~ "Lung cancer",
      TRUE ~ site
    ),
    rate_type = "Age-adjusted annual rate",
    plot_year = year,
    rate = age_adjusted_rate
  ) %>%
  select(
    measure,
    county_name,
    site,
    site_label,
    rate_type,
    plot_year,
    rate
  )

bladder_plot <- bladder_3yr_65plus %>%
  mutate(
    site_label = "Bladder cancer",
    rate_type = "65+ 3-year pooled rate",
    plot_year = year_midpoint,
    rate = crude_rate_65plus
  ) %>%
  select(
    measure,
    county_name,
    site,
    site_label,
    rate_type,
    plot_year,
    rate
  )

trend_plot_data <- bind_rows(annual_plot, bladder_plot) %>%
  mutate(
    measure_label = case_when(
      measure == "incidence" ~ "Incidence",
      measure == "mortality" ~ "Mortality",
      TRUE ~ measure
    )
  )

trend_plot_data %>%
  count(measure_label, county_name, site_label)

trend_plot_data %>%
  summarise(
    rows = n(),
    min_year = min(plot_year),
    max_year = max(plot_year),
    min_rate = min(rate, na.rm = TRUE),
    max_rate = max(rate, na.rm = TRUE)
  )


# -----------------------------
# 1.incidence trend figure
# -----------------------------
incidence_trend_plot <- trend_plot_data %>%
  filter(measure == "incidence") %>%
  ggplot(
    aes(
      x = plot_year,
      y = rate,
      group = site_label,
      linetype = site_label,
      shape = site_label
    )
  ) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  facet_wrap(~ county_name) +
  labs(
    title = "Cancer incidence trends in Nassau and Suffolk Counties, 1999–2022",
    subtitle = "All cancers and lung cancer are annual age-adjusted rates; bladder cancer is 65+ 3-year pooled rate",
    x = "Year",
    y = "Rate per 100,000",
    linetype = "Cancer site",
    shape = "Cancer site"
  ) +
  theme_minimal() +
  theme(
    legend.position = "bottom"
  )

incidence_trend_plot

ggsave(
  filename = "output/incidence_trend_plot.png",
  plot = incidence_trend_plot,
  width = 10,
  height = 6,
  dpi = 300
)

all_cancer_incidence_plot <- annual_rates %>%
  filter(measure == "incidence", site == "all_sites") %>%
  ggplot(aes(x = year, y = age_adjusted_rate, group = county_name,
             linetype = county_name, shape = county_name)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  labs(
    title = "All-cancer incidence trends by county, 1999–2022",
    x = "Year",
    y = "Age-adjusted incidence rate per 100,000",
    linetype = "County",
    shape = "County"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

all_cancer_incidence_plot

ggsave(
  "output/all_cancer_incidence_by_county.png",
  all_cancer_incidence_plot,
  width = 9,
  height = 5,
  dpi = 300
)

lung_incidence_plot <- annual_rates %>%
  filter(measure == "incidence", site == "lung") %>%
  ggplot(aes(x = year, y = age_adjusted_rate, group = county_name,
             linetype = county_name, shape = county_name)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  labs(
    title = "Lung cancer incidence trends by county, 1999–2022",
    x = "Year",
    y = "Age-adjusted incidence rate per 100,000",
    linetype = "County",
    shape = "County"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

lung_incidence_plot

ggsave(
  "output/lung_incidence_by_county.png",
  lung_incidence_plot,
  width = 9,
  height = 5,
  dpi = 300
)

bladder_incidence_plot <- bladder_3yr_65plus %>%
  filter(measure == "incidence") %>%
  ggplot(aes(x = year_midpoint, y = crude_rate_65plus,
             group = county_name, linetype = county_name, shape = county_name)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  labs(
    title = "Bladder cancer incidence trends among adults aged 65+, 1999–2022",
    subtitle = "Rates are 3-year pooled crude rates plotted at period midpoints",
    x = "Period midpoint",
    y = "Incidence rate per 100,000 among adults aged 65+",
    linetype = "County",
    shape = "County"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

bladder_incidence_plot

ggsave(
  "output/bladder_incidence_65plus_by_county.png",
  bladder_incidence_plot,
  width = 9,
  height = 5,
  dpi = 300
)


# -----------------------------
# 2.mortality trend figure
# -----------------------------
mortality_trend_plot <- trend_plot_data %>%
  filter(measure == "mortality") %>%
  ggplot(
    aes(
      x = plot_year,
      y = rate,
      group = site_label,
      linetype = site_label,
      shape = site_label
    )
  ) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  facet_wrap(~ county_name) +
  labs(
    title = "Cancer mortality trends in Nassau and Suffolk Counties, 1999–2022",
    subtitle = "All cancers and lung cancer are annual age-adjusted rates; bladder cancer is 65+ 3-year pooled rate",
    x = "Year",
    y = "Rate per 100,000",
    linetype = "Cancer site",
    shape = "Cancer site"
  ) +
  theme_minimal() +
  theme(
    legend.position = "bottom"
  )

mortality_trend_plot

ggsave(
  filename = "output/mortality_trend_plot.png",
  plot = mortality_trend_plot,
  width = 10,
  height = 6,
  dpi = 300
)

all_cancer_mortality_plot <- annual_rates %>%
  filter(measure == "mortality", site == "all_sites") %>%
  ggplot(
    aes(
      x = year,
      y = age_adjusted_rate,
      group = county_name,
      linetype = county_name,
      shape = county_name
    )
  ) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  labs(
    title = "All-cancer mortality trends by county, 1999–2022",
    x = "Year",
    y = "Age-adjusted mortality rate per 100,000",
    linetype = "County",
    shape = "County"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

all_cancer_mortality_plot

ggsave(
  "output/all_cancer_mortality_by_county.png",
  all_cancer_mortality_plot,
  width = 9,
  height = 5,
  dpi = 300
)

lung_mortality_plot <- annual_rates %>%
  filter(measure == "mortality", site == "lung") %>%
  ggplot(
    aes(
      x = year,
      y = age_adjusted_rate,
      group = county_name,
      linetype = county_name,
      shape = county_name
    )
  ) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  labs(
    title = "Lung cancer mortality trends by county, 1999–2022",
    x = "Year",
    y = "Age-adjusted mortality rate per 100,000",
    linetype = "County",
    shape = "County"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

lung_mortality_plot

ggsave(
  "output/lung_mortality_by_county.png",
  lung_mortality_plot,
  width = 9,
  height = 5,
  dpi = 300
)

bladder_mortality_plot <- bladder_3yr_65plus %>%
  filter(measure == "mortality") %>%
  ggplot(
    aes(
      x = year_midpoint,
      y = crude_rate_65plus,
      group = county_name,
      linetype = county_name,
      shape = county_name
    )
  ) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  labs(
    title = "Bladder cancer mortality trends among adults aged 65+, 1999–2022",
    subtitle = "Rates are 3-year pooled crude mortality rates plotted at period midpoints",
    x = "Period midpoint",
    y = "Mortality rate per 100,000 among adults aged 65+",
    linetype = "County",
    shape = "County"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

bladder_mortality_plot

ggsave(
  "output/bladder_mortality_65plus_by_county.png",
  bladder_mortality_plot,
  width = 9,
  height = 5,
  dpi = 300
)