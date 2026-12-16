# Descriptive layer — county-level cancer incidence and mortality, 1999-2022
# Original author: Youshi Cheng. Restructured for reproducibility.
source(here::here("R", "00_setup.R"))

# -----------------------------
# 1. Load M:I ratio files
# -----------------------------

mi_annual <- read_csv(
  "data/clean/desc_mi_ratio_annual_lung_all_sites.csv",
  col_types = cols(
    county_fips = col_character(),
    .default = col_guess()
  )
)

mi_bladder_3yr <- read_csv(
  "data/clean/desc_mi_ratio_bladder_3yr_65plus.csv",
  col_types = cols(
    county_fips = col_character(),
    .default = col_guess()
  )
)

glimpse(mi_annual)
glimpse(mi_bladder_3yr)

# -----------------------------
# 2. Prepare annual M:I plot data
# -----------------------------

mi_annual_plot <- mi_annual %>%
  mutate(
    site_label = case_when(
      site == "all_sites" ~ "All cancers",
      site == "lung" ~ "Lung cancer",
      TRUE ~ site
    ),
    plot_year = year,
    mi_type = "Annual age-adjusted M:I ratio"
  ) %>%
  select(
    county_name,
    site,
    site_label,
    plot_year,
    mi_ratio,
    mi_type
  )

# -----------------------------
# 3. Prepare bladder M:I plot data
# -----------------------------

mi_bladder_plot <- mi_bladder_3yr %>%
  mutate(
    site_label = "Bladder cancer",
    plot_year = year_midpoint,
    mi_type = "65+ 3-year pooled M:I ratio"
  ) %>%
  select(
    county_name,
    site,
    site_label,
    plot_year,
    mi_ratio,
    mi_type
  )

# Combine for overview figure
mi_plot_data <- bind_rows(mi_annual_plot, mi_bladder_plot)

mi_plot_data %>%
  count(county_name, site_label)

mi_plot_data %>%
  group_by(county_name, site_label) %>%
  summarise(
    min_mi = min(mi_ratio, na.rm = TRUE),
    max_mi = max(mi_ratio, na.rm = TRUE),
    mean_mi = mean(mi_ratio, na.rm = TRUE),
    .groups = "drop"
  )

mi_overview_plot <- mi_plot_data %>%
  ggplot(
    aes(
      x = plot_year,
      y = mi_ratio,
      group = site_label,
      linetype = site_label,
      shape = site_label
    )
  ) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  facet_wrap(~ county_name) +
  labs(
    title = "Mortality-to-incidence ratios in Nassau and Suffolk Counties, 1999–2022",
    subtitle = "All cancers and lung cancer use annual age-adjusted rates; bladder cancer uses 65+ 3-year pooled rates",
    x = "Year",
    y = "Mortality-to-incidence ratio",
    linetype = "Cancer site",
    shape = "Cancer site"
  ) +
  theme_minimal() +
  theme(
    legend.position = "bottom"
  )

mi_overview_plot

ggsave(
  filename = "output/mi_ratio_overview_plot.png",
  plot = mi_overview_plot,
  width = 10,
  height = 6,
  dpi = 300
)

mi_site_plot <- mi_plot_data %>%
  ggplot(
    aes(
      x = plot_year,
      y = mi_ratio,
      group = county_name,
      linetype = county_name,
      shape = county_name
    )
  ) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  facet_wrap(~ site_label, scales = "free_y") +
  labs(
    title = "Mortality-to-incidence ratios by cancer site, 1999–2022",
    subtitle = "Bladder cancer is shown as 65+ 3-year pooled M:I ratio",
    x = "Year",
    y = "Mortality-to-incidence ratio",
    linetype = "County",
    shape = "County"
  ) +
  theme_minimal() +
  theme(
    legend.position = "bottom"
  )

mi_site_plot

ggsave(
  filename = "output/mi_ratio_by_site_plot.png",
  plot = mi_site_plot,
  width = 10,
  height = 6,
  dpi = 300
)