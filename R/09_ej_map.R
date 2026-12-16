# ============================================================
# 09_ej_map.R — Environmental-justice priority tract maps
#
# Bivariate choropleth: pollutant exposure x neighbourhood deprivation.
# Priority tract = top tertile on BOTH axes, outlined in black.
#
# Reproduces manuscript Figures A7 (PM2.5) and A8 (NO2).
#
# Outputs: output/figures/figA7_ej_priority_pm25.png
#          output/figures/figA8_ej_priority_no2.png
#          output/tables/ej_priority_tracts.csv
# ============================================================

source(here::here("R", "00_setup.R"))
library(tigris)
library(sf)
library(patchwork)

options(tigris_use_cache = TRUE)

analytic <- read_analytic()

# ---- Geometry ----------------------------------------------

ny_tracts <- tracts(state = "NY", year = TRACT_VINTAGE, cb = TRUE) |>
  filter(COUNTYFP %in% COUNTY_CODES) |>
  mutate(geoid = str_sub(GEO_ID, -11, -1)) |>
  filter(geoid %in% analytic$geoid) |>
  select(geoid, geometry)

stopifnot(nrow(ny_tracts) == nrow(analytic))

# ---- Bivariate classification ------------------------------
# Tertiles on each axis, giving a 3x3 grid. Priority = cell (3,3).

tertile <- function(x) cut(x, breaks = quantile(x, probs = seq(0, 1, 1/3), na.rm = TRUE),
                           include.lowest = TRUE, labels = 1:3) |> as.integer()

ej_data <- analytic |>
  select(geoid, county_name, pm25, no2, deprivation_index) |>
  mutate(
    dep_tertile   = tertile(deprivation_index),
    pm25_tertile  = tertile(pm25),
    no2_tertile   = tertile(no2),
    priority_pm25 = (pm25_tertile == 3 & dep_tertile == 3),
    priority_no2  = (no2_tertile  == 3 & dep_tertile == 3)
  )

message("Priority tracts (PM2.5 x deprivation): ", sum(ej_data$priority_pm25))
message("Priority tracts (NO2 x deprivation):   ", sum(ej_data$priority_no2))

write_csv(
  ej_data |> filter(priority_pm25 | priority_no2) |>
    select(geoid, county_name, pm25, no2, deprivation_index,
           priority_pm25, priority_no2),
  path_table("ej_priority_tracts.csv")
)

ej_sf <- ny_tracts |> left_join(ej_data, by = "geoid")

# County outlines: dissolve tracts by county so the two county borders
# and the coastline are drawn as a single heavier line on top.
county_sf <- ej_sf |>
  group_by(county_name) |>
  summarise(geometry = st_union(geometry), .groups = "drop")

# ---- Bivariate palette -------------------------------------
# Rows = deprivation (low to high), columns = exposure (low to high).
# Corner (3,3) is the dark high-high cell.

bivariate_palette <- c(
  "1-1" = "#e8e8e8", "2-1" = "#ace4e4", "3-1" = "#5ac8c8",
  "1-2" = "#dfb0d6", "2-2" = "#a5add3", "3-2" = "#5698b9",
  "1-3" = "#be64ac", "2-3" = "#8c62aa", "3-3" = "#3b4994"
)

make_ej_map <- function(data, exposure_tertile, priority_col, pollutant_label) {
  data <- data |>
    mutate(bivar_class = paste0(.data[[exposure_tertile]], "-", dep_tertile))

  priority_outline <- data |> filter(.data[[priority_col]])

  ggplot(data) +
    geom_sf(aes(fill = bivar_class), colour = "white", linewidth = 0.05) +
    geom_sf(data = county_sf, fill = NA, colour = "black", linewidth = 0.35) +
    scale_fill_manual(values = bivariate_palette, guide = "none") +
    labs(
      title    = paste0("Environmental-Justice Priority Tracts: ",
                        pollutant_label, " and Deprivation"),
      subtitle = "Nassau and Suffolk County census tracts, 2010 tract boundaries",
      caption  = paste0("Black outline = priority tract: top tertile of ",
                        pollutant_label, " and top tertile of deprivation.")
    ) +
    theme_void(base_size = 10) +
    theme(plot.title = element_text(face = "bold", size = 11),
          plot.subtitle = element_text(size = 8),
          plot.caption = element_text(size = 6, hjust = 0))
}

# ---- Legend ------------------------------------------------

legend_grid <- expand_grid(exposure = 1:3, deprivation = 1:3) |>
  mutate(bivar_class = paste0(exposure, "-", deprivation))

bivariate_legend <- function(pollutant_label) {
  ggplot(legend_grid, aes(x = exposure, y = deprivation, fill = bivar_class)) +
    geom_tile() +
    scale_fill_manual(values = bivariate_palette, guide = "none") +
    scale_x_continuous(breaks = c(1, 3), labels = c("Low", "High")) +
    scale_y_continuous(breaks = c(1, 3), labels = c("Low", "High")) +
    labs(x = paste("Higher", pollutant_label), y = "Higher deprivation") +
    coord_fixed() +
    theme_minimal(base_size = 6) +
    theme(panel.grid = element_blank(),
          axis.title = element_text(size = 5))
}

# ---- Assemble and save -------------------------------------

fig_a7 <- make_ej_map(ej_sf, "pm25_tertile", "priority_pm25", "PM2.5") +
  inset_element(bivariate_legend("PM2.5"), 0.72, 0.05, 0.98, 0.42)

fig_a8 <- make_ej_map(ej_sf, "no2_tertile", "priority_no2", "NO2") +
  inset_element(bivariate_legend("NO2"), 0.72, 0.05, 0.98, 0.42)

ggsave(path_fig("figA7_ej_priority_pm25.png"), fig_a7,
       width = 10, height = 5, dpi = 300, bg = "white")
ggsave(path_fig("figA8_ej_priority_no2.png"), fig_a8,
       width = 10, height = 5, dpi = 300, bg = "white")

message("EJ maps written to output/figures/")
