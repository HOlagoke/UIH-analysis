# ============================================================
# 13c_no2_urbanicity.R — Is the negative NO2-mental health association an
# urbanicity contrast? Spatial GAMs with (i) the primary
# covariates, (ii) a flexible density term plus county, and (iii) each county
# separately. Runs in ~1 minute.
# ============================================================

source("R/13_setup_centroids.R")
set.seed(2026)
dat$county <- factor(dat$county_name)
cov_nodens <- setdiff(COVARS_SPATIAL, "log_density_z")

rows <- list()
for (o in names(OUTCOMES)) {
  y <- OUTCOMES[[o]]
  specs <- list(
    "Primary covariates"                    = list(d = dat, f = paste(y, "~ no2 +", paste(COVARS_SPATIAL, collapse = "+"), "+ s(x_km, y_km, k = 100)")),
    "Flexible density + county"             = list(d = dat, f = paste(y, "~ no2 +", paste(cov_nodens, collapse = "+"), "+ s(log_density) + county + s(x_km, y_km, k = 100)")),
    "Nassau only"                           = list(d = filter(dat, county_fips == "36059"), f = paste(y, "~ no2 +", paste(COVARS_SPATIAL, collapse = "+"), "+ s(x_km, y_km, k = 40)")),
    "Suffolk only"                          = list(d = filter(dat, county_fips == "36103"), f = paste(y, "~ no2 +", paste(COVARS_SPATIAL, collapse = "+"), "+ s(x_km, y_km, k = 60)")))
  for (nm in names(specs)) {
    m <- gam(as.formula(specs[[nm]]$f), family = betar(), data = specs[[nm]]$d, method = "REML")
    rows[[length(rows) + 1]] <- bind_cols(tibble(outcome = o, model = nm, n = nrow(specs[[nm]]$d)),
      ame_iqr_gam(m, specs[[nm]]$d, "no2", IQRS[["no2"]]))
  }
}
write_csv(list_rbind(rows), path_table("no2_urbanicity.csv"))
