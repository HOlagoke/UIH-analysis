# ============================================================
# 13a_spatial_plus.R — Spatial confounding check
# spatial+ (Dupont, Wood & Augustin, Biometrics 2022): the pollutant is first
# regressed on a thin-plate spatial smooth, and only its non-spatial residual
# enters the outcome model, which keeps its own spatial smooth.
# Compared with a non-spatial and a standard spatial GAM. Runs in ~2 minutes.
# ============================================================

source("R/13_setup_centroids.R")
set.seed(2026)

cov_rhs <- paste(COVARS_SPATIAL, collapse = " + ")
results <- list(); exposure <- list()

for (K in c(50, 100, 150)) for (p in POLLUTANTS) {
  ex <- gam(as.formula(paste(p, "~ s(x_km, y_km, k =", K, ")")), data = dat, method = "REML")
  dat[[paste0(p, "_res")]] <- residuals(ex)
  exposure[[length(exposure) + 1]] <- tibble(k = K, pollutant = p,
    r2_explained_by_space = summary(ex)$r.sq,
    sd_total = sd(dat[[p]]), sd_nonspatial = sd(residuals(ex)), iqr = IQRS[[p]])

  for (o in names(OUTCOMES)) {
    sm <- paste("+ s(x_km, y_km, k =", K, ")")
    specs <- list(
      "non-spatial" = list(f = paste(OUTCOMES[[o]], "~", p, "+", cov_rhs), v = p),
      "spatial GAM" = list(f = paste(OUTCOMES[[o]], "~", p, "+", cov_rhs, sm), v = p),
      "spatial+"    = list(f = paste(OUTCOMES[[o]], "~", paste0(p, "_res"), "+", cov_rhs, sm), v = paste0(p, "_res")))
    for (nm in names(specs)) {
      m <- gam(as.formula(specs[[nm]]$f), family = betar(link = "logit"), data = dat, method = "REML")
      results[[length(results) + 1]] <- bind_cols(
        tibble(k = K, outcome = o, pollutant = p, model = nm),
        ame_iqr_gam(m, dat, specs[[nm]]$v, IQRS[[p]]),
        tibble(p_value = summary(m)$p.table[specs[[nm]]$v, 4]))
    }
  }
}

write_csv(list_rbind(exposure), path_table("spatialplus_exposure_r2.csv"))
write_csv(list_rbind(results),  path_table("spatialplus_results.csv"))
