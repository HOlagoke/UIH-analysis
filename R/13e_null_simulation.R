# ============================================================
# 13e_null_simulation.R — How much of the NO2 estimate can spatial structure
# alone produce? Outcomes are simulated from the fitted spatial model with NO
# pollutant effect, then refitted with the pollutant.
# [~30 min]
# Seed kept from the external review so results can be compared with it.
# ============================================================
source("R/13_setup_centroids.R"); COVARS <- COVARS_SPATIAL; suppressPackageStartupMessages(library(mgcv)); set.seed(7)
cov <- paste(COVARS, collapse = " + "); NS <- 200; out <- list()
for (o in names(OUTCOMES)) {
  m0 <- gam(as.formula(paste(OUTCOMES[[o]], "~", cov, "+ s(x_km, y_km, k = 100)")), family = betar(), data = dat, method = "REML")
  mu <- fitted(m0); phi <- m0$family$getTheta(TRUE)
  for (p in POLLUTANTS) {
    est <- pv <- ame <- numeric(NS)
    for (s in seq_len(NS)) {
      d <- dat; d$ysim <- pmin(pmax(rbeta(nrow(d), mu * phi, (1 - mu) * phi), 1e-4), 1 - 1e-4)
      m1 <- gam(as.formula(paste("ysim ~", p, "+", cov, "+ s(x_km, y_km, k = 100)")), family = betar(), data = d, method = "REML")
      est[s] <- coef(m1)[p]; pv[s] <- summary(m1)$p.table[p, 4]
      d1 <- d; d1[[p]] <- d1[[p]] + IQRS[[p]]
      ame[s] <- mean(predict(m1, d1, type = "response") - predict(m1, d, type = "response")) * 100
    }
    out[[length(out) + 1]] <- data.frame(outcome = o, pollutant = p, n_sims = NS,
      mean_ame_under_null = mean(ame), sd_ame = sd(ame), q025 = quantile(ame, .025), q975 = quantile(ame, .975),
      false_pos_rate = mean(pv < 0.05), share_negative_sig = mean(pv < 0.05 & est < 0))
    print(tail(out, 1)[[1]])
  }
}
write_csv(do.call(rbind, out), path_table("null_simulation.csv"))
