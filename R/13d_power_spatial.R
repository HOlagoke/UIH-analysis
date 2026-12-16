# ============================================================
# 13d_power_spatial.R — Simulation-based power that respects spatial structure
# (replaces the OLS pwr calculation in 07_spatial_moran.R).
# Outcomes are simulated from a fitted spatial beta GAM with a known pollutant
# effect and refitted 100 times per effect size. [~1 h]
#   power        share of refits with pollutant p < 0.05, whatever the sign
#   power_signed share with p < 0.05 and an estimate of the true (simulated)
#                sign; reported in the S-R6 Table. The two differ where the
#                estimator is biased (NO2 with depression and FMD; see 13e),
#                where power counts wrong-sign detections.
# ============================================================
source("R/13_setup_centroids.R"); COVARS <- COVARS_SPATIAL; suppressPackageStartupMessages(library(mgcv)); set.seed(2026)
cov <- paste(COVARS, collapse = " + "); NS <- 100
ame_target <- c(0.05, 0.10, 0.15, 0.20, 0.30, 0.45)   # percentage points per IQR
out <- list()
for (o in names(OUTCOMES)) {
  m0 <- gam(as.formula(paste(OUTCOMES[[o]], "~", cov, "+ s(x_km, y_km, k = 100)")), family = betar(), data = dat, method = "REML")
  eta0 <- predict(m0, type = "link"); phi <- m0$family$getTheta(TRUE)
  mu0 <- plogis(eta0)
  for (p in POLLUTANTS) {
    xc <- dat[[p]] - mean(dat[[p]])
    for (a in ame_target) {
      # beta on logit scale giving the target AME per IQR (derivative approximation)
      beta <- (a / 100) / (IQRS[[p]] * mean(mu0 * (1 - mu0)))
      hits <- 0; hits_signed <- 0; est <- numeric(NS)
      for (s in seq_len(NS)) {
        mu <- plogis(eta0 + beta * xc)
        d <- dat; d$ysim <- pmin(pmax(rbeta(nrow(d), mu * phi, (1 - mu) * phi), 1e-4), 1 - 1e-4)
        m1 <- gam(as.formula(paste("ysim ~", p, "+", cov, "+ s(x_km, y_km, k = 100)")), family = betar(), data = d, method = "REML")
        pt <- summary(m1)$p.table[p, ]
        hits <- hits + (pt[4] < 0.05); est[s] <- pt[1]
        hits_signed <- hits_signed + (pt[4] < 0.05 && sign(pt[1]) == sign(beta))
      }
      out[[length(out) + 1]] <- data.frame(outcome = o, pollutant = p, ame_target_pp = a, beta_logit = beta,
                                           power = hits / NS, power_signed = hits_signed / NS, mean_est = mean(est), n_sims = NS)
      print(tail(out, 1)[[1]])
    }
  }
}
res <- do.call(rbind, out); write_csv(res, path_table("power_spatial_sim.csv"))
