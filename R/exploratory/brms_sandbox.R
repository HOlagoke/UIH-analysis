renv::snapshot()

library(dplyr)
library(betareg)
library(brms)
library(sf)
library(spdep)
library(tigris)
options(tigris_use_cache = TRUE)

source("R/00_setup.R")
dat <- read_analytic()

dat <- dat |>
  mutate(log_density = log(density))

summary(dat[, c("cancer_prop", "pm25", "log_density",
                "deprivation_index", "pct_nh_black",
                "pct_hispanic", "pct_age65")])

f_ns <- cancer_prop ~ pm25 + log_density + deprivation_index +
  pct_nh_black + pct_hispanic + pct_age65

# The model you already know
fit_br <- betareg(f_ns, data = dat)

# The same model in brms, non-spatial
fit_bm <- brm(
  f_ns, family = Beta(), data = dat,
  chains = 4, iter = 2000, cores = 4, seed = 2026,
  init = 0,
  file = "output/models/sandbox_cancer_pm25_ns",
  file_refit = "on_change"
)

coef(fit_br)
fixef(fit_bm)

summary(fit_bm)

tr_geo <- tracts(state = "NY", county = c("059", "103"),
                 year = 2010, cb = TRUE) |>
  mutate(geoid = substr(GEO_ID, 10, 20)) |>
  filter(geoid %in% dat$geoid) |>
  arrange(geoid)

nb <- poly2nb(tr_geo, queen = TRUE)
W  <- nb2mat(nb, style = "B")
rownames(W) <- tr_geo$geoid

# Checks
nrow(W)                            # should be 598
n.comp.nb(nb)$nc                   # should be 1
sum(card(nb) == 0)                 # should be 0
stopifnot(setequal(rownames(W), dat$geoid))

fit_sp <- brm(
  cancer_prop ~ pm25 + log_density + deprivation_index +
    pct_nh_black + pct_hispanic + pct_age65 +
    car(W, gr = geoid, type = "bym2"),
  family = Beta(), data = dat, data2 = list(W = W),
  chains = 4, iter = 4000, cores = 4, seed = 2026,
  init = 0,
  file = "output/models/sandbox_cancer_pm25_sp_4k",
  file_refit = "on_change"
)

summary(fit_sp)

round(rhat(fit_sp), 4)[c("b_Intercept", "b_log_density", "rhocar", "sdcar")]

sum(nuts_params(fit_sp)$Parameter == "divergent__" &
      nuts_params(fit_sp)$Value == 1)

library(dplyr)
library(brms)
library(sf)
library(spdep)
library(tigris)
options(tigris_use_cache = TRUE)

source("R/00_setup.R")
dat <- read_analytic() |> mutate(log_density = log(density))

fit_bm <- readRDS("output/models/sandbox_cancer_pm25_ns.rds")
fit_sp <- readRDS("output/models/sandbox_cancer_pm25_sp_4k.rds")

# Rebuild the neighbor map (needed for Moran's I)
tr_geo <- tracts(state = "NY", county = c("059", "103"),
                 year = 2010, cb = TRUE) |>
  mutate(geoid = substr(GEO_ID, 10, 20)) |>
  filter(geoid %in% dat$geoid) |>
  arrange(geoid)
nb <- poly2nb(tr_geo, queen = TRUE)
lw <- nb2listw(nb, style = "W")

np <- nuts_params(fit_sp)
sum(np$Parameter == "divergent__" & np$Value == 1)

dat_ord <- dat |> arrange(geoid)   # match the map's tract order

res_ns <- residuals(fit_bm, newdata = dat_ord)[, "Estimate"]
res_sp <- residuals(fit_sp, newdata = dat_ord)[, "Estimate"]

moran.test(res_ns, lw)
moran.test(res_sp, lw)

loo_ns <- loo(fit_bm)
loo_sp <- loo(fit_sp)

loo_compare(loo_ns, loo_sp)

loo::pareto_k_ids(loo_sp, threshold = 0.7)
dat_ord$geoid[loo::pareto_k_ids(loo_sp, threshold = 0.7)]

identical(dat$geoid, dat_ord$geoid)

dat$geoid[loo::pareto_k_ids(loo_sp, threshold = 0.7)]

flagged <- dat$geoid[loo::pareto_k_ids(loo_sp, threshold = 0.7)]

dat |>
  filter(geoid %in% flagged) |>
  select(geoid, total_pop_est, cancer_prop, pm25,
         density, deprivation_index, pct_age65)

summary(dat[, c("total_pop_est", "cancer_prop", "pm25",
                "density", "deprivation_index", "pct_age65")])

dat |>
  filter(pct_age65 > 100) |>
  select(geoid, total_pop_est, pct_age65)

analytic_final <- analytic_final |>
  mutate(
    flag_age65_capped     = pct_age65 > 100,
    flag_uninsured_capped = pct_uninsured > 100,
    pct_age65     = pmin(pct_age65, 100),
    pct_uninsured = pmin(pct_uninsured, 100)
  )

stopifnot(all(analytic_final$pct_age65 <= 100))
stopifnot(all(analytic_final$pct_uninsured <= 100))

source("run_all.R")

analytic_final <- read_analytic()

max(analytic_final$pct_age65)              # should be 100
max(analytic_final$pct_uninsured)          # should be 100
sum(analytic_final$flag_age65_capped)      # should be 1
sum(analytic_final$flag_uninsured_capped)  # should be 2


lines <- readLines("R/04_merge_and_deprivation.R")
grep("pmin|write_csv\\(analytic_final", lines)

analytic_final <- analytic_final |>
  mutate(
    flag_age65_capped = pct_age65 > 100,
    pct_age65 = pmin(pct_age65, 100)
  )

stopifnot(all(analytic_final$pct_age65 <= 100))

grep("pmin|write_csv\\(analytic_final", readLines("R/04_merge_and_deprivation.R"))

dat <- read_analytic()
dat |>
  filter(pct_uninsured > 100) |>
  select(geoid, total_pop_est, pct_uninsured)

grep("unins", readLines("R/01_pull_acs.R"), value = TRUE)

grep("matches\\(", readLines("R/01_pull_acs.R"), value = TRUE)

# Session → Restart R
source("run_all.R")

dat <- read_analytic()
max(dat$pct_age65)
max(dat$pct_uninsured)
summary(dat[, c("pct_age65", "pct_uninsured", "density")])

source("R/00_setup.R")
dat <- read_analytic() |> mutate(log_density = log(density))

tr_geo <- tracts(state = "NY", county = c("059", "103"),
                 year = 2010, cb = TRUE) |>
  mutate(geoid = substr(GEO_ID, 10, 20)) |>
  filter(geoid %in% dat$geoid) |>
  arrange(geoid)
nb <- poly2nb(tr_geo, queen = TRUE)
W  <- nb2mat(nb, style = "B"); rownames(W) <- tr_geo$geoid
lw <- nb2listw(nb, style = "W")
stopifnot(setequal(rownames(W), dat$geoid))

f <- cancer_prop ~ pm25 + log_density + deprivation_index +
  pct_nh_black + pct_hispanic + pct_age65

fit_bm2 <- brm(f, family = Beta(), data = dat,
               chains = 4, iter = 2000, cores = 4, seed = 2026, init = 0,
               file = "output/models/sandbox_cancer_pm25_ns_v2", file_refit = "on_change")

fit_sp2 <- brm(update(f, . ~ . + car(W, gr = geoid, type = "bym2")),
               family = Beta(), data = dat, data2 = list(W = W),
               chains = 4, iter = 4000, cores = 4, seed = 2026, init = 0,
               file = "output/models/sandbox_cancer_pm25_sp_v2", file_refit = "on_change")
# 1. Converged?
max(rhat(fit_sp2))
np <- nuts_params(fit_sp2)
sum(np$Parameter == "divergent__" & np$Value == 1)
summary(fit_sp2)

# 2. Before vs after the data fix — the age coefficient should move most
old <- readRDS("output/models/sandbox_cancer_pm25_sp_4k.rds")
round(cbind(old = fixef(old)[, "Estimate"],
            new = fixef(fit_sp2)[, "Estimate"]), 4)

r <- rhat(fit_sp2)
head(sort(r, decreasing = TRUE), 10)

dat <- dat |>
  mutate(across(c(log_density, deprivation_index, pct_nh_black,
                  pct_hispanic, pct_age65),
                ~ as.numeric(scale(.x)), .names = "{.col}_z"))

f_z <- cancer_prop ~ pm25 + log_density_z + deprivation_index_z +
  pct_nh_black_z + pct_hispanic_z + pct_age65_z

fit_sp3 <- brm(update(f_z, . ~ . + car(W, gr = geoid, type = "bym2")),
               family = Beta(), data = dat, data2 = list(W = W),
               chains = 4, iter = 4000, cores = 4, seed = 2026, init = 0,
               control = list(adapt_delta = 0.95),
               file = "output/models/sandbox_cancer_pm25_sp_v3", file_refit = "on_change")

max(rhat(fit_sp3))
summary(fit_sp3)

r <- rhat(fit_sp3)
head(sort(r, decreasing = TRUE), 5)

fit_sp3b <- update(fit_sp3, iter = 6000, cores = 4,
                   file = "output/models/sandbox_cancer_pm25_sp_v3_6k")
max(rhat(fit_sp3b))
summary(fit_sp3b)$cor_pars

# Divergences
np <- nuts_params(fit_sp3b)
sum(np$Parameter == "divergent__" & np$Value == 1)

# Non-spatial comparison model, same standardized covariates
fit_ns3 <- brm(f_z, family = Beta(), data = dat,
               chains = 4, iter = 2000, cores = 4, seed = 2026, init = 0,
               file = "output/models/sandbox_cancer_pm25_ns_v3", file_refit = "on_change")

# Moran's I on residuals
dat_ord <- dat |> arrange(geoid)
moran.test(residuals(fit_ns3,  newdata = dat_ord)[, "Estimate"], lw)
moran.test(residuals(fit_sp3b, newdata = dat_ord)[, "Estimate"], lw)

# LOO
loo_compare(loo(fit_ns3), loo(fit_sp3b))

source("R/00_setup.R")
source("R/02_clean_places.R")
grep("checkup", names(readr::read_csv(places_raw_path, n_max = 1)),
     ignore.case = TRUE, value = TRUE)

# Session → Restart R
source("run_all.R")
dat <- read_analytic()
summary(dat$checkup_crude_prev)

# Session → Restart R
source("run_all.R")
dat <- read_analytic()
summary(dat$colon_screen_crude_prev)

source("run_all.R")
dat <- read_analytic()
summary(dat$mammouse_crude_prev)

sapply(dat[, c("checkup_crude_prev", "colon_screen_crude_prev",
               "mammouse_crude_prev")],
       function(x) round(100 * sd(x) / mean(x), 1))

dat <- dat |>
  mutate(log_density = log(density)) |>
  mutate(across(c(log_density, deprivation_index, pct_nh_black,
                  pct_hispanic, pct_age65),
                ~ as.numeric(scale(.x)), .names = "{.col}_z"))

get_prior(update(f_z, . ~ . + car(W, gr = geoid, type = "bym2")),
          family = Beta(), data = dat, data2 = list(W = W))


