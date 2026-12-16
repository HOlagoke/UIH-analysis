dat <- dat |>
  mutate(log_density = log(density)) |>
  mutate(across(c(log_density, deprivation_index, pct_nh_black,
                  pct_hispanic, pct_age65),
                ~ as.numeric(scale(.x)), .names = "{.col}_z"))

get_prior(update(f_z, . ~ . + car(W, gr = geoid, type = "bym2")),
          family = Beta(), data = dat, data2 = list(W = W))

priors <- c(
  prior(normal(0, 1),   class = "b"),
  prior(normal(0, 0.5), class = "sdcar")
)

fit_prior <- brm(
  update(f_z, . ~ . + car(W, gr = geoid, type = "bym2")),
  family = Beta(), data = dat, data2 = list(W = W),
  prior = priors, sample_prior = "only",
  chains = 4, iter = 2000, cores = 4, seed = 2026, init = 0,
  file = "output/models/sandbox_prior_predictive", file_refit = "on_change"
)

pp <- posterior_predict(fit_prior, ndraws = 200)
quantile(as.vector(pp), c(0.025, 0.25, 0.5, 0.75, 0.975))
mean(pp < 0.01 | pp > 0.99)

priors <- c(
  prior(normal(0, 1),       class = "b"),
  prior(normal(0, 0.5),     class = "sdcar"),
  prior(exponential(0.001), class = "phi")
)

fit_prior2 <- brm(
  update(f_z, . ~ . + car(W, gr = geoid, type = "bym2")),
  family = Beta(), data = dat, data2 = list(W = W),
  prior = priors, sample_prior = "only",
  chains = 4, iter = 2000, cores = 4, seed = 2026, init = 0,
  file = "output/models/sandbox_prior_predictive_v2", file_refit = "on_change"
)

pp2 <- posterior_predict(fit_prior2, ndraws = 200)
quantile(as.vector(pp2), c(0.025, 0.25, 0.5, 0.75, 0.975))
mean(pp2 < 0.01 | pp2 > 0.99)

priors <- c(
  prior(normal(-2, 1),      class = "Intercept"),
  prior(normal(0, 1),       class = "b"),
  prior(normal(0, 0.5),     class = "sdcar"),
  prior(exponential(0.001), class = "phi")
)

fit_prior3 <- brm(
  update(f_z, . ~ . + car(W, gr = geoid, type = "bym2")),
  family = Beta(), data = dat, data2 = list(W = W),
  prior = priors, sample_prior = "only",
  chains = 4, iter = 2000, cores = 4, seed = 2026, init = 0,
  file = "output/models/sandbox_prior_predictive_v3", file_refit = "on_change"
)

pp3 <- posterior_predict(fit_prior3, ndraws = 200)
quantile(as.vector(pp3), c(0.025, 0.25, 0.5, 0.75, 0.975))
mean(pp3 < 0.01 | pp3 > 0.99)

priors <- c(
  prior(normal(-2, 1),      class = "Intercept"),
  prior(normal(0, 0.5),     class = "b"),
  prior(normal(0, 1),       class = "b", coef = "pm25"),
  prior(normal(0, 0.5),     class = "sdcar"),
  prior(exponential(0.001), class = "phi")
)

fit_prior4 <- brm(
  update(f_z, . ~ . + car(W, gr = geoid, type = "bym2")),
  family = Beta(), data = dat, data2 = list(W = W),
  prior = priors, sample_prior = "only",
  chains = 4, iter = 2000, cores = 4, seed = 2026, init = 0,
  file = "output/models/sandbox_prior_predictive_v4", file_refit = "on_change"
)

pp4 <- posterior_predict(fit_prior4, ndraws = 200)
quantile(as.vector(pp4), c(0.025, 0.25, 0.5, 0.75, 0.975))
mean(pp4 < 0.01 | pp4 > 0.99)
