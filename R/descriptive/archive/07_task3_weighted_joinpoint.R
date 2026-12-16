# Task 3 | Weighted segmented log-linear trend analysis (Joinpoint-style)
# UIH descriptive revisions | 2026-10-09
# Source: output/tables/desc_rates_ci.csv (224 rows, 192 annual + 32 bladder)
# Outputs: output/tables/desc_joinpoint.csv, model summary, predictions,
#          output/figures/desc_joinpoint_*.png, docs/desc_task3_joinpoint_method.md
# IMPORTANT: This is a segmented-package, BIC-selected R implementation,
# not an execution of the NCI Joinpoint Regression Program.

options(stringsAsFactors = FALSE)
input_file <- "output/tables/desc_rates_ci.csv"
if (!file.exists(input_file)) stop("Missing: ", input_file, ". Run Task 2 / bladder integration first.")
if (!requireNamespace("segmented", quietly = TRUE)) {
  stop("Package 'segmented' missing. Run install.packages('segmented') and retry.")
}
if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Package 'ggplot2' missing. Run install.packages('ggplot2') and retry.")
}

dir.create("output/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("docs", recursive = TRUE, showWarnings = FALSE)

all_rates <- read.csv(input_file, colClasses = c(county_fips = "character"), check.names = FALSE)
required <- c("county_fips", "county_name", "site", "measure", "year", "rate", "lci", "uci", "se")
if (!all(required %in% names(all_rates))) stop("Missing columns: ", paste(setdiff(required, names(all_rates)), collapse = ", "))
if (nrow(all_rates) != 224L) stop("Unexpected full file size: ", nrow(all_rates), "; expected 224 after bladder integration.")

annual <- all_rates[all_rates$site %in% c("all_cancer", "lung"), , drop = FALSE]
bladder <- all_rates[all_rates$site == "bladder", , drop = FALSE]
if (nrow(annual) != 192L || nrow(bladder) != 32L) {
  stop("Expected 192 annual rows and 32 bladder rows, found ", nrow(annual), " / ", nrow(bladder))
}
if (anyNA(annual[, required])) stop("NA detected in annual input columns")
if (!all(annual$county_fips %in% c("36059", "36103"))) stop("Unexpected FIPS")
if (!all(annual$county_name %in% c("Nassau", "Suffolk"))) stop("Unexpected county")
if (!all(annual$measure %in% c("incidence", "mortality"))) stop("Unexpected measure")
if (any(!is.finite(annual$rate) | !is.finite(annual$se) | annual$rate <= 0 | annual$se <= 0)) {
  stop("Nonpositive or nonfinite annual rate/SE")
}
if (any(!is.finite(annual$lci) | !is.finite(annual$uci) |
        annual$lci > annual$rate | annual$uci < annual$rate)) stop("Invalid confidence intervals")
keys <- c("county_fips", "site", "measure", "year")
if (anyDuplicated(annual[keys]) != 0L) stop("Duplicate annual county/site/measure/year combinations")

expected <- expand.grid(
  county_fips = c("36059", "36103"), site = c("all_cancer", "lung"),
  measure = c("incidence", "mortality"), year = 1999:2022,
  stringsAsFactors = FALSE
)
join_key <- function(df) paste(df$county_fips, df$site, df$measure, df$year, sep = "|")
if (!setequal(join_key(annual), join_key(expected))) stop("Missing or unexpected annual observations")

annual <- annual[order(annual$county_fips, annual$site, annual$measure, annual$year), , drop = FALSE]
cat("TASK 3 INPUT VALIDATION: PASS\n")
cat("Full rate rows:", nrow(all_rates), "| Annual rows:", nrow(annual), "| Bladder excluded:", nrow(bladder), "\n")
cat("Independent annual series: 8 | Models including/excluding 2020: 16\n\n")

# R package segmented::selgmented() selects among 0,1,2,3 unknown knots using BIC.
# WLS precision weights on log scale are 1 / (se / rate)^2 (delta method).
# min.nj=4 asks for >=4 data points in each fitted piece (subject to package fit).
# th=3 discourages breakpoints within 3 calendar years.
# Segmented slopes / CI are used for APC; segmented::aapc() additionally includes
# estimated breakpoint uncertainty in the AAPC variance conditional on model count.

pct <- function(z) 100 * expm1(z)

make_out_row <- function(g, version, type, segment, start, end, est, lo, hi) {
  if (any(!is.finite(c(est, lo, hi)))) stop("Nonfinite APC/AAPC coefficient or interval")
  if (lo > est || hi < est) stop("APC/AAPC CI does not contain estimate")
  data.frame(
    county_fips = as.character(g$county_fips[1]),
    county_name = as.character(g$county_name[1]),
    site = as.character(g$site[1]),
    measure = as.character(g$measure[1]),
    version = version, estimate_type = type,
    segment = if (is.na(segment)) NA_integer_ else as.integer(segment),
    start_year = as.numeric(start), end_year = as.numeric(end),
    estimate = pct(est), lci = pct(lo), uci = pct(hi),
    stringsAsFactors = FALSE
  )
}

fit_series <- function(g, version) {
  g <- g[order(g$year), , drop = FALSE]
  if (version == "excl_2020") g <- g[g$year != 2020L, , drop = FALSE]
  if (nrow(g) != if (version == "excl_2020") 23L else 24L) stop("Wrong series length")

  g$t <- g$year - 1999
  g$log_rate <- log(g$rate)
  g$log_se <- g$se / g$rate
  g$precision_w <- 1 / (g$log_se ^ 2)

  base_fit <- stats::lm(log_rate ~ t, data = g, weights = precision_w)
  selected <- tryCatch(
    segmented::selgmented(
      base_fit, seg.Z = ~t, Kmax = 3, type = "bic", return.fit = TRUE,
      control = segmented::seg.control(n.boot = 15, it.max = 80, min.nj = 4),
      th = 3, G = 1, check.dslope = TRUE, msg = FALSE, refit = TRUE,
      stop.if = 4
    ),
    error = function(e) stop(
      "Model fit failed [", g$county_name[1], " / ", g$site[1],
      " / ", g$measure[1], " / ", version, "]: ", conditionMessage(e)
    )
  )
  if (!inherits(selected, "lm")) stop("Selected model is not an lm/segmented object")

  is_seg <- inherits(selected, "segmented") && !is.null(selected$psi) && NROW(selected$psi) > 0
  knots <- if (is_seg) {
    pp <- selected$psi
    if (is.null(dim(pp))) stop("Unexpected selected$psi shape")
    val_col <- grep("^Est", colnames(pp))
    if (length(val_col) != 1L) stop("Cannot identify breakpoint estimates in fit$psi")
    sort(as.numeric(pp[, val_col])) + 1999
  } else numeric(0)
  if (length(knots) > 3 || any(diff(knots) <= 0) ||
      (length(knots) > 0 && any(knots <= 1999 | knots >= 2022))) {
    stop("Invalid estimated joinpoints")
  }

  # Obtain the per-segment slope estimates and confidence limits.
  if (length(knots) > 0) {
    ss <- segmented::slope(selected, parm = "t", conf.level = 0.95)$t
    if (is.null(dim(ss))) ss <- matrix(ss, nrow = 1L)
    ss <- as.matrix(ss)
    if (nrow(ss) != length(knots) + 1L || ncol(ss) < 4L) stop("Unexpected segmented::slope() structure")
    # For segmented::slope() the first column is Est.; the last two columns are CI bounds.
    slopes <- as.numeric(ss[, 1])
    lower <- as.numeric(ss[, ncol(ss) - 1L])
    upper <- as.numeric(ss[, ncol(ss)])
    av <- segmented::aapc(selected, parm = "t", exp.it = FALSE, conf.level = 0.95)
    av <- as.numeric(av)
    if (length(av) < 4L) stop("Unexpected segmented::aapc() structure")
    mean_slope <- av[1]; mean_lci <- av[3]; mean_uci <- av[4]
  } else {
    sm <- summary(selected)
    coef_table <- sm$coefficients
    slope_val <- unname(stats::coef(selected)["t"])
    slope_se <- as.numeric(coef_table["t", "Std. Error"])
    half_width <- stats::qt(0.975, df = stats::df.residual(selected)) * slope_se
    slopes <- slope_val; lower <- slope_val - half_width; upper <- slope_val + half_width
    mean_slope <- slope_val; mean_lci <- lower; mean_uci <- upper
  }

  borders <- c(1999, knots, 2022)
  out <- do.call(rbind, lapply(seq_along(slopes), function(i) {
    make_out_row(g, version, "APC", i, borders[i], borders[i + 1], slopes[i], lower[i], upper[i])
  }))
  out <- rbind(out, make_out_row(g, version, "AAPC", NA_integer_, 1999, 2022, mean_slope, mean_lci, mean_uci))

  obs <- g$rate
  fitted_log <- as.numeric(stats::fitted(selected))
  if (length(fitted_log) != nrow(g) || any(!is.finite(fitted_log))) stop("Fitted series invalid")
  lag1 <- if (length(fitted_log) > 2) stats::cor((g$log_rate - fitted_log)[-1],
                                                   (g$log_rate - fitted_log)[-nrow(g)]) else NA_real_
  diag <- data.frame(
    county_fips = g$county_fips[1], county_name = g$county_name[1],
    site = g$site[1], measure = g$measure[1], version = version,
    n = nrow(g), n_joinpoints = length(knots),
    joinpoint_years = if (length(knots)) paste(round(knots, 2), collapse = ";") else "none",
    residual_lag1_correlation = lag1,
    AAPC = pct(mean_slope), AAPC_lci = pct(mean_lci), AAPC_uci = pct(mean_uci),
    stringsAsFactors = FALSE
  )

  # Predictions are on the same 1999-2022 calendar year grid for both variants.
  grid <- data.frame(t = 0:23)
  preds <- as.numeric(stats::predict(selected, newdata = grid))
  if (length(preds) != 24L || any(!is.finite(preds))) stop("Invalid predict() output")
  pred_df <- data.frame(
    county_name = g$county_name[1], site = g$site[1], measure = g$measure[1],
    version = version, year = 1999:2022, fitted_rate = exp(preds),
    stringsAsFactors = FALSE
  )

  cat(sprintf("%-7s %-10s %-9s %-10s | knots=%s | AAPC=%+.2f%% (%.2f, %.2f)\n",
              g$county_name[1], g$site[1], g$measure[1], version,
              if (length(knots)) paste(round(knots, 1), collapse = ",") else "0",
              pct(mean_slope), pct(mean_lci), pct(mean_uci)))
  list(results = out, diagnostic = diag, predictions = pred_df)
}

model_results <- list(); diagnostics <- list(); model_preds <- list(); idx <- 0L
for (ff in c("36059", "36103")) {
  for (site_value in c("all_cancer", "lung")) {
    for (measure_value in c("incidence", "mortality")) {
      one <- annual[annual$county_fips == ff & annual$site == site_value &
                      annual$measure == measure_value, , drop = FALSE]
      if (nrow(one) != 24L) stop("Unexpected series length")
      for (v in c("all_years", "excl_2020")) {
        idx <- idx + 1L
        z <- fit_series(one, v)
        model_results[[idx]] <- z$results
        diagnostics[[idx]] <- z$diagnostic
        model_preds[[idx]] <- z$predictions
      }
    }
  }
}
results <- do.call(rbind, model_results)
diagnostics <- do.call(rbind, diagnostics)
predictions <- do.call(rbind, model_preds)
rownames(results) <- NULL
if (nrow(diagnostics) != 16L || nrow(results[results$estimate_type == "AAPC", ]) != 16L) {
  stop("Results incomplete: expected 16 model summaries and 16 AAPC estimates")
}
if (any(results$lci > results$estimate | results$uci < results$estimate)) stop("Bad intervals")

# AAPC sensitivity view (two versions side-by-side; not a formal paired significance test).
wide <- reshape(diagnostics[c("county_fips", "site", "measure", "version", "AAPC", "n_joinpoints")],
                idvar = c("county_fips", "site", "measure"), timevar = "version", direction = "wide")
wide$AAPC_difference_excl_minus_all <- wide$AAPC.excl_2020 - wide$AAPC.all_years

# Only save final output after all 16 analyses succeeded.
utils::write.csv(results, "output/tables/desc_joinpoint.csv", row.names = FALSE, na = "")
utils::write.csv(diagnostics, "output/tables/desc_joinpoint_model_summary.csv", row.names = FALSE)
utils::write.csv(wide, "output/tables/desc_joinpoint_sensitivity.csv", row.names = FALSE)
utils::write.csv(predictions, "output/tables/desc_joinpoint_fitted_rates.csv", row.names = FALSE)

# Diagnostic plots: data points are always all years; lines show both model versions.
for (cn in c("Nassau", "Suffolk")) {
  for (ss in c("all_cancer", "lung")) {
    for (mm in c("incidence", "mortality")) {
      pts <- annual[annual$county_name == cn & annual$site == ss & annual$measure == mm, ]
      lines <- predictions[predictions$county_name == cn & predictions$site == ss &
                             predictions$measure == mm, ]
      pts$covid <- ifelse(pts$year == 2020, "2020 (excluded in sensitivity)", "Other years")
      p <- ggplot2::ggplot(pts, ggplot2::aes(x = year, y = rate)) +
        ggplot2::geom_point(ggplot2::aes(shape = covid), size = 2.0, colour = "#525F6C") +
        ggplot2::geom_line(data = lines,
                           ggplot2::aes(x = year, y = fitted_rate, colour = version, linetype = version),
                           inherit.aes = FALSE, linewidth = 1) +
        ggplot2::scale_colour_manual(values = c(all_years = "#205781", excl_2020 = "#D87942")) +
        ggplot2::scale_linetype_manual(values = c(all_years = "solid", excl_2020 = "dashed")) +
        ggplot2::scale_shape_manual(values = c("Other years" = 16, "2020 (excluded in sensitivity)" = 4)) +
        ggplot2::scale_x_continuous(breaks = c(1999, 2004, 2009, 2014, 2019, 2022)) +
        ggplot2::labs(title = paste(cn, gsub("_", " ", ss), mm, "trend"),
                      subtitle = "Observed age-adjusted rates and weighted segmented fits",
                      x = "Year", y = "Rate per 100,000", colour = "Model", linetype = "Model", shape = "Data point",
                      caption = "BIC-selected segmented WLS; excludes bladder. The orange fit excludes 2020.") +
        ggplot2::theme_minimal(base_size = 11) +
        ggplot2::theme(legend.position = "bottom", plot.title = ggplot2::element_text(face = "bold"))
      figure_file <- paste0("output/figures/desc_joinpoint_", tolower(cn), "_", ss, "_", mm, ".png")
      ggplot2::ggsave(figure_file, plot = p, width = 9, height = 5.8, dpi = 300, bg = "white")
    }
  }
}

note <- c(
  "# Task 3 — Weighted segmented trend analysis (Joinpoint-style)",
  "",
  paste0("Generated: ", Sys.Date()),
  "",
  "## Input and eligibility",
  "- Source: output/tables/desc_rates_ci.csv (224 rows).",
  "- Analysis: 192 annual rate+SE observations, 2 counties × 2 cancer sites × 2 measures × 24 years.",
  "- Excluded: all 32 bladder 65+ three-year crude-rate rows; bladder is not appropriate for annual Joinpoint.",
  "",
  "## Estimation method",
  paste0("- R package: segmented, version ", as.character(utils::packageVersion("segmented"))),
  paste0("- R version: ", R.version.string),
  "- Model: log(rate) on year, continuous segmented weighted least squares.",
  "- Approximate log-scale SE = rate SE / rate (delta method); relative inverse-variance weights = 1 / log_SE^2.",
  "- Number of unknown joinpoints: 0-3; BIC selection using segmented::selgmented().",
  "- At least 4 observations per segment requested (min.nj = 4); 3-year breakpoint separation requested (th = 3).",
  "- APC = 100*(exp(segment log-slope)-1).",
  "- AAPC = 100*(exp(duration-weighted average log-slope)-1), from segmented::aapc().",
  "- 95% CI from segmented::slope() and segmented::aapc(); the latter accounts for uncertainty of fitted knot locations within the selected breakpoint count.",
  "- Model selection uncertainty and potential temporal residual correlation are NOT fully incorporated into these confidence intervals.",
  "- Both all_years and excl_2020 use the fixed 1999–2022 full-interval AAPC range; exclusion removes one observation, not one calendar year from the AAPC denominator.",
  "- This is an R segmented implementation, NOT the NCI Joinpoint Regression Program and NOT its permutation test.",
  "- Do not describe the CI from the plotted raw-rate Gamma method as trend APC/AAPC CIs: they are different estimands.",
  "- All-cancer / lung age-specific missing deaths were zero-filled in the legacy pipeline (Task 4); interpret mortality trends with this limitation.",
  "",
  "## Outputs",
  "- output/tables/desc_joinpoint.csv: requested long-format APC and AAPC estimates and 95% CI.",
  "- output/tables/desc_joinpoint_model_summary.csv: selected breakpoints and residual lag-1 correlation.",
  "- output/tables/desc_joinpoint_sensitivity.csv: AAPC comparison between all_years and excl_2020.",
  "- output/tables/desc_joinpoint_fitted_rates.csv: plot-ready fitted rates.",
  "- output/figures/desc_joinpoint_*.png: eight diagnostic figures.",
  "",
  "## Cautions for paper revision",
  "- AAPC comparison between Nassau and Suffolk is descriptive here, not an inferential hypothesis test of equality.",
  "- Breakpoint locations may be fractional years. They are left numeric (not rounded to an integer) in result columns.",
  "- The 2020 dip may change selected breakpoints and AAPC; inspect sensitivity output before making claims.",
  "- The appropriate journal Methods should state BIC model selection, R package/version, error/weight assumptions, and residual caveats.",
  "",
  "## Sources",
  "- https://cran.r-project.org/package=segmented",
  "- https://surveillance.cancer.gov/joinpoint/",
  "- https://search.r-project.org/CRAN/refmans/segmented/html/aapc.html"
)
writeLines(note, "docs/desc_task3_joinpoint_method.md", useBytes = TRUE)

cat("\nTASK 3: SUCCESS\n")
cat("16/16 weighted segmented models fitted\n")
cat("AAPC rows:", sum(results$estimate_type == "AAPC"), "| APC rows:", sum(results$estimate_type == "APC"), "\n")
cat("Final result: output/tables/desc_joinpoint.csv\n")
cat("Sensitivity: output/tables/desc_joinpoint_sensitivity.csv\n")
cat("Diagnostic figures: 8 / 8 in output/figures/\n")
cat("Methods: docs/desc_task3_joinpoint_method.md\n\n")
print(diagnostics[, c("county_name", "site", "measure", "version", "n_joinpoints", "AAPC", "AAPC_lci", "AAPC_uci")], row.names = FALSE)
