# UIH Task 3 — Post-fit Joinpoint QA (base R only)
# This script reads files; it does not refit or overwrite existing models.
# Run from the UIH repository root after Script 09:
# source("R/descriptive/qa/08_task3_joinpoint_qa.R")

path <- "output/tables/desc_joinpoint.csv"
if (!file.exists(path)) stop("File missing: ", path)
res <- read.csv(path, stringsAsFactors = FALSE, colClasses = c(county_fips = "character"))
req <- c("county_fips", "county_name", "site", "measure", "version",
         "estimate_type", "segment", "start_year", "end_year", "estimate", "lci", "uci")
if (!all(req %in% names(res))) stop("Missing columns: ", paste(setdiff(req, names(res)), collapse = ", "))
if (anyNA(res[, c("county_fips", "county_name", "site", "measure", "version",
                   "estimate_type", "start_year", "end_year", "estimate", "lci", "uci")])) {
  stop("Required results contain NA")
}
if (any(!is.finite(as.matrix(res[, c("start_year","end_year","estimate","lci","uci")])))) {
  stop("Non-finite result")
}
if (any(res$lci > res$estimate | res$estimate > res$uci)) stop("CI does not contain point estimate")
if (any(!res$version %in% c("all_years", "excl_2020"))) stop("Unexpected version")
if (any(!res$estimate_type %in% c("APC", "AAPC"))) stop("Unexpected estimate type")
if (any(!res$site %in% c("all_cancer", "lung"))) stop("Bladder must not enter Joinpoint")
if (nrow(res) != 46L) stop("Expected 46 rows from the final constrained fit, found ", nrow(res))

key_cols <- c("county_fips", "county_name", "site", "measure", "version")
group_key <- function(x) do.call(paste, c(x[key_cols], sep = "|"))
all_keys <- unique(group_key(res))
if (length(all_keys) != 16L) stop("Expected 16 model groups; found ", length(all_keys))

qa <- vector("list", length(all_keys))
for (j in seq_along(all_keys)) {
  x <- res[group_key(res) == all_keys[j], , drop = FALSE]
  p <- x[x$estimate_type == "APC", , drop = FALSE]
  a <- x[x$estimate_type == "AAPC", , drop = FALSE]
  if (nrow(a) != 1L || nrow(p) < 1L || nrow(p) > 4L) stop("Invalid APC/AAPC count in ", all_keys[j])
  p <- p[order(p$start_year), , drop = FALSE]
  if (abs(p$start_year[1] - 1999) > .0001 || abs(tail(p$end_year, 1) - 2022) > .0001 ||
      abs(a$start_year - 1999) > .0001 || abs(a$end_year - 2022) > .0001) {
    stop("Wrong full-period dates for ", all_keys[j])
  }
  if (nrow(p) > 1L && any(abs(p$end_year[-nrow(p)] - p$start_year[-1]) > .0001)) {
    stop("Discontinuous APC segments for ", all_keys[j])
  }
  included_years <- 1999:2022
  if (a$version[1] == "excl_2020") included_years <- included_years[included_years != 2020L]
  knots <- head(p$end_year, -1L)
ids <- vapply(included_years, function(yr) {
  as.integer(sum(yr > knots) + 1L)
}, integer(1))
counts <- tabulate(ids, nbins = nrow(p))
  avg_slope <- sum((p$end_year - p$start_year) / 23 * log1p(p$estimate/100))
  reconstructed <- 100 * expm1(avg_slope)
  discrepancy <- reconstructed - a$estimate[1]
  if (abs(discrepancy) > 0.0001) stop("AAPC/APC inconsistency in ", all_keys[j], ": ", discrepancy)
  qa[[j]] <- data.frame(
    county_fips = a$county_fips[1], county_name = a$county_name[1],
    site = a$site[1], measure = a$measure[1], version = a$version[1],
    n_joinpoints = nrow(p) - 1L,
    min_observations_per_segment = min(counts),
    segment_observations = paste(counts, collapse = ";"),
    joinpoints = if (nrow(p) > 1L) paste(round(p$end_year[-nrow(p)], 3), collapse = ";") else "none",
    AAPC = a$estimate[1], AAPC_lci = a$lci[1], AAPC_uci = a$uci[1],
    AAPC_CI_contains_zero = a$lci[1] <= 0 && a$uci[1] >= 0,
    AAPC_reconstruction_error = discrepancy,
    flag_short_segment = min(counts) < 4L,
    stringsAsFactors = FALSE
  )
}
qa <- do.call(rbind, qa)
qa <- qa[order(qa$county_name, qa$site, qa$measure, qa$version), ]
row.names(qa) <- NULL
out <- "output/tables/desc_joinpoint_qa.csv"
write.csv(qa, out, row.names = FALSE)
cat("\nTASK 3 QA: completed\n")
cat("Model groups:", nrow(qa), "| AAPC rows:", sum(res$estimate_type == "AAPC"),
    "| APC rows:", sum(res$estimate_type == "APC"), "\n")
cat("Models with fewer than 4 observed annual points in a segment:", sum(qa$flag_short_segment), "\n")
if (any(qa$flag_short_segment)) {
  cat("\nREVIEW BEFORE SUBMISSION:\n")
  print(qa[qa$flag_short_segment, c("county_name", "site", "measure", "version",
                                     "joinpoints", "segment_observations")], row.names = FALSE)
}
cat("\nAAPC by model:\n")
print(qa[, c("county_name", "site", "measure", "version", "AAPC", "AAPC_lci", "AAPC_uci")], row.names = FALSE)
cat("\nSaved QA results to: ", out, "\n", sep="")
cat("IMPORTANT: This is a numerical/structural QA, not an assessment of model-selection stability, residual autocorrelation, or statistical validity.\n")
