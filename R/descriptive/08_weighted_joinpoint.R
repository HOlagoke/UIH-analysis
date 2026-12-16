# UIH / Descriptive analysis | Weighted piecewise log-linear regression
# Final constrained trend model selected for the manuscript.
# Does NOT overwrite desc_joinpoint.csv; finalization is handled by Script 09.
# Run from the UIH repository root: source('R/descriptive/08_weighted_joinpoint.R')
# Uses BASE R only; fits weighted, continuous log-linear splines with year-grid knots.
# All models: 0-3 knots, BIC selection, >=4 *distinct observed years* in EACH segment.
# IMPORTANT: Not the NCI Joinpoint software; CIs are conditional on selected knots.

options(stringsAsFactors = FALSE)
infile <- 'output/tables/desc_rates_ci.csv'
if (!file.exists(infile)) stop('Missing: ', infile)
d <- read.csv(infile, colClasses = c(county_fips='character'))
needed <- c('county_fips','county_name','site','measure','year','rate','lci','uci','se')
if (!all(needed %in% names(d))) stop('Missing columns: ',paste(setdiff(needed,names(d)),collapse=', '))
a <- d[d$site %in% c('all_cancer','lung'), , drop=FALSE]
if (nrow(a)!=192L || nrow(d[d$site=='bladder', ,drop=FALSE])!=32L) {
  stop('Expected 192 annual rows and 32 bladder pooled rows.')
}
if (anyNA(a[,needed]) || any(!is.finite(a$rate)) || any(!is.finite(a$se)) ||
    any(a$rate<=0) || any(a$se<=0) || any(a$lci>a$rate) || any(a$uci<a$rate)) {
  stop('Missing/nonpositive/inconsistent annual rates, CIs or SEs.')
}
if (anyDuplicated(a[c('county_fips','site','measure','year')])) stop('Duplicate annual observations.')
if (!identical(sort(unique(as.integer(a$year))),1999:2022)) stop('Unexpected annual range.')
if (any(!a$county_fips %in% c('36059','36103')) ||
    any(!a$measure %in% c('incidence','mortality'))) stop('Invalid group identifiers.')

# Assign each observed year to exactly one segment. A year equal to a knot
# belongs to the segment on the LEFT. No boundary year is double counted.
segment_counts <- function(years, knots) {
  if (!length(knots)) return(as.integer(length(years)))
  ids <- vapply(years, function(yr) as.integer(sum(yr > knots)+1L), integer(1))
  tabulate(ids, nbins=length(knots)+1L)
}

# Fit a candidate by WLS on the log-rate scale. Years of joinpoints are
# restricted to integer OBSERVED years, rather than arbitrary decimal years.
# We add one extra BIC penalty for each knot searched on the year grid.
fit_candidate <- function(g, knots) {
  years <- as.integer(g$year)
  ct <- segment_counts(years, knots)
  if (min(ct)<4L) return(NULL)
  k <- length(knots)
  n <- length(years)
  yy <- log(g$rate)
  ww <- (g$rate/g$se)^2
  X <- cbind(Intercept=rep(1,n), t=years-1999)
  if (k) {
    hinges <- vapply(knots, function(z) pmax(years-z,0),numeric(n))
    X <- cbind(X, matrix(hinges,nrow=n,ncol=k))
    colnames(X)[-c(1,2)] <- paste0('hinge_',seq_len(k))
  }
  WX <- X*sqrt(ww)
  wy <- yy*sqrt(ww)
  f <- lm.fit(x=WX,y=wy)
  p <- ncol(X)
  if (f$rank != p || any(!is.finite(f$coefficients))) return(NULL)
  rss <- sum(f$residuals^2)
  if (!is.finite(rss) || rss<=0 || n<=p) return(NULL)
  # Relative BIC for WLS candidates with the SAME observations and weights:
  # coefficient parameters p + additional k selected grid-knot locations.
  bic <- n*log(rss/n)+(p+k)*log(n)
  list(knots=knots, fit=f, X=X, WX=WX, w=ww, rss=rss, bic=bic, n=n, p=p,
       counts=ct, yy=yy, years=years)
}

pct <- function(z) 100*expm1(z)
make_interval <- function(z, V, L, crit) {
  est <- sum(L*z)
  se <- sqrt(as.numeric(t(L)%*%V%*%L))
  if (!is.finite(se) || se<0) stop('Unusable standard error in WLS result')
  c(est=pct(est), lci=pct(est-crit*se), uci=pct(est+crit*se))
}
run_one <- function(g, version) {
  g <- g[order(g$year), ,drop=FALSE]
  if (version=='excl_2020') g <- g[g$year != 2020L, ,drop=FALSE]
  n <- nrow(g)
  expected_n <- if (version=='excl_2020') 23L else 24L
  if (n != expected_n) stop('Bad time series length')
  year_candidates <- sort(unique(as.integer(g$year)))
  year_candidates <- year_candidates[year_candidates>1999 & year_candidates<2022]
  best <- NULL
  count_admissible <- integer(4)
  bic_best_by_k <- rep(NA_real_,4)
  for (k in 0:3) {
    combs <- if (k==0L) list(numeric(0)) else combn(year_candidates,k,simplify=FALSE)
    for (knots in combs) {
      fit <- fit_candidate(g,knots)
      if (is.null(fit)) next
      count_admissible[k+1L] <- count_admissible[k+1L]+1L
      if (is.na(bic_best_by_k[k+1L]) || fit$bic < bic_best_by_k[k+1L]) {
        bic_best_by_k[k+1L] <- fit$bic
      }
      # Strict < tie-break: fewer knots win because k loops increasing.
      if (is.null(best) || fit$bic < best$bic - 1e-8) best <- fit
    }
  }
  if (is.null(best)) stop('No admissible model for ',g$county_name[1],'/ ',g$site[1])
  knots <- best$knots; k <- length(knots); p <- best$p
  coefs <- best$fit$coefficients
  sigma2 <- best$rss/(best$n-p)
  V <- sigma2 * solve(crossprod(best$WX))
  crit <- qt(0.975,df=best$n-p)
  bounds <- c(1999,knots,2022)
  key <- data.frame(county_fips=g$county_fips[1],county_name=g$county_name[1],
                    site=g$site[1],measure=g$measure[1],version=version)
  result <- vector('list',k+2L)
  for (j in seq_len(k+1L)) {
    L <- rep(0,p); L[2] <- 1
    if (j>1L) L[3:(j+1L)] <- 1
    iv <- make_interval(coefs,V,L,crit)
    result[[j]] <- cbind(key,estimate_type='APC',segment=j,
                         start_year=bounds[j],end_year=bounds[j+1L],
                         estimate=iv[['est']],lci=iv[['lci']],uci=iv[['uci']])
  }
  # Full 1999-2022 AAPC; maintains the 23-year span when 2020 is excluded.
  L <- rep(0,p); L[2] <- 1
  if (k) L[3:p] <- (2022-knots)/23
  av <- make_interval(coefs,V,L,crit)
  result[[k+2L]] <- cbind(key,estimate_type='AAPC',segment=NA_integer_,
                          start_year=1999,end_year=2022,
                          estimate=av[['est']],lci=av[['lci']],uci=av[['uci']])
  res <- do.call(rbind,result)
  rownames(res) <- NULL
  fit_log <- drop(best$X%*%coefs)
  err <- best$yy-fit_log
  adjacent <- which(diff(best$years)==1L)
  lag1 <- if (length(adjacent)>=3L) cor(err[adjacent],err[adjacent+1L]) else NA_real_
  diag <- cbind(key,n=n,n_joinpoints=k,
                joinpoint_years=if(k) paste(knots,collapse=';') else 'none',
                segment_observations=paste(best$counts,collapse=';'),
                min_observations_per_segment=min(best$counts),
                bic=best$bic,residual_lag1_correlation=lag1,
                AAPC=av[['est']],AAPC_lci=av[['lci']],AAPC_uci=av[['uci']])
  choices <- cbind(key[c('county_fips','county_name','site','measure','version')][rep(1,4),,drop=FALSE],
                   candidate_joinpoints=0:3,
                   admissible_models=count_admissible,
                   best_bic=bic_best_by_k)
  cat(sprintf('%-7s %-10s %-9s %-10s | knots=%-12s | n.min=%d | AAPC=%+.3f%%\n',
      g$county_name[1],g$site[1],g$measure[1],version,
      if(k) paste(knots,collapse=';') else 'none',min(best$counts),av[['est']]))
  list(result=res,diag=diag,choices=choices)
}

all_res <- list(); all_diag <- list(); all_choices <- list(); ii <- 0L
for (fips in c('36059','36103')) {
  for (site in c('all_cancer','lung')) {
    for (measure in c('incidence','mortality')) {
      g <- a[a$county_fips==fips & a$site==site & a$measure==measure,,drop=FALSE]
      if (nrow(g)!=24L) stop('Incomplete 24-year series')
      for (v in c('all_years','excl_2020')) {
        ii <- ii+1L
        one <- run_one(g,v)
        all_res[[ii]] <- one$result
        all_diag[[ii]] <- one$diag
        all_choices[[ii]] <- one$choices
      }
    }
  }
}
res <- do.call(rbind,all_res)
diag <- do.call(rbind,all_diag)
choices <- do.call(rbind,all_choices)
if (nrow(diag)!=16L || sum(res$estimate_type=='AAPC')!=16L ||
    any(diag$min_observations_per_segment<4L) ||
    any(res$lci>res$estimate | res$estimate>res$uci)) stop('Final constrained QA failed')

# Compare AAPC with the previous (unconstrained) output, if present.
compare <- NULL
old_file <- 'output/tables/archive/desc_joinpoint_v07_backup.csv'
if (file.exists(old_file)) {
  old <- read.csv(old_file,colClasses=c(county_fips='character'))
  old <- old[old$estimate_type=='AAPC',c('county_fips','site','measure','version','estimate')]
  names(old)[5] <- 'AAPC_original'
  new <- res[res$estimate_type=='AAPC',c('county_fips','county_name','site','measure','version','estimate','lci','uci')]
  names(new)[6:8] <- c('AAPC_constrained','lci_constrained','uci_constrained')
  compare <- merge(new,old,by=c('county_fips','site','measure','version'),all.x=TRUE,sort=FALSE)
  compare$change_percentage_points <- compare$AAPC_constrained-compare$AAPC_original
}

# Save the final constrained model results for validation and finalization by Script 09.
dir.create('output/tables',recursive=TRUE,showWarnings=FALSE)
dir.create('docs',recursive=TRUE,showWarnings=FALSE)
write.csv(res,'output/tables/desc_joinpoint_constrained.csv',row.names=FALSE,na='')
write.csv(diag,'output/tables/desc_joinpoint_constrained_models.csv',row.names=FALSE)
write.csv(choices,'output/tables/desc_joinpoint_constrained_bic.csv',row.names=FALSE)
if (!is.null(compare)) write.csv(compare,'output/tables/desc_joinpoint_constrained_comparison.csv',row.names=FALSE)

note <- c(
 '# Descriptive analysis — Final constrained Joinpoint-style regression',
 '',
 paste('Generated on',Sys.Date()),
 paste('R version:',R.version.string),
 'Software: base R weighted least-squares regression (no segmented package required).',
 'All-cancer and lung only: eight series, two versions per series (16 models).',
 'Continuous piecewise log-linear splines with 0-3 candidate joinpoints.',
 'Joinpoints restricted to observed integer calendar years, not continuous decimal-valued years.',
 'Every candidate must have >=4 DISTINCT observed years in EACH nonoverlapping segment.',
 'Candidate solutions selected via custom Gaussian weighted BIC: n*log(WRSS/n)+(p+k)*log(n),',
 'where p=2+k regression coefficients, k=number of searched knot locations.',
 'Weights on log scale: (rate/se)^2 (delta approximation).',
 'APC=100*(exp(segment log slope)-1).',
 'AAPC averages segment log slopes over the full 1999-2022 23-year span.',
 'CI: standard WLS covariance and t critical values with n-p degrees of freedom.',
 'IMPORTANT: CI conditional on selected knots; does NOT incorporate model-selection or breakpoint-location uncertainty.',
 'This is not the official NCI Joinpoint Regression Program and is not numerically identical',
 'to the previous segmented::selgmented continuous-knot/BIC method.',
 'Script 09 validates and finalizes the selected constrained results as desc_joinpoint.csv.',
 'Residual lag-1 diagnostics use pairs of ACTUALLY consecutive calendar years (2019-2021 is skipped in excl_2020).',
 '',
 'Review all AAPC changes, the BIC candidate table, and CI assumptions.'
)
writeLines(note,'docs/desc_task3_constrained_review.md')
cat('\nCONSTRAINED REANALYSIS: SUCCESS\n')
cat('Models:',nrow(diag),'/ 16; all >=4 observations per segment.\n')
cat('Result: output/tables/desc_joinpoint_constrained.csv\n')
if (!is.null(compare)) {
  cat('Comparison: output/tables/desc_joinpoint_constrained_comparison.csv\n')
} else {
  cat('Historical comparison skipped: archived model results not available.\n')
}
cat('Notes: docs/desc_task3_constrained_review.md\n')
