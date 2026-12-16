# UIH descriptive revision — finalize Task 3
# Run from the UIH repository root after 08_weighted_joinpoint.R. Do not run archived Joinpoint scripts afterward.
input <- "output/tables/desc_joinpoint_constrained.csv"
output <- "output/tables/desc_joinpoint.csv"
if (!file.exists(input)) stop("Missing: ",input)
d <- read.csv(input, colClasses=c(county_fips="character"))
cols <- c("county_fips","county_name","site","measure","version",
          "estimate_type","segment","start_year","end_year",
          "estimate","lci","uci")
if (!identical(names(d),cols) || nrow(d)!=46L) stop("Unexpected table structure.")
if (anyNA(d[,setdiff(cols,"segment")]) ||
    any(!is.finite(d$estimate)|!is.finite(d$lci)|!is.finite(d$uci)) ||
    any(d$lci>d$estimate | d$estimate>d$uci)) stop("Invalid estimates or CI.")
if (any(!d$county_fips %in% c("36059","36103")) ||
    any(!d$site %in% c("all_cancer","lung")) ||
    any(!d$measure %in% c("incidence","mortality")) ||
    any(!d$version %in% c("all_years","excl_2020")) ||
    any(!d$estimate_type %in% c("APC","AAPC"))) stop("Unexpected group label.")
keys <- c("county_fips","site","measure","version")
groups <- split(d, interaction(d[keys],drop=TRUE))
if (length(groups)!=16L) stop("Expected 16 model groups.")
for (g in groups) {
  apc <- g[g$estimate_type=="APC",,drop=FALSE]
  aapc <- g[g$estimate_type=="AAPC",,drop=FALSE]
  apc <- apc[order(apc$segment),,drop=FALSE]
  if (nrow(aapc)!=1L || nrow(apc)<1L || nrow(apc)>4L)
    stop("Invalid APC/AAPC count.")
  if (anyNA(apc$segment) || !all(is.na(aapc$segment)) ||
      !identical(as.integer(apc$segment),seq_len(nrow(apc))))
    stop("Invalid segment numbers.")
  if (apc$start_year[1]!=1999L ||
      tail(apc$end_year,1)!=2022L ||
      aapc$start_year!=1999L || aapc$end_year!=2022L)
    stop("Unexpected trend period.")
  if (nrow(apc)>1L && any(head(apc$end_year,-1)!=tail(apc$start_year,-1)))
    stop("Gaps or overlaps in segments.")
  years <- 1999:2022
  if (g$version[1]=="excl_2020") years <- years[years!=2020]
  knots <- head(apc$end_year,-1)
  ids <- vapply(years,function(yr) sum(yr>knots)+1L,integer(1))
  if (any(tabulate(ids,nbins=nrow(apc))<4L))
    stop("Fewer than four observed years per segment.")
  durations <- apc$end_year-apc$start_year
  derived <- 100*expm1(sum(durations*log1p(apc$estimate/100))/23)
  if (abs(derived-aapc$estimate)>1e-7) stop("AAPC/APC inconsistency.")
}
dir.create(dirname(output),recursive=TRUE,showWarnings=FALSE)
if (file.exists(output)) {
  before <- readLines(output,warn=FALSE)
  after <- readLines(input,warn=FALSE)
  if (!identical(before,after)) {
    dir.create("output/tables/archive",recursive=TRUE,showWarnings=FALSE)
    backup <- "output/tables/archive/desc_joinpoint_v07_backup.csv"
    if (file.exists(backup)) stop("Backup already exists: ",backup,
                                  ". Resolve before overwriting the main file.")
    if (!file.copy(output,backup)) stop("Unable to back up original file.")
    cat("Preserved old result:",backup,"\n")
  }
}
if (!file.copy(input,output,overwrite=TRUE)) stop("Copy failed.")
check <- read.csv(output,colClasses=c(county_fips="character"))
if (!identical(d,check)) stop("Read-back failed.")
cat("TASK 3 FINALIZATION: SUCCESS\n")
cat("Models: 16; APC: ",sum(d$estimate_type=="APC"),
    "; AAPC: ",sum(d$estimate_type=="AAPC"),"\n",sep="")
cat("All segments >= 4 observed years; output:",output,"\n")
cat("NOTE: CIs conditional on selected knots; not official NCI Joinpoint CIs.\n")
