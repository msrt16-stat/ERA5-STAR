## =============================================================================
## star_my_stats.R -- multi-year stage (2026-12-06): one streaming pass over the training years that stores the
## per-mode (spectral) and per-site (physical) sufficient statistics of a_t = (y_t, X_t) (R/star_suffstat.R).
## Usage: Rscript scripts/star_my_stats.R <harm|cspl> <K> [first_train_year last_train_year]
##   harm K = number of harmonics; cspl K = number of periodic B-spline functions (K - 1 columns kept).
## Output: results_my/stats_<spec><K>_<y0>-<y1>.rds
## =============================================================================
args <- commandArgs(trailingOnly = TRUE); spec <- args[1]; K <- as.integer(args[2])
yrs <- if (length(args) >= 4) seq(as.integer(args[3]), as.integer(args[4])) else 2019:2023
source(file.path("R", "star_suffstat.R")); source(file.path("R", "era5_design.R"))
dir.create("results_my", showWarnings = FALSE)
t0 <- proc.time()[["elapsed"]]
std <- era5_std(yrs); cat(sprintf("standardisation on %d-%d: %.1f s\n", min(yrs), max(yrs), proc.time()[["elapsed"]] - t0))
acc_s <- acc_p <- NULL; dates <- NULL; L <- NULL
for (y in yrs) {
  D <- era5_year_design(y, spec, K, std); n <- D$n; d <- ncol(D$A)
  if (is.null(acc_s)) { acc_s <- ss_new(n, d); acc_p <- ss_new(n, d); xnames <- D$xnames; lon <- D$x; lat <- D$lat
    m1 <- length(unique(lon)); m2 <- n / m1; stopifnot(m2 == round(m2)); L <- star_light_pr(m1, m2)   # lattice from the data
    cat(sprintf("lattice %d x %d\n", m1, m2)) }
  for (t in seq_along(D$dates)) {
    Ap <- D$A[(t - 1) * n + seq_len(n), , drop = FALSE]
    acc_p <- ss_add(acc_p, Ap); acc_s <- ss_add(acc_s, spec_transform(Ap, L$B1, L$B2))
  }
  dates <- c(dates, D$dates); rm(D); invisible(gc())
  cat(sprintf("%d done: %.1f min\n", y, (proc.time()[["elapsed"]] - t0) / 60))
}
dates <- as.Date(dates, origin = "1970-01-01"); stopifnot(all(diff(dates) == 1))
tag <- if (exists("DOMAIN_TAG", envir = globalenv())) get("DOMAIN_TAG", envir = globalenv()) else "europe"
f <- file.path("results_my", sprintf("stats_%s%s%d_%d-%d.rds", if (tag == "europe") "" else paste0(tag, "_"), spec, K, min(yrs), max(yrs)))
saveRDS(list(spec = spec, K = K, years = yrs, std = std, xnames = xnames, dates = dates, lon = lon, lat = lat,
             acc_s = acc_s, acc_p = acc_p), f)
cat(sprintf("wrote %s: T = %d, d = %d, %.1f min\n", f, acc_s$T, acc_s$d, (proc.time()[["elapsed"]] - t0) / 60))
