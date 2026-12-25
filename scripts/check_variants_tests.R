## =============================================================================
## check_variants_tests.R -- (2026-12-17; reconstructed 2026-12-23) tests of the two pre-declared checks on the
## day-level CRPS of the study region (Section 5.7), with the Diebold-Mariano (Bartlett HAC, L = 7/30/90, HLN factor)
## and circular block bootstrap (30-day blocks, B = 19999, seed 1) functions of star_buf_test2025.R:
##   main vs nobuf (net effect of the buffer) and B1x2 vs main (split of B1), STAR in each case;
##   gap: STAR vs site AR(1) within each variant.
## Output: results_check/variant_tests.rds
## =============================================================================
src <- readLines("scripts/star_buf_test2025.R"); eval(parse(text = src[grep("^nw <- ", src):(grep("^S5 <- ", src) - 1)]))
V <- list(main = readRDS("results_check/variant_buf15_B1x1.rds"), nobuf = readRDS("results_check/variant_buf15orig_B1x1.rds"),
          B1x2 = readRDS("results_check/variant_buf15_B1x2.rds"))
OUT <- list()
for (y in c("2024", "2025")) {
  st <- sapply(V, function(v) v$res[[y]]$crps_day[, "STAR"]); stopifnot(all(sapply(V, function(v) identical(v$res[[y]]$dates, V$main$res[[y]]$dates))))
  cmp <- list(c("main", "nobuf"), c("B1x2", "main"))
  tests <- do.call(rbind, lapply(cmp, function(pp) { pb <- cbb(st[, pp[1]] - st[, pp[2]])
    do.call(rbind, lapply(c(7, 30, 90), function(Lb) data.frame(A = pp[1], B = pp[2], L = Lb, t(dm(st[, pp[1]], st[, pp[2]], Lb)), p_boot = pb))) }))
  site <- sapply(V, function(v) v$res[[y]]$crps_day[, "siteAR1"])
  site_tests <- do.call(rbind, lapply(c(7, 30, 90), function(Lb) data.frame(A = "main", B = "nobuf", L = Lb, t(dm(site[, "main"], site[, "nobuf"], Lb)))))
  gap <- do.call(rbind, lapply(names(V), function(v) { a <- V[[v]]$res[[y]]$crps_day
    data.frame(variant = v, rel = mean(a[, "STAR"] - a[, "siteAR1"]) / mean(a[, "siteAR1"]), p = dm(a[, "STAR"], a[, "siteAR1"], 30)[["p"]],
               p_boot = cbb(a[, "STAR"] - a[, "siteAR1"])) }))
  cat("\n====", y, "(diff < 0: A better)\n"); print(format(tests, digits = 3), row.names = FALSE)
  cat("site AR(1), main vs nobuf:\n"); print(format(site_tests, digits = 3), row.names = FALSE)
  cat("STAR vs site AR(1) within variant:\n"); print(format(gap, digits = 3), row.names = FALSE)
  OUT[[y]] <- list(tests = tests, site_tests = site_tests, gap = gap) }
saveRDS(OUT, "results_check/variant_tests.rds"); cat("wrote results_check/variant_tests.rds\n")
