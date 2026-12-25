## =============================================================================
## spde_seasonal_score.R -- (2026-12-20; reconstructed 2026-12-23) scores and tests of extension E1
## (results_check/PREREG_SPDE_2026-12-19_seasonal.md): for each 60-day window, STAR, site AR(1) and separable SPDE
## (hyperparameter mode of the window's INLA fit; winter: spde_mesh_export.rds) forecast 2024 and 2025 one step
## ahead with fixed parameters; scores on the 1107 study nodes; DM (L = 7/30/90) and block bootstrap (30, 19999,
## seed 1) on the daily CRPS difference STAR - SPDE; Holm over the four windows for each L (2025).
## Output: results_spde/seasonal_results.rds (or SPDE_SEASONAL_OUT)
## Usage: Rscript scripts/spde_seasonal_score.R
## =============================================================================
suppressPackageStartupMessages(library(Matrix))
source(file.path("R", "star_mcmc.R")); source(file.path("R", "star_collapsed.R")); source(file.path("R", "star_suffstat.R"))
source(file.path("R", "spde_common.R")); source(file.path("R", "spde_kalman.R"))
src <- readLines("scripts/star_buf_test2025.R"); eval(parse(text = src[grep("^nw <- ", src):(grep("^S5 <- ", src) - 1)]))
RT <- readRDS("results_spde/resid_thin.rds"); M <- readRDS("results_spde/spde_mesh_export.rds"); L <- spde_lattice()
Qchk <- max(abs(as.matrix(spde_Qs(M$theta, M$C0, M$G1, M$G2) - M$Qs))) / max(abs(M$Qs)); cat(sprintf("Qs from (C0, G1, G2) vs exported Qs: %.1e\n", Qchk)); stopifnot(Qchk < 1e-8)
yrs <- format(RT$dates, "%Y"); test <- which(yrs %in% c("2024", "2025")); stopifnot(min(test) == 366)
theta_of <- function(w) if (w == "winter") M$theta else readRDS(sprintf("results_spde/inla_win_%s.rds", w))$theta
res <- list(); tests <- NULL
for (w in c("winter", "spring", "summer", "autumn")) { F <- readRDS(sprintf("results_spde/star_thin_%s.rds", w)); r <- sweep(RT$r, 2, F$mean)
  t0 <- proc.time()[["elapsed"]]; D <- forecast_models(r, test, F$star, F$site, theta_of(w), M, L, RT$study)
  cat(sprintf("[%s] forecasts %.1f s (Kalman covariance converged after %d days)\n", w, proc.time()[["elapsed"]] - t0, D$SPDE$t_conv))
  tab <- do.call(rbind, lapply(c("2024", "2025"), function(y) { i <- yrs[test] == y
    do.call(rbind, lapply(c("STAR", "SPDE", "siteAR1"), function(m) data.frame(window = w, year = y, model = m, CRPS = mean(D[[m]]$crps[i]),
      RMSE = sqrt(mean(D[[m]]$se[i])), logscore = mean(D[[m]]$logscore[i]), cov90 = mean(D[[m]]$cov90[i])))) }))
  tt <- do.call(rbind, lapply(c("2024", "2025"), function(y) { i <- yrs[test] == y; a <- D$STAR$crps[i]; b <- D$SPDE$crps[i]; pb <- cbb(a - b)
    do.call(rbind, lapply(c(7, 30, 90), function(Lb) { x <- dm(a, b, Lb)
      data.frame(window = w, year = y, L = Lb, rel = x[["rel"]], stat = x[["stat"]], p = x[["p"]], p_boot = pb,
                 ls_diff = mean(D$STAR$logscore[i] - D$SPDE$logscore[i])) })) }))
  print(format(tab, digits = 4), row.names = FALSE); print(format(tt, digits = 3), row.names = FALSE)
  res[[w]] <- list(table = tab, tests = tt, par = spde_par(theta_of(w)), day = lapply(D[c("STAR", "SPDE", "siteAR1")], function(d) d[c("crps", "logscore")]))
  tests <- rbind(tests, tt) }
t5 <- tests[tests$year == "2025", ]; t5$p_holm <- NA; t5$p_boot_holm <- NA
for (Lb in c(7, 30, 90)) { i <- t5$L == Lb; t5$p_holm[i] <- p.adjust(t5$p[i], "holm"); t5$p_boot_holm[i] <- p.adjust(t5$p_boot[i], "holm") }
rownames(t5) <- NULL; rownames(tests) <- NULL
ok <- sapply(split(t5, t5$window), function(x) all(x$rel < 0 & x$p_holm < 0.05)); bad <- sapply(split(t5, t5$window), function(x) all(x$rel > 0 & x$p_holm < 0.05))
summ <- if (all(ok)) "the advantage of STAR holds in all four seasons" else sprintf("report by window: STAR significantly better in %d of 4 (%s); SPDE significantly better in %d%s",
  sum(ok), paste(names(ok)[ok], collapse = ", "), sum(bad), if (any(bad)) paste0(" (", paste(names(bad)[bad], collapse = ", "), ")") else "")
cat("\n2025, Holm over windows:\n"); print(format(t5, digits = 3), row.names = FALSE); cat(summ, "\n")
of <- Sys.getenv("SPDE_SEASONAL_OUT", "results_spde/seasonal_results.rds")
saveRDS(list(results = res, tests_2025 = t5, tests = tests, summary = summ, dates = RT$dates[test]), of); cat("wrote", of, "\n")
