## =============================================================================
## spde_score.R -- (2026-12-19; reconstructed 2026-12-23) confirmatory STAR vs separable SPDE comparison
## (PREREG_SPDE_2026-12-18.md with deviation D4: all three models trained on the first 60 days of 2023).
## Scores 2024 and 2025 on the 1107 study nodes; DM (L = 7/30/90) and block bootstrap on the daily CRPS difference
## STAR - SPDE; Holm over the two tests (2024, 2025) for each L; z^2 by distance to the study-region edge (1..8+); the
## secondary STAR fit on the whole of 2023 (STAR_2023, context only); resources.
## Output: results_spde/score_results.rds
## =============================================================================
suppressPackageStartupMessages(library(Matrix))
source(file.path("R", "star_mcmc.R")); source(file.path("R", "star_collapsed.R")); source(file.path("R", "star_suffstat.R"))
source(file.path("R", "spde_common.R")); source(file.path("R", "spde_kalman.R"))
src <- readLines("scripts/star_buf_test2025.R"); eval(parse(text = src[grep("^nw <- ", src):(grep("^S5 <- ", src) - 1)]))
RT <- readRDS("results_spde/resid_thin.rds"); M <- readRDS("results_spde/spde_mesh_export.rds"); L <- spde_lattice(); P <- readRDS("results_spde/inla_pilot.rds")
yrs <- format(RT$dates, "%Y"); test <- which(yrs %in% c("2024", "2025"))
F <- readRDS("results_spde/star_thin_winter.rds"); r <- sweep(RT$r, 2, F$mean)
t0 <- proc.time()[["elapsed"]]; D <- forecast_models(r, test, F$star, F$site, M$theta, M, L, RT$study); kf_secs <- proc.time()[["elapsed"]] - t0
F23 <- readRDS("results_spde/star_thin_year2023.rds"); D23 <- forecast_models(sweep(RT$r, 2, F23$mean), test, F23$star, F23$site, NULL, M, L, RT$study)
D$STAR_2023 <- D23$STAR
tab <- do.call(rbind, lapply(c("2024", "2025"), function(y) { i <- yrs[test] == y
  do.call(rbind, lapply(c("siteAR1", "SPDE", "STAR", "STAR_2023"), function(m) data.frame(year = y, model = m, CRPS = mean(D[[m]]$crps[i]),
    RMSE = sqrt(mean(D[[m]]$se[i])), cov90 = mean(D[[m]]$cov90[i]), logscore = mean(D[[m]]$logscore[i])))) }))
tests <- do.call(rbind, lapply(c("2024", "2025"), function(y) { i <- yrs[test] == y; a <- D$STAR$crps[i]; b <- D$SPDE$crps[i]; pb <- cbb(a - b)
  do.call(rbind, lapply(c(7, 30, 90), function(Lb) { x <- dm(a, b, Lb); data.frame(year = y, L = Lb, diff = x[["diff"]], rel = x[["rel"]], stat = x[["stat"]], p = x[["p"]], p_boot = pb) })) }))
tests$p_holm <- NA; tests$p_boot_holm <- NA
for (Lb in c(7, 30, 90)) { i <- tests$L == Lb; tests$p_holm[i] <- p.adjust(tests$p[i], "holm"); tests$p_boot_holm[i] <- p.adjust(tests$p_boot[i], "holm") }
## z^2 by distance to the edge of the study region (41 x 27 thinned nodes)
## distances capped at 8 thinned nodes (= 16 nodes of the full lattice, the last class of Fig. 6)
ii <- round((RT$lon[RT$study] - 5) / 0.5) + 1; jj <- round((RT$lat[RT$study] - 42) / 0.5) + 1; dist <- pmin(ii, 42 - ii, jj, 28 - jj, 8)
z2 <- array(NA, c(max(dist), 2, 3), dimnames = list(as.character(seq_len(max(dist))), c("2024", "2025"), c("siteAR1", "SPDE", "STAR")))
for (y in c("2024", "2025")) for (m in dimnames(z2)[[3]]) z2[, y, m] <- tapply(colMeans(D[[m]]$z2day[yrs[test] == y, , drop = FALSE]), dist, mean)
cat("\nmean z^2 by distance to the edge of the study region (2024):\n"); print(round(z2[, "2024", ], 3))
spde_p <- c(theta = M$theta, spde_par(M$theta))
resources <- list(mesh_nv = M$nv, inla_hours = P$table$secs / 3600, inla_peak_gb = P$table$peak_inla + P$table$peak_R, inla_mem365_gb = P$table$mem365,
                  star_ml_secs = F$star_secs, forecast_secs_all = kf_secs, kalman_t_conv = D$SPDE$t_conv)
print(format(tab, digits = 4), row.names = FALSE); print(format(tests, digits = 3), row.names = FALSE); str(resources)
saveRDS(list(table = tab, tests = tests, z2_dist = z2, spde_par = spde_p, resources = resources, dates = RT$dates[test],
             day = lapply(D[c("STAR", "SPDE", "siteAR1", "STAR_2023")], function(d) d[c("crps", "se", "logscore")])), "results_spde/score_results.rds")
cat("wrote results_spde/score_results.rds\n")
