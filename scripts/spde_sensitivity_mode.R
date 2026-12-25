## =============================================================================
## spde_sensitivity_mode.R -- (2026-12-19; reconstructed 2026-12-23) sensitivity of the confirmatory STAR vs SPDE
## comparison to the INLA hyperparameter mode: the winter 60-day INLA fit was run three times (INLA's automatic
## reruns; results_spde/inla_work_pilot_me2.0/, not tracked). The exported mode (spde_mesh_export.rds) is that of
## the final rerun; the SPDE forecasts are recomputed with the modes of the other two runs and the relative CRPS
## difference STAR - SPDE is compared. The modes are read from INLA's binary .theta_mode files (4 doubles after the
## count) when the work folder is present, otherwise from the values recorded below (read on 2026-12-23).
## Output: results_spde/sensitivity_mode.rds
## =============================================================================
suppressPackageStartupMessages(library(Matrix))
source(file.path("R", "star_mcmc.R")); source(file.path("R", "star_collapsed.R")); source(file.path("R", "star_suffstat.R"))
source(file.path("R", "spde_common.R")); source(file.path("R", "spde_kalman.R"))
nm <- c("log_prec_obs", "log_range", "log_sigma", "rho_intern")
rd <- function(f) { b <- readBin(f, "double", 5); stopifnot(b[1] == 4); setNames(b[2:5], nm) }
wd <- "results_spde/inla_work_pilot_me2.0"
runs <- c(run1 = "inla.model-1/results.files-0000000000", rerun = "inla.model-1/inla.model/results.files-0000000000", run2 = "inla.model-2/results.files-0000000000")
recorded <- rbind(run1 = c(2.867138221023147, 5.9143030779432575, 0.27310500801114335, 1.9800721288446674),
                  rerun = c(2.8639854265359483, 5.925864950559054, 0.28028045408246427, 1.9794163723274036),
                  run2 = c(2.8652693810521397, 5.920175579054522, 0.27526662512285777, 1.97551032069026)); colnames(recorded) <- nm
TH <- if (all(file.exists(file.path(wd, runs, ".theta_mode")))) t(sapply(runs, function(r) rd(file.path(wd, r, ".theta_mode")))) else recorded
stopifnot(max(abs(TH - recorded)) < 1e-12)
M <- readRDS("results_spde/spde_mesh_export.rds"); stopifnot(max(abs(TH["rerun", ] - M$theta)) < 1e-4)
RT <- readRDS("results_spde/resid_thin.rds"); L <- spde_lattice(); yrs <- format(RT$dates, "%Y"); test <- which(yrs %in% c("2024", "2025"))
F <- readRDS("results_spde/star_thin_winter.rds"); r <- sweep(RT$r, 2, F$mean); SP <- readRDS("results_spde/score_results.rds")
out <- t(sapply(rownames(TH), function(k) { KF <- spde_filter(r[seq_len(max(test)), ], TH[k, ], M)
  e <- r[test, RT$study] - KF$mean[test, RT$study]; cr <- rowMeans(crps_g(e, sqrt(KF$var[test, RT$study])))
  unlist(lapply(c("2024", "2025"), function(y) { i <- yrs[test] == y
    c(crps_spde = mean(cr[i]), diff = mean(SP$day$STAR$crps[i] - cr[i]), rel = mean(SP$day$STAR$crps[i] - cr[i]) / mean(cr[i])) })) }))
colnames(out) <- paste(rep(c("crps_spde", "diff", "rel"), 2), rep(c("2024", "2025"), each = 3), sep = "_"); print(cbind(round(TH, 4), signif(out, 5)))
for (k in c("diff_2024", "diff_2025", "rel_2024", "rel_2025")) cat(sprintf("%s: %s (rounded to 4 decimals: %s)\n", k, paste(signif(out[, k], 5), collapse = " / "), paste(sprintf("%.4f", out[, k]), collapse = " / ")))
saveRDS(list(theta = TH, rel = out), "results_spde/sensitivity_mode.rds"); cat("wrote results_spde/sensitivity_mode.rds\n")
