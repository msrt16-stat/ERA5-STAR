## =============================================================================
## spde_seasonal_star.R -- (2026-12-19; reconstructed 2026-12-23) M1 (STAR) and M3 (site AR(1)) of the STAR vs
## SPDE comparison, fitted on 60-day windows of 2023 (winter = confirmatory, deviation D4; spring/summer/autumn =
## extension E1) and on the whole of 2023 (secondary, STAR only). Per-node window means are subtracted.
## Output: results_spde/star_thin_<window>.rds
## Usage: Rscript scripts/spde_seasonal_star.R [windows ...]     (default: winter spring summer autumn)
## =============================================================================
args <- commandArgs(trailingOnly = TRUE); wins <- if (length(args)) args else c("winter", "spring", "summer", "autumn")
source(file.path("R", "star_mcmc.R")); source(file.path("R", "star_collapsed.R")); source(file.path("R", "star_suffstat.R")); source(file.path("R", "spde_common.R"))
RT <- readRDS("results_spde/resid_thin.rds"); i23 <- which(format(RT$dates, "%Y") == "2023"); stopifnot(length(i23) == 365)
L <- spde_lattice(); cat(sprintf("thinned lattice 54 x 41; B1 (same physical wavenumbers as on the full lattice): %d modes\n", length(L$B1idx)))
th0 <- readRDS("results_buf/fe_buf_K5.rds")$theta$bandOLS[c(ETA_NAMES_I, "log_sq", "log_kap1")]
for (w in wins) { days <- i23[spde_windows[[w]]]; mu <- colMeans(RT$r[days, ]); r <- sweep(RT$r[days, ], 2, mu)
  t0 <- proc.time()[["elapsed"]]; st <- star_thin_fit(r, L, th0); secs <- proc.time()[["elapsed"]] - t0; si <- site_fit(r)
  ps <- star_eta_to_psi(st$theta[ETA_NAMES_I])
  cat(sprintf("[%s] %d days: STAR ML %.2f s, ll %.2f, phi0 %.3f, kappa1 %.3f, psi001 %.4f | site AR(1) median rho %.3f\n", w, length(days), secs, st$ll,
              ps[["phi0"]], exp(st$theta[["log_kap1"]]), ps[["b001"]], median(si$rho)))
  saveRDS(list(window = w, days = spde_windows[[w]], mean = mu, star = st, site = si, star_secs = secs, nB1 = length(L$B1idx)),
          sprintf("results_spde/star_thin_%s.rds", w)) }
