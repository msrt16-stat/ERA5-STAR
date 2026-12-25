## =============================================================================
## spde_prep_thin.R -- (2026-12-18; reconstructed 2026-12-23) STAR vs separable SPDE comparison
## (results_check/PREREG_SPDE_2026-12-18.md, Section 2): residuals of the MAIN model (seven-band within-OLS
## coefficients and mode means estimated on the full 108 x 83 lattice, fe_buf_K5) mapped to physical space and
## thinned by two in both directions: nodes whose lon / lat offsets from (5 E, 42 N) are even multiples of 0.25 deg
## -> 54 x 41 = 2214 nodes, 1107 in the study region. Years 2023 (training windows) and 2024-2025 (test).
## Output: results_spde/resid_thin.rds (r: days x 2214, dates, lon, lat, study, grid) and
##         results_spde/inla_input_2023.rds (the 2023 part, input of the INLA fits on the PC; checked if present)
## Usage: BUF_K=5 Rscript scripts/run_buf15.R scripts/spde_prep_thin.R
## =============================================================================
source(file.path("R", "star_mcmc.R")); source(file.path("R", "star_collapsed.R")); source(file.path("R", "star_suffstat.R"))
source(file.path("R", "era5_design.R")); source(file.path("R", "buf_bands.R")); suf <- buf_suf()
S <- readRDS("results_my/stats_buf15_cspl8_2019-2023.rds"); xn <- S$xnames; n <- S$acc_s$n
TR <- readRDS(sprintf("results_buf/fe_buf%s_train.rds", suf)); F <- readRDS(sprintf("results_buf/fe_buf%s.rds", suf))
m1 <- F$grid[["m1"]]; m2 <- F$grid[["m2"]]; L <- star_light_pr(m1, m2); bands <- buf_bands(L)
Emul <- function(x, A = L$B1$E, B = L$B2$E) as.vector(B %*% matrix(x, m2, m1) %*% t(A))
resid_spec <- function(As) { r <- numeric(n); for (k in seq_along(bands)) r[bands[[k]]] <- drop(As[bands[[k]], , drop = FALSE] %*% TR$C[[k]]); r - TR$m }
ev <- function(v, o) { k <- (v - o) / 0.25; abs(k - round(k)) < 1e-6 & round(k) %% 2 == 0 }
keep <- ev(S$lon, 5) & ev(S$lat, 42); stopifnot(sum(keep) == 2214)
study <- (S$lon >= 5 - 1e-9 & S$lon <= 25 + 1e-9 & S$lat >= 42 - 1e-9 & S$lat <= 55 + 1e-9)[keep]; stopifnot(sum(study) == 1107)
R <- list(); DT <- list()
for (y in 2023:2025) { D <- era5_year_design(y, S$spec, S$K, S$std); stopifnot(identical(D$xnames, xn)); nd <- length(D$dates)
  M <- matrix(NA_real_, nd, sum(keep))
  for (t in seq_len(nd)) M[t, ] <- Emul(resid_spec(spec_transform(D$A[(t - 1) * n + seq_len(n), , drop = FALSE], L$B1, L$B2)))[keep]
  R[[as.character(y)]] <- M; DT[[as.character(y)]] <- D$dates; cat("thinned residuals", y, "\n"); rm(D); invisible(gc()) }
out <- list(r = do.call(rbind, R), dates = as.Date(unlist(DT), origin = "1970-01-01"), lon = S$lon[keep], lat = S$lat[keep], study = study,
            grid = c(m1 = 54L, m2 = 41L))
f_in <- file.path("results_spde", "inla_input_2023.rds"); i23 <- format(out$dates, "%Y") == "2023"
if (file.exists(f_in)) { I <- readRDS(f_in); dv <- max(abs(I$r - out$r[i23, ])); cat(sprintf("max |r - inla_input_2023$r| = %.2e\n", dv))
  stopifnot(dv < 1e-8, all(I$lon == out$lon), all(I$lat == out$lat), all(I$study == out$study))
} else saveRDS(list(r = out$r[i23, ], dates = out$dates[i23], lon = out$lon, lat = out$lat, study = study, grid = out$grid), f_in)
saveRDS(out, file.path("results_spde", "resid_thin.rds")); cat("wrote results_spde/resid_thin.rds\n")
