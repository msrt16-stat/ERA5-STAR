## =============================================================================
## star_buf_exog.R -- (2026-12-12) test of STRICT exogeneity of the meteorological covariates (buffered domain).
## GLS with AR(1)-type errors (quasi-differencing, which the STAR likelihood does mode by mode) is consistent only
## if the regressors are strictly exogenous, E(e_t | x_1..x_T) = 0, whereas OLS needs only E(e_t | x_t) = 0.
## A standard check: add the leads x_{t+1} of the time-varying covariates to the (within, band-wise) OLS
## regression and test that their coefficients are zero; under strict exogeneity they are.
## Here: band-OLS with per-mode means in B1, B2 (as star_fe_buf.R), pairs (t, t+1) within each training year
## (the last day of each year is dropped), Wald tests of the 8 lead coefficients per band with Driscoll-Kraay
## covariances (bandwidths 7, 30, 90 days).
## Usage: Rscript scripts/run_buf15.R scripts/star_buf_exog.R   -> results_buf/exog_buf.rds
## =============================================================================
source(file.path("R", "star_suffstat.R")); source(file.path("R", "era5_design.R"))
S <- readRDS("results_my/stats_buf15_cspl8_2019-2023.rds"); xn <- S$xnames; n <- S$acc_s$n
m1 <- length(unique(S$lon)); m2 <- n / m1; L <- star_light_pr(m1, m2)
w <- (2 - L$D1) + (2 - L$D2); bands <- list(B0 = L$j0, B1 = which(w > 0 & w < 0.05), B2 = which(w >= 0.05)); fe <- c(B0 = FALSE, B1 = TRUE, B2 = TRUE)
tv <- c("dewpoint_2m", "mslp", "wind_speed", "cloud_cover", "solar_rad", "precip", "soil_moisture", "snow_depth")
lead_src <- 1 + match(tv, xn); stopifnot(!anyNA(lead_src))
xn2 <- c(xn, paste0(tv, "_lead")); d2 <- 1 + length(xn2)
day_pair <- function(D, t) { A <- D$A[(t - 1) * n + seq_len(n), , drop = FALSE]; An <- D$A[t * n + seq_len(n), lead_src, drop = FALSE]
  spec_transform(cbind(A, An), L$B1, L$B2) }
## pass 1: per-mode sums
acc <- ss_new(n, d2); t0 <- proc.time()[["elapsed"]]
for (y in S$years) { D <- era5_year_design(y, S$spec, S$K, S$std); stopifnot(identical(D$xnames, xn))
  for (t in seq_len(length(D$dates) - 1)) acc <- ss_add(acc, day_pair(D, t))
  cat(sprintf("pass 1 %d: %.1f min\n", y, (proc.time()[["elapsed"]] - t0) / 60)); rm(D); invisible(gc()) }
TT <- acc$T
diag_cols <- sapply(seq_len(d2), function(k) which(acc$ij[, 1] == k & acc$ij[, 2] == k)); Gd <- acc$G[, diag_cols, drop = FALSE]
cols <- lapply(names(bands), function(b) { idx <- bands[[b]]; keep <- colSums(Gd[idx, -1, drop = FALSE]) > 1e-14 * colSums(Gd[, -1, drop = FALSE])
  keep[xn2 %in% c("elevation_m", "land_sea_mask")] <- FALSE; which(keep) }); names(cols) <- names(bands)
Gw <- function(b) { idx <- bands[[b]]; G <- ss_Gsum(acc, idx); if (fe[[b]]) G <- G - crossprod(acc$S[idx, , drop = FALSE]) / TT; G }
beta <- lapply(names(bands), function(b) { G <- Gw(b); k <- 1 + cols[[b]]; setNames(drop(solve(G[k, k], G[k, 1])), xn2[cols[[b]]]) }); names(beta) <- names(bands)
## pass 2: per-day scores X~' e~
sc <- lapply(names(bands), function(b) matrix(0, TT, length(cols[[b]]))); names(sc) <- names(bands); tt <- 0
for (y in S$years) { D <- era5_year_design(y, S$spec, S$K, S$std)
  for (t in seq_len(length(D$dates) - 1)) { tt <- tt + 1; As <- day_pair(D, t)
    for (b in names(bands)) { idx <- bands[[b]]; k <- 1 + cols[[b]]; Aq <- As[idx, , drop = FALSE]
      if (fe[[b]]) Aq <- Aq - acc$S[idx, , drop = FALSE] / TT
      e <- Aq[, 1] - drop(Aq[, k, drop = FALSE] %*% beta[[b]]); sc[[b]][tt, ] <- drop(crossprod(Aq[, k, drop = FALSE], e)) } }
  cat(sprintf("pass 2 %d: %.1f min\n", y, (proc.time()[["elapsed"]] - t0) / 60)); rm(D); invisible(gc()) }
dk <- function(Sm, Lb) { Sm <- scale(Sm, scale = FALSE); V <- crossprod(Sm)
  for (l in seq_len(Lb)) { G <- crossprod(Sm[-(1:l), , drop = FALSE], Sm[1:(TT - l), , drop = FALSE]); V <- V + (1 - l / (Lb + 1)) * (G + t(G)) }; V }
out <- NULL; leads <- list()
for (b in names(bands)) { G <- Gw(b); k <- 1 + cols[[b]]; Bi <- solve(G[k, k]); il <- grep("_lead$", xn2[cols[[b]]])
  for (Lb in c(7, 30, 90)) { V <- Bi %*% dk(sc[[b]], Lb) %*% Bi; bl <- beta[[b]][il]; Vl <- V[il, il]
    W <- drop(t(bl) %*% solve(Vl, bl)); out <- rbind(out, data.frame(band = b, L = Lb, n_leads = length(il), wald = W, p = pchisq(W, length(il), lower.tail = FALSE)))
    leads[[paste(b, Lb)]] <- data.frame(band = b, L = Lb, var = names(bl), coef = bl, se = sqrt(diag(Vl)), z = bl / sqrt(diag(Vl)),
                                        coef_contemp = beta[[b]][sub("_lead$", "", names(bl))]) } }
cat("\nWald tests of the lead coefficients (H0: strict exogeneity), Driscoll-Kraay covariance:\n"); print(format(out, digits = 3), row.names = FALSE)
LD <- do.call(rbind, leads); cat("\nlead coefficients (L = 30):\n"); print(format(LD[LD$L == 30, ], digits = 3), row.names = FALSE)
## effect size: share of the within (per-mode demeaned) residual sum of squares explained by the leads, per band
r2 <- sapply(names(bands), function(b) { G <- Gw(b); k <- 1 + cols[[b]]; k0 <- k[!grepl("_lead$", xn2[cols[[b]]])]
  rss <- function(kk) G[1, 1] - sum(G[1, kk] * solve(G[kk, kk], G[kk, 1])); c(rss0 = rss(k0), rss1 = rss(k), partial_R2 = 1 - rss(k) / rss(k0)) })
cat("\npartial R^2 of the leads (within residual SS):\n"); print(signif(r2, 4))
contemp <- lapply(names(bands), function(b) { G <- Gw(b); k <- 1 + cols[[b]]; k0 <- k[!grepl("_lead$", xn2[cols[[b]]])]
  setNames(drop(solve(G[k0, k0], G[k0, 1])), xn2[k0 - 1]) }); names(contemp) <- names(bands)
saveRDS(list(wald = out, leads = LD, beta = beta, beta_no_leads = contemp, partial_R2 = r2, T = TT), "results_buf/exog_buf.rds"); cat("wrote results_buf/exog_buf.rds\n")
