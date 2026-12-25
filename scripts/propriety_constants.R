## =============================================================================
## propriety_constants.R -- (2026-12-18; reconstructed 2026-12-23) data conditions (D1), (D2) of Proposition 2
## (Section 3, posterior propriety), evaluated on the training data (2019-2023, 108 x 83, seven bands):
##   (D1) main model: min over j != j0 of sum_t (r_tj - rbar_j)^2 for the residual series of the two-stage estimate
##        (and sum_t r_t,j0^2 for the constant mode);
##   (D2) one-stage model: min over modes of the squared distance of ytilde_j from the column space of
##        [Xtilde_j, 1_T] (j != j0) or Xtilde_j0 (j0), i.e. the residual sum of squares of that regression (within one
##        mode the seasonal x static columns are collinear, so the projection uses the eigen-decomposition).
## Both are computed exactly from the per-mode sufficient statistics (R/star_suffstat.R).
## Output: results_check/propriety_constants.rds
## Usage: BUF_K=5 Rscript scripts/run_buf15.R scripts/propriety_constants.R
## =============================================================================
source(file.path("R", "star_mcmc.R")); source(file.path("R", "star_collapsed.R")); source(file.path("R", "star_suffstat.R")); source(file.path("R", "buf_bands.R"))
suf <- buf_suf(); S <- readRDS("results_my/stats_buf15_cspl8_2019-2023.rds"); acc <- S$acc_s; xn <- S$xnames; d <- acc$d; TT <- acc$T; n <- acc$n
F <- readRDS(sprintf("results_buf/fe_buf%s.rds", suf)); L <- star_light_pr(F$grid[["m1"]], F$grid[["m2"]]); bands <- buf_bands(L)
band_of <- integer(n); for (k in seq_along(bands)) band_of[bands[[k]]] <- k
## (D1): residual series r_tj = c_b' a_tj (mode means not subtracted; the centred sum of squares removes them)
Cb <- lapply(names(bands), function(b) { v <- c(1, rep(0, d - 1)); v[1 + match(names(F$betas$bandOLS[[b]]), xn)] <- -F$betas$bandOLS[[b]]; v })
G <- sS <- numeric(n)
for (k in seq_along(bands)) { idx <- bands[[k]]; cc <- Cb[[k]]; ij <- acc$ij; wq <- cc[ij[, 1]] * cc[ij[, 2]] * ifelse(ij[, 1] == ij[, 2], 1, 2)
  G[idx] <- drop(acc$G[idx, , drop = FALSE] %*% wq); sS[idx] <- drop(acc$S[idx, , drop = FALSE] %*% cc) }
ss_c <- G - sS^2 / TT; j0 <- L$j0
min_ss_main <- min(ss_c[-j0]); ss_j0 <- G[j0]
## (D2): RSS of ytilde_j on the band columns of mode j (+ constant for j != j0); columns as in star_fe_buf.R
static <- c("elevation_m", "land_sea_mask")
diag_cols <- sapply(seq_len(d), function(k) which(acc$ij[, 1] == k & acc$ij[, 2] == k)); Gd <- acc$G[, diag_cols, drop = FALSE]
cols <- lapply(names(bands), function(b) { idx <- bands[[b]]; keep <- colSums(Gd[idx, -1, drop = FALSE]) > 1e-14 * colSums(Gd[, -1, drop = FALSE])
  keep[xn %in% static] <- FALSE; which(keep) })
rss <- numeric(n)
for (j in seq_len(n)) { M <- ut_to_sym(acc$G[j, ], d, acc$ij); if (j != j0) M <- M - tcrossprod(acc$S[j, ]) / TT
  k <- 1 + cols[[band_of[j]]]; e <- eigen(M[k, k], symmetric = TRUE); ok <- e$values > 1e-10 * max(e$values)
  z <- crossprod(e$vectors[, ok, drop = FALSE], M[k, 1]); rss[j] <- M[1, 1] - sum(z^2 / e$values[ok]) }   # projection (columns may be collinear within a mode)
min_dist_joint <- min(rss)
cat(sprintf("(D1) min_j!=j0 centred SS of the main-model residuals: %.4f (mode %d, band %s); constant mode: %.4g\n",
            min_ss_main, which(ss_c == min_ss_main), names(bands)[band_of[which(ss_c == min_ss_main)]], ss_j0))
cat(sprintf("(D2) min squared distance (one-stage model): %.4f (mode %d, band %s)\n", min_dist_joint, which.min(rss), names(bands)[band_of[which.min(rss)]]))
saveRDS(list(min_ss_main = min_ss_main, ss_j0 = ss_j0, min_dist_joint = min_dist_joint, ss_mode = ss_c, rss_mode = rss),
        "results_check/propriety_constants.rds"); cat("wrote results_check/propriety_constants.rds\n")
