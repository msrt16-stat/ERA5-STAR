## =============================================================================
## star_buf_dkcov.R -- (2026-12-20; reconstructed 2026-12-23) full Driscoll-Kraay covariance of ALL band
## coefficients of the main model (seven bands: 16 + 6 x 29 = 190), needed for the first-stage propagation
## (star_buf_propagate.R). The bands are estimated from the same days, so their scores are correlated in time and
## the covariance is not block-diagonal. Score of day t for band b: s_tb = Xtilde_tb' r_tb (within-centred columns
## for the bands with mode means), V_L = B^-1 [sum_|l|<=L (1 - |l|/(L+1)) Gamma_l] B^-1 with B = blockdiag(G_b).
## The diagonal reproduces the per-band Driscoll-Kraay SEs of fe_buf{suf}.rds (checked).
## One pass over the training data (needs data/).
## Output: results_buf/dkcov{suf}.rds  (beta, band, var, V = list("7", "30", "90", "120"))
## Usage: BUF_K=5 Rscript scripts/run_buf15.R scripts/star_buf_dkcov.R
## =============================================================================
source(file.path("R", "star_mcmc.R")); source(file.path("R", "star_collapsed.R")); source(file.path("R", "star_suffstat.R"))
source(file.path("R", "era5_design.R")); source(file.path("R", "buf_bands.R")); suf <- buf_suf()
S <- readRDS("results_my/stats_buf15_cspl8_2019-2023.rds"); acc <- S$acc_s; xn <- S$xnames; d <- acc$d; TT <- acc$T; n <- acc$n
F <- readRDS(sprintf("results_buf/fe_buf%s.rds", suf)); TR <- readRDS(sprintf("results_buf/fe_buf%s_train.rds", suf))
m1 <- F$grid[["m1"]]; m2 <- F$grid[["m2"]]; L <- star_light_pr(m1, m2); bands <- buf_bands(L); fe_band <- setNames(names(bands) != "B0", names(bands))
cols <- lapply(names(bands), function(b) 1 + match(names(F$betas$bandOLS[[b]]), xn)); names(cols) <- names(bands)
beta <- unlist(lapply(names(bands), function(b) F$betas$bandOLS[[b]])); band <- rep(names(bands), sapply(cols, length))
var <- unlist(lapply(names(bands), function(b) names(F$betas$bandOLS[[b]]))); p <- length(beta); cat(sprintf("%d coefficients\n", p))
Cb <- TR$C; m <- TR$m
resid_spec <- function(As) { r <- numeric(n); for (k in seq_along(bands)) r[bands[[k]]] <- drop(As[bands[[k]], , drop = FALSE] %*% Cb[[k]]); r - m }
off <- cumsum(c(0, sapply(cols, length))); SC <- matrix(0, TT, p); tt <- 0
for (y in S$years) { D <- era5_year_design(y, S$spec, S$K, S$std); stopifnot(identical(D$xnames, xn))
  for (t in seq_along(D$dates)) { tt <- tt + 1; As <- spec_transform(D$A[(t - 1) * n + seq_len(n), , drop = FALSE], L$B1, L$B2); rs <- resid_spec(As)
    for (k in seq_along(bands)) { idx <- bands[[k]]; X <- As[idx, cols[[k]], drop = FALSE]
      if (fe_band[[k]]) X <- X - acc$S[idx, cols[[k]], drop = FALSE] / TT; SC[tt, off[k] + seq_along(cols[[k]])] <- drop(crossprod(X, rs[idx])) } }
  cat("pass", y, "\n"); rm(D); invisible(gc()) }
stopifnot(tt == TT)
Binv <- matrix(0, p, p)
for (k in seq_along(bands)) { G <- ss_Gsum(acc, bands[[k]]); if (fe_band[[k]]) G <- G - crossprod(acc$S[bands[[k]], , drop = FALSE]) / TT
  ii <- off[k] + seq_along(cols[[k]]); Binv[ii, ii] <- solve(G[cols[[k]], cols[[k]]]) }
dk <- function(Sm, Lb) { Sm <- scale(Sm, scale = FALSE); V <- crossprod(Sm)
  for (l in seq_len(Lb)) { G <- crossprod(Sm[-(1:l), , drop = FALSE], Sm[1:(TT - l), , drop = FALSE]); V <- V + (1 - l / (Lb + 1)) * (G + t(G)) }; V }
V <- lapply(c(7, 30, 90, 120), function(Lb) { v <- Binv %*% dk(SC, Lb) %*% Binv; dimnames(v) <- list(paste(band, var, sep = ":"), paste(band, var, sep = ":")); v })
names(V) <- c("7", "30", "90", "120")
for (Lb in names(V)) { se_f <- F$DK$se[F$DK$L == as.integer(Lb)]; key_f <- paste(F$DK$band, F$DK$var, sep = ":")[F$DK$L == as.integer(Lb)]
  dv <- max(abs(sqrt(diag(V[[Lb]]))[key_f] / se_f - 1)); cat(sprintf("L = %s: max relative difference to fe_buf DK SEs %.1e; min eigenvalue %.3g\n", Lb, dv, min(eigen(V[[Lb]], TRUE, TRUE)$values)))
  stopifnot(dv < 1e-8) }
cr <- cov2cor(V[["30"]]); offd <- outer(band, band, "!="); cat(sprintf("max |between-band correlation| (L = 30): %.3f\n", max(abs(cr[offd]))))
saveRDS(list(beta = setNames(beta, paste(band, var, sep = ":")), band = band, var = var, V = V), sprintf("results_buf/dkcov%s.rds", suf))
cat(sprintf("wrote results_buf/dkcov%s.rds\n", suf))
