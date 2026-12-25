## =============================================================================
## star_buf_finebands.R -- (2026-12-13) does the GLS-vs-OLS gap come from coefficient heterogeneity WITHIN the
## coarse band B2? (independent review, round 2, N1). B2 (w >= 0.05) is split into K sub-bands of equal width in log w
## (i.e. equal ratios of wavenumber); B0 and B1 unchanged; per-mode means in all bands except B0 (as star_fe_buf.R).
## For K sub-bands: band-wise OLS-within, WLS-within (1/q_j), and the joint (GLS) ML fit; in-sample one-step MSE
## (unweighted, whole grid, via Parseval) and 2024 one-step CRPS/RMSE on the study domain for
## OLS-within + STAR (ML on fixed residuals) and the joint model; Driscoll-Kraay SEs (L = 30) for the GLS-OLS z.
## Usage: Rscript scripts/run_buf15.R scripts/star_buf_finebands.R <K>   -> results_buf/finebands_K<K>.rds
## =============================================================================
args <- commandArgs(trailingOnly = TRUE); K <- if (length(args)) as.integer(args[1]) else 5L
source(file.path("R", "star_mcmc.R")); source(file.path("R", "star_collapsed.R"))
source(file.path("R", "star_suffstat.R")); source(file.path("R", "era5_design.R"))
S <- readRDS("results_my/stats_buf15_cspl8_2019-2023.rds"); acc <- S$acc_s; xn <- S$xnames; d <- acc$d; TT <- acc$T; n <- acc$n
m1 <- length(unique(S$lon)); m2 <- n / m1; L <- star_light_pr(m1, m2); TAU2 <- 1e4
w <- (2 - L$D1) + (2 - L$D2); B1idx <- which(w > 0 & w < 0.05); b2 <- which(w >= 0.05)
cuts <- exp(seq(log(0.05), log(8), length.out = K + 1));   # equal widths in log w (scales, not counts)
 g2 <- cut(w[b2], cuts, include.lowest = TRUE, labels = FALSE)
bands <- c(list(B0 = L$j0, B1 = B1idx), setNames(lapply(seq_len(K), function(k) b2[g2 == k]), paste0("B2_", seq_len(K))))
fe_band <- setNames(names(bands) != "B0", names(bands))
static <- c("elevation_m", "land_sea_mask")
diag_cols <- sapply(seq_len(d), function(k) which(acc$ij[, 1] == k & acc$ij[, 2] == k)); Gd <- acc$G[, diag_cols, drop = FALSE]
cols <- lapply(names(bands), function(b) { idx <- bands[[b]]; keep <- colSums(Gd[idx, -1, drop = FALSE]) > 1e-14 * colSums(Gd[, -1, drop = FALSE])
  keep[xn %in% static] <- FALSE; which(keep) }); names(cols) <- names(bands)
cat(sprintf("K = %d; w cut points: %s\n", K, paste(signif(cuts, 3), collapse = " "))); print(sapply(bands, length))
nm <- c(ETA_NAMES_I, "log_sq", "log_kap1")
modes_of <- function(th) { md <- star_modes(star_eta_to_psi(th[ETA_NAMES_I]), L); md$lam[B1idx] <- md$lam[B1idx] * exp(-th[["log_kap1"]]); md }
A_of <- function(ph) (1 - ph^2) + (TT - 1) * (1 - ph)^2
Bm_of <- function(idx, ph) (1 - ph) * (ph * (acc$first[idx, , drop = FALSE] + acc$last[idx, , drop = FALSE]) + (1 - ph) * acc$S[idx, , drop = FALSE])
band_mat <- function(b, md, sq) { idx <- bands[[b]]; lam <- md$lam[idx]; ph <- md$phi[idx]; q <- sq / lam
  r <- ss_quad(acc, idx, lam, ph, sq); M <- ut_to_sym(colSums(r$Q), d, acc$ij); extra <- 0
  if (fe_band[[b]]) { A <- A_of(ph); M <- M - crossprod(Bm_of(idx, ph) / sqrt(A * q)); extra <- sum(log(2 * pi * q / A)) }
  list(M = M, slf = r$slf, extra = extra) }
loglik <- function(th, keep = FALSE) { names(th) <- nm; if (abs(th[["log_kap1"]]) > 8) return(-1e12)
  md <- modes_of(th); if (!star_psi_ok(md)) return(-1e12); sq <- exp(th[["log_sq"]]); lm <- -0.5 * n * TT * log(2 * pi); betas <- list()
  for (b in names(bands)) { B <- band_mat(b, md, sq); k <- 1 + cols[[b]]
    lm <- lm - 0.5 * (B$slf + B$M[1, 1] + length(k) * log(TAU2)) + 0.5 * B$extra
    R <- tryCatch(chol(B$M[k, k] + diag(length(k)) / TAU2), error = function(e) NULL); if (is.null(R)) return(-1e12)
    z <- backsolve(R, B$M[k, 1], transpose = TRUE); lm <- lm - 0.5 * (-sum(z^2) + 2 * sum(log(diag(R))))
    if (keep) betas[[b]] <- setNames(drop(backsolve(R, z)), xn[cols[[b]]]) }
  if (keep) return(list(lm = lm, betas = betas)); if (is.finite(lm)) lm else -1e12 }
fit_ml <- function(f, th0) { o <- optim(th0, function(t) -f(t), method = "BFGS", control = list(maxit = 3000, reltol = 1e-15, ndeps = rep(1e-5, length(nm))))
  th <- setNames(o$par, nm); g0 <- function(v) { t2 <- th; t2[c("a0", "log_lam0")] <- v; -f(t2) }
  o0 <- optim(c(atanh(0.65), th[["log_lam0"]]), g0, method = "Nelder-Mead", control = list(reltol = 1e-12, maxit = 500))
  if (-o0$value > -o$value) th[c("a0", "log_lam0")] <- o0$par; th }
F0 <- readRDS("results_buf/fe_buf.rds"); th0 <- F0$theta$bandGLS[nm]
t0 <- proc.time()[["elapsed"]]; th_gls <- fit_ml(loglik, th0); LG <- loglik(th_gls, TRUE)
cat(sprintf("joint (GLS) fit: %.1f min, loglik %.1f (coarse bands: %.1f)\n", (proc.time()[["elapsed"]] - t0) / 60, LG$lm, F0$loglik_gls))
cvec <- function(betas) lapply(names(bands), function(b) { v <- c(1, rep(0, d - 1)); v[1 + match(names(betas[[b]]), xn)] <- -betas[[b]]; v })
Gw <- function(b, wt = NULL) { idx <- bands[[b]]; if (is.null(wt)) wt <- rep(1, length(idx))
  G <- ut_to_sym(colSums(acc$G[idx, , drop = FALSE] * wt), d, acc$ij); if (fe_band[[b]]) G <- G - crossprod(acc$S[idx, , drop = FALSE] * sqrt(wt)) / TT; G }
est <- function(wfun) { r <- lapply(names(bands), function(b) { G <- Gw(b, wfun(bands[[b]])); k <- 1 + cols[[b]]; setNames(drop(solve(G[k, k], G[k, 1])), xn[cols[[b]]]) }); names(r) <- names(bands); r }
beta_ols <- est(function(idx) NULL)
mean_within <- function(Cb) { m <- numeric(n); for (k in seq_along(bands)) if (fe_band[[k]]) { idx <- bands[[k]]; m[idx] <- drop(acc$S[idx, , drop = FALSE] %*% Cb[[k]]) / TT }; m }
mode_means <- function(th, Cb) { md <- modes_of(th); m <- numeric(n)
  for (k in seq_along(bands)) if (fe_band[[k]]) { idx <- bands[[k]]; ph <- md$phi[idx]; m[idx] <- drop(Bm_of(idx, ph) %*% Cb[[k]]) / A_of(ph) }; m }
res_stats <- function(Cb, m) { G <- H <- f1 <- fT <- numeric(n)
  for (k in seq_along(bands)) { idx <- bands[[k]]; cc <- Cb[[k]]; ij <- acc$ij; wq <- cc[ij[, 1]] * cc[ij[, 2]] * ifelse(ij[, 1] == ij[, 2], 1, 2)
    e1 <- drop(acc$first[idx, , drop = FALSE] %*% cc); eT <- drop(acc$last[idx, , drop = FALSE] %*% cc); sS <- drop(acc$S[idx, , drop = FALSE] %*% cc); mm <- m[idx]
    G[idx] <- drop(acc$G[idx, , drop = FALSE] %*% wq) - 2 * mm * sS + TT * mm^2
    H[idx] <- 0.5 * drop(acc$Hs[idx, , drop = FALSE] %*% wq) - mm * (2 * sS - e1 - eT) + (TT - 1) * mm^2
    f1[idx] <- e1 - mm; fT[idx] <- eT - mm }
  list(G = G, H = H, f = f1, l = fT) }
ll_z <- function(th, zs) { names(th) <- nm; if (abs(th[["log_kap1"]]) > 8) return(-1e12); md <- modes_of(th); if (!star_psi_ok(md)) return(-1e12)
  q <- exp(th[["log_sq"]]) / md$lam; ph <- md$phi; Q <- (1 + ph^2) * zs$G - ph^2 * (zs$f^2 + zs$l^2) - 2 * ph * zs$H
  v <- -0.5 * sum(TT * log(2 * pi) + log(q / (1 - ph^2)) + (TT - 1) * log(q) + Q / q); if (is.finite(v)) v else -1e12 }
## in-sample one-step MSE (unweighted = physical-space by Parseval): sum_j [ (1+phi^2)G - phi^2(f^2+l^2) ... ] uses t>=2 only
mse_in <- function(zs, ph) { Qc <- zs$G - zs$f^2 + ph^2 * (zs$G - zs$l^2) - 2 * ph * zs$H; sum(Qc) / (n * (TT - 1)) }
C_ols <- cvec(beta_ols); m_ols <- mean_within(C_ols); zs_ols <- res_stats(C_ols, m_ols)
th_ols <- fit_ml(function(t) ll_z(t, zs_ols), th_gls)
C_gls <- cvec(LG$betas); m_gls <- mode_means(th_gls, C_gls); zs_gls <- res_stats(C_gls, m_gls)
q_ols <- exp(th_ols[["log_sq"]]) / modes_of(th_ols)$lam
beta_wls <- est(function(idx) 1 / q_ols[idx])
insample <- c(OLS_STAR = mse_in(zs_ols, modes_of(th_ols)$phi), GLS = mse_in(zs_gls, modes_of(th_gls)$phi))
cat("in-sample unweighted one-step MSE:\n"); print(round(insample, 4))
## Driscoll-Kraay SE of the OLS-within coefficients (training pass, scores only)
sc <- lapply(names(bands), function(b) matrix(0, TT, length(cols[[b]]))); names(sc) <- names(bands); tt <- 0
for (y in S$years) { D <- era5_year_design(y, S$spec, S$K, S$std)
  for (t in seq_along(D$dates)) { tt <- tt + 1; As <- spec_transform(D$A[(t - 1) * n + seq_len(n), , drop = FALSE], L$B1, L$B2)
    for (k in seq_along(bands)) { b <- names(bands)[k]; idx <- bands[[b]]; Aq <- As[idx, , drop = FALSE]; if (fe_band[[k]]) Aq <- Aq - acc$S[idx, , drop = FALSE] / TT
      kk <- 1 + cols[[b]]; e <- drop(Aq %*% C_ols[[k]]); sc[[b]][tt, ] <- drop(crossprod(Aq[, kk, drop = FALSE], e)) } }
  cat("DK pass", y, "\n"); rm(D); invisible(gc()) }
dk <- function(Sm, Lb) { Sm <- scale(Sm, scale = FALSE); V <- crossprod(Sm)
  for (l in seq_len(Lb)) { G <- crossprod(Sm[-(1:l), , drop = FALSE], Sm[1:(TT - l), , drop = FALSE]); V <- V + (1 - l / (Lb + 1)) * (G + t(G)) }; V }
Z <- do.call(rbind, lapply(names(bands), function(b) { G <- Gw(b); k <- 1 + cols[[b]]; Bi <- solve(G[k, k]); se <- sqrt(diag(Bi %*% dk(sc[[b]], 30) %*% Bi))
  data.frame(band = b, var = xn[cols[[b]]], ols = beta_ols[[b]], wls = beta_wls[[b]], gls = LG$betas[[b]][xn[cols[[b]]]], dk30 = se) }))
Z$z_gls <- (Z$gls - Z$ols) / Z$dk30; Z$z_wls <- (Z$wls - Z$ols) / Z$dk30
cat("\n|GLS-OLS|/DK30 > 2 by band:\n"); print(tapply(abs(Z$z_gls) > 2, Z$band, function(v) sprintf("%d/%d", sum(v), length(v))))
cat("median |GLS-OLS|/DK30 by band:\n"); print(round(tapply(abs(Z$z_gls), Z$band, median), 2))
## 2024 scoring on the study domain
Emul <- function(x, A = L$B1$E, B = L$B2$E) as.vector(B %*% matrix(x, m2, m1) %*% t(A))
cg <- function(e, s) { z <- e / s; s * (z * (2 * pnorm(z) - 1) + 2 * dnorm(z) - 1 / sqrt(pi)) }
orig <- S$lon >= 5 - 1e-9 & S$lon <= 25 + 1e-9 & S$lat >= 42 - 1e-9 & S$lat <= 55 + 1e-9
resid_spec <- function(As, Cb, m) { r <- numeric(n); for (k in seq_along(bands)) r[bands[[k]]] <- drop(As[bands[[k]], , drop = FALSE] %*% Cb[[k]]); r - m }
MOD <- list(OLS_STAR = list(C = C_ols, m = m_ols, th = th_ols), GLS = list(C = C_gls, m = m_gls, th = th_gls))
for (k in names(MOD)) { md <- modes_of(MOD[[k]]$th); MOD[[k]]$phi <- md$phi; MOD[[k]]$sd <- sqrt(Emul(exp(MOD[[k]]$th[["log_sq"]]) / md$lam, L$B1$E^2, L$B2$E^2))
  MOD[[k]]$prev <- resid_spec(acc$last, MOD[[k]]$C, MOD[[k]]$m) }
D <- era5_year_design(2024, S$spec, S$K, S$std); nd <- length(D$dates); crd <- se2 <- c90 <- matrix(NA, nd, 2, dimnames = list(NULL, names(MOD)))
for (t in seq_len(nd)) { As <- spec_transform(D$A[(t - 1) * n + seq_len(n), , drop = FALSE], L$B1, L$B2)
  for (k in names(MOD)) { r <- resid_spec(As, MOD[[k]]$C, MOD[[k]]$m); e <- Emul(r - MOD[[k]]$phi * MOD[[k]]$prev); MOD[[k]]$prev <- r
    crd[t, k] <- mean(cg(e[orig], MOD[[k]]$sd[orig])); se2[t, k] <- mean(e[orig]^2); c90[t, k] <- mean(abs(e[orig] / MOD[[k]]$sd[orig]) <= qnorm(0.95)) } }
sc_tab <- cbind(CRPS = colMeans(crd), RMSE = sqrt(colMeans(se2)), cov90 = colMeans(c90))
cat("\n2024 study domain (coarse bands: OLS+STAR 0.5579, GLS 0.6044):\n"); print(signif(sc_tab, 4))
saveRDS(list(K = K, cuts = cuts, sizes = sapply(bands, length), theta = list(gls = th_gls, ols = th_ols), loglik_gls = LG$lm, coef = Z,
             insample = insample, scores = sc_tab, crps_day = crd), sprintf("results_buf/finebands_K%d.rds", K))
cat("wrote", sprintf("results_buf/finebands_K%d.rds", K), "\n")
