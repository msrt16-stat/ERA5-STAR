## =============================================================================
## star_buf_qd1.R -- (2026-12-13) review round 3, issue B: the estimator matched to the evaluation metric.
## The one-step predictor is scored by its quasi-differenced error e_t = r_t - phi_j r_{t-1} (unweighted over modes),
## so the matched coefficient estimator is equal-weight quasi-differenced least squares with per-mode means
## integrated exactly (eq:fe with q_j = 1): "QD1". It is iterated with the STAR fit:
##   phi from STAR(ML) on OLS-within residuals -> QD1 beta(phi) -> STAR(ML) on QD1 residuals -> QD1 beta(phi) ... (3x)
## Compared with the main model (OLS-within + STAR): in-sample unweighted one-step MSE, 2024 CRPS/RMSE/coverage on the
## study domain, daily CRPS (for tests), and Driscoll-Kraay SEs (L = 30) of the QD1 coefficients.
## Bands: B0, B1 and B2 split into K sub-bands of equal width in log w (K = 1: the paper's three bands).
## Usage: Rscript scripts/run_buf15.R scripts/star_buf_qd1.R <K>   -> results_buf/qd1_K<K>.rds
## =============================================================================
args <- commandArgs(trailingOnly = TRUE); K <- if (length(args)) as.integer(args[1]) else 1L
source(file.path("R", "star_mcmc.R")); source(file.path("R", "star_collapsed.R"))
source(file.path("R", "star_suffstat.R")); source(file.path("R", "era5_design.R"))
S <- readRDS("results_my/stats_buf15_cspl8_2019-2023.rds"); acc <- S$acc_s; xn <- S$xnames; d <- acc$d; TT <- acc$T; n <- acc$n
m1 <- length(unique(S$lon)); m2 <- n / m1; L <- star_light_pr(m1, m2)
w <- (2 - L$D1) + (2 - L$D2); B1idx <- which(w > 0 & w < 0.05); b2 <- which(w >= 0.05)
cuts <- exp(seq(log(0.05), log(8), length.out = K + 1)); g2 <- cut(w[b2], cuts, include.lowest = TRUE, labels = FALSE)
bands <- c(list(B0 = L$j0, B1 = B1idx), if (K == 1) list(B2 = b2) else setNames(lapply(seq_len(K), function(k) b2[g2 == k]), paste0("B2_", seq_len(K))))
fe <- setNames(names(bands) != "B0", names(bands))
diag_cols <- sapply(seq_len(d), function(k) which(acc$ij[, 1] == k & acc$ij[, 2] == k)); Gd <- acc$G[, diag_cols, drop = FALSE]
cols <- lapply(names(bands), function(b) { idx <- bands[[b]]; keep <- colSums(Gd[idx, -1, drop = FALSE]) > 1e-14 * colSums(Gd[, -1, drop = FALSE])
  keep[xn %in% c("elevation_m", "land_sea_mask")] <- FALSE; which(keep) }); names(cols) <- names(bands)
nm <- c(ETA_NAMES_I, "log_sq", "log_kap1"); ii <- acc$ij[, 1]; jj <- acc$ij[, 2]
modes_of <- function(th) { md <- star_modes(star_eta_to_psi(th[ETA_NAMES_I]), L); md$lam[B1idx] <- md$lam[B1idx] * exp(-th[["log_kap1"]]); md }
A_of <- function(ph) (1 - ph^2) + (TT - 1) * (1 - ph)^2
Bm_of <- function(idx, ph) (1 - ph) * (ph * (acc$first[idx, , drop = FALSE] + acc$last[idx, , drop = FALSE]) + (1 - ph) * acc$S[idx, , drop = FALSE])
Mlev <- function(idx, isfe) { M <- ut_to_sym(colSums(acc$G[idx, , drop = FALSE]), d, acc$ij); if (isfe) M <- M - crossprod(acc$S[idx, , drop = FALSE]) / TT; M }
Mqd <- function(idx, ph, isfe) { F1 <- acc$first[idx, ii, drop = FALSE] * acc$first[idx, jj, drop = FALSE]; FT <- acc$last[idx, ii, drop = FALSE] * acc$last[idx, jj, drop = FALSE]
  M <- ut_to_sym(colSums((1 + ph^2) * acc$G[idx, , drop = FALSE] - ph^2 * (F1 + FT) - ph * acc$Hs[idx, , drop = FALSE]), d, acc$ij)
  if (isfe) M <- M - crossprod(Bm_of(idx, ph) / sqrt(A_of(ph))); M }
est <- function(M, k) drop(solve(M[k, k], M[k, 1]))
cvec <- function(betas) lapply(names(bands), function(b) { v <- c(1, rep(0, d - 1)); v[1 + cols[[b]]] <- -betas[[b]]; v })
means_lev <- function(Cb) { m <- numeric(n); for (k in seq_along(bands)) if (fe[[k]]) { idx <- bands[[k]]; m[idx] <- drop(acc$S[idx, , drop = FALSE] %*% Cb[[k]]) / TT }; m }
means_qd <- function(Cb, ph) { m <- numeric(n); for (k in seq_along(bands)) if (fe[[k]]) { idx <- bands[[k]]; m[idx] <- drop(Bm_of(idx, ph[idx]) %*% Cb[[k]]) / A_of(ph[idx]) }; m }
res_stats <- function(Cb, m) { G <- H <- f1 <- fT <- numeric(n)
  for (k in seq_along(bands)) { idx <- bands[[k]]; cc <- Cb[[k]]; wq <- cc[ii] * cc[jj] * ifelse(ii == jj, 1, 2)
    e1 <- drop(acc$first[idx, , drop = FALSE] %*% cc); eT <- drop(acc$last[idx, , drop = FALSE] %*% cc); sS <- drop(acc$S[idx, , drop = FALSE] %*% cc); mm <- m[idx]
    G[idx] <- drop(acc$G[idx, , drop = FALSE] %*% wq) - 2 * mm * sS + TT * mm^2
    H[idx] <- 0.5 * drop(acc$Hs[idx, , drop = FALSE] %*% wq) - mm * (2 * sS - e1 - eT) + (TT - 1) * mm^2
    f1[idx] <- e1 - mm; fT[idx] <- eT - mm }
  list(G = G, H = H, f = f1, l = fT) }
ll_z <- function(th, zs) { names(th) <- nm; if (abs(th[["log_kap1"]]) > 8) return(-1e12); md <- modes_of(th); if (!star_psi_ok(md)) return(-1e12)
  q <- exp(th[["log_sq"]]) / md$lam; ph <- md$phi; Q <- (1 + ph^2) * zs$G - ph^2 * (zs$f^2 + zs$l^2) - 2 * ph * zs$H
  v <- -0.5 * sum(TT * log(2 * pi) + log(q / (1 - ph^2)) + (TT - 1) * log(q) + Q / q); if (is.finite(v)) v else -1e12 }
fit_ml <- function(f, th0) { o <- optim(th0, function(t) -f(t), method = "BFGS", control = list(maxit = 3000, reltol = 1e-15, ndeps = rep(1e-5, length(nm))))
  th <- setNames(o$par, nm); g0 <- function(v) { t2 <- th; t2[c("a0", "log_lam0")] <- v; -f(t2) }
  o0 <- optim(c(atanh(0.65), th[["log_lam0"]]), g0, method = "Nelder-Mead", control = list(reltol = 1e-12, maxit = 500))
  if (-o0$value > -o$value) th[c("a0", "log_lam0")] <- o0$par; th }
mse_in <- function(zs, ph) sum(zs$G - zs$f^2 + ph^2 * (zs$G - zs$l^2) - 2 * ph * zs$H) / (n * (TT - 1))
ckf <- sprintf("results_buf/qd1_K%d_fits.rds", K)   # restartable: fits and per-year DK scores are cached
if (file.exists(ckf)) { CK <- readRDS(ckf); list2env(CK, environment()); cat("fits loaded from cache\n") } else {
th_start <- readRDS("results_buf/fe_buf.rds")$theta$bandOLS[nm]
## main model (OLS-within + STAR)
b_ols <- lapply(names(bands), function(b) est(Mlev(bands[[b]], fe[[b]]), 1 + cols[[b]])); names(b_ols) <- names(bands)
C_ols <- cvec(b_ols); m_ols <- means_lev(C_ols); z_ols <- res_stats(C_ols, m_ols); th_ols <- fit_ml(function(t) ll_z(t, z_ols), th_start)
## QD1, iterated with STAR
th <- th_ols; hist <- NULL
for (it in 1:3) { ph <- modes_of(th)$phi
  b_qd <- lapply(names(bands), function(b) est(Mqd(bands[[b]], ph[bands[[b]]], fe[[b]]), 1 + cols[[b]])); names(b_qd) <- names(bands)
  C_qd <- cvec(b_qd); m_qd <- means_qd(C_qd, ph); z_qd <- res_stats(C_qd, m_qd); th <- fit_ml(function(t) ll_z(t, z_qd), th)
  hist <- rbind(hist, c(iter = it, mse_in = mse_in(z_qd, modes_of(th)$phi), loglik = ll_z(th, z_qd), psi001 = star_eta_to_psi(th[ETA_NAMES_I])[["b001"]]))
  cat(sprintf("QD1 iteration %d: in-sample MSE %.4f, STAR loglik %.1f\n", it, hist[it, "mse_in"], hist[it, "loglik"])) }
th_qd <- th; ph_qd <- modes_of(th_qd)$phi; m_qd <- means_qd(C_qd, ph_qd)
saveRDS(list(b_ols = b_ols, C_ols = C_ols, m_ols = m_ols, z_ols = z_ols, th_ols = th_ols, b_qd = b_qd, C_qd = C_qd, th_qd = th_qd, ph_qd = ph_qd, m_qd = m_qd, hist = hist), ckf) }
insample <- c(OLS_STAR = mse_in(z_ols, modes_of(th_ols)$phi), QD1_STAR = mse_in(res_stats(C_qd, m_qd), ph_qd))
cat("in-sample unweighted one-step MSE:\n"); print(round(insample, 4))
## Driscoll-Kraay SE for QD1 (estimating equations in quasi-differenced, mean-adjusted form) and OLS-within
sc_q <- lapply(names(bands), function(b) matrix(0, TT - 1, length(cols[[b]]))); names(sc_q) <- names(bands); prevA <- NULL; tt <- 0
mux <- lapply(seq_along(bands), function(k) { idx <- bands[[k]]; if (fe[[k]]) Bm_of(idx, ph_qd[idx]) / A_of(ph_qd[idx]) else matrix(0, length(idx), d) })
for (y in S$years) { yf <- sprintf("results_buf/qd1_K%d_dk_%d.rds", K, y)
  if (file.exists(yf)) { YK <- readRDS(yf); for (b in names(bands)) sc_q[[b]][YK$rows, ] <- YK$sc[[b]]; tt <- max(YK$rows); prevA <- YK$lastA; cat("DK", y, "from cache\n"); next }
  t_from <- tt + 1; D <- era5_year_design(y, S$spec, S$K, S$std)
  for (t in seq_along(D$dates)) { As <- spec_transform(D$A[(t - 1) * n + seq_len(n), , drop = FALSE], L$B1, L$B2)
    if (!is.null(prevA)) { tt <- tt + 1
      for (k in seq_along(bands)) { b <- names(bands)[k]; idx <- bands[[b]]; p <- ph_qd[idx]
        Q <- As[idx, , drop = FALSE] - p * prevA[idx, , drop = FALSE] - (1 - p) * mux[[k]]
        e <- drop(Q %*% C_qd[[k]]); sc_q[[b]][tt, ] <- drop(crossprod(Q[, 1 + cols[[b]], drop = FALSE], e)) } }
    prevA <- As }
  rows <- t_from:tt; saveRDS(list(rows = rows, sc = lapply(sc_q, function(M) M[rows, , drop = FALSE]), lastA = prevA), yf)
  cat("DK pass", y, "\n"); rm(D); invisible(gc()) }
dk <- function(Sm, Lb) { Sm <- scale(Sm, scale = FALSE); V <- crossprod(Sm); Tn <- nrow(Sm)
  for (l in seq_len(Lb)) { G <- crossprod(Sm[-(1:l), , drop = FALSE], Sm[1:(Tn - l), , drop = FALSE]); V <- V + (1 - l / (Lb + 1)) * (G + t(G)) }; V }
COEF <- do.call(rbind, lapply(names(bands), function(b) { idx <- bands[[b]]; k <- 1 + cols[[b]]; M <- Mqd(idx, ph_qd[idx], fe[[b]]); Bi <- solve(M[k, k])
  data.frame(band = b, var = xn[cols[[b]]], qd1 = b_qd[[b]], ols = b_ols[[b]], dk30_qd1 = sqrt(diag(Bi %*% dk(sc_q[[b]], 30) %*% Bi))) }))
## 2024 scoring on the study domain
Emul <- function(x, A = L$B1$E, B = L$B2$E) as.vector(B %*% matrix(x, m2, m1) %*% t(A))
cg <- function(e, s) { z <- e / s; s * (z * (2 * pnorm(z) - 1) + 2 * dnorm(z) - 1 / sqrt(pi)) }
orig <- S$lon >= 5 - 1e-9 & S$lon <= 25 + 1e-9 & S$lat >= 42 - 1e-9 & S$lat <= 55 + 1e-9
resid_spec <- function(As, Cb, m) { r <- numeric(n); for (k in seq_along(bands)) r[bands[[k]]] <- drop(As[bands[[k]], , drop = FALSE] %*% Cb[[k]]); r - m }
MOD <- list(OLS_STAR = list(C = C_ols, m = m_ols, th = th_ols), QD1_STAR = list(C = C_qd, m = m_qd, th = th_qd))
for (k in names(MOD)) { md <- modes_of(MOD[[k]]$th); MOD[[k]]$phi <- md$phi; MOD[[k]]$q <- exp(MOD[[k]]$th[["log_sq"]]) / md$lam
  MOD[[k]]$sd <- sqrt(Emul(MOD[[k]]$q, L$B1$E^2, L$B2$E^2)); MOD[[k]]$prev <- resid_spec(acc$last, MOD[[k]]$C, MOD[[k]]$m) }
D <- era5_year_design(2024, S$spec, S$K, S$std); nd <- length(D$dates); crd <- se2 <- c90 <- matrix(NA, nd, 2, dimnames = list(NULL, names(MOD)))
for (t in seq_len(nd)) { As <- spec_transform(D$A[(t - 1) * n + seq_len(n), , drop = FALSE], L$B1, L$B2)
  for (k in names(MOD)) { r <- resid_spec(As, MOD[[k]]$C, MOD[[k]]$m); e <- Emul(r - MOD[[k]]$phi * MOD[[k]]$prev); MOD[[k]]$prev <- r
    crd[t, k] <- mean(cg(e[orig], MOD[[k]]$sd[orig])); se2[t, k] <- mean(e[orig]^2); c90[t, k] <- mean(abs(e[orig] / MOD[[k]]$sd[orig]) <= qnorm(0.95)) } }
sc_tab <- cbind(CRPS = colMeans(crd), RMSE = sqrt(colMeans(se2)), cov90 = colMeans(c90))
cat("\n2024 study domain:\n"); print(signif(sc_tab, 4))
d1 <- crd[, "QD1_STAR"] - crd[, "OLS_STAR"]
cbb <- function(d, blk, B = 19999) { set.seed(1); T <- length(d); dc <- d - mean(d); nb <- ceiling(T / blk)
  st <- replicate(B, { s0 <- sample.int(T, nb, replace = TRUE); idx <- (as.vector(outer(0:(blk - 1), s0, "+")) - 1) %% T + 1; mean(dc[idx[1:T]]) }); (1 + sum(abs(st) >= abs(mean(d)))) / (B + 1) }
tst <- c(rel = mean(d1) / mean(crd[, "OLS_STAR"]), p_cbb30 = cbb(d1, 30), p_cbb61 = cbb(d1, 61))
cat("QD1 vs OLS (2024 CRPS):\n"); print(signif(tst, 3))
saveRDS(list(K = K, sizes = sapply(bands, length), theta = list(ols = th_ols, qd1 = th_qd), iter = hist, insample = insample, coef = COEF,
             scores = sc_tab, crps_day = crd, test = tst, by_month = apply(crd, 2, function(x) tapply(x, as.integer(format(D$dates, "%m")), mean))),
        sprintf("results_buf/qd1_K%d.rds", K)); cat("wrote", sprintf("results_buf/qd1_K%d.rds", K), "\n")
