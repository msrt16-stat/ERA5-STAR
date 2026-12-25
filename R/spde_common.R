## spde_common.R -- (2026-12-19; reconstructed 2026-12-23) shared code of the STAR vs separable SPDE comparison
## (PREREG_SPDE_2026-12-18.md, deviation D4: 60-day training windows; extension E1: four windows).
## Field: thinned main-model residuals (results_spde/resid_thin.rds, 54 x 41 = 2214 nodes, 1107 in the study region),
## per-node means of the training window subtracted (all days, all models).
##   M1 STAR on the 54 x 41 reflecting-boundary lattice: nine-point intrinsic stencil + constant mode, kappa1 on B1,
##      sigma_e^2 = 0, ML on the window (likelihood and optimiser of star_fe_buf.R, start: main-model estimate).
##      B1 is defined by the same wavelengths as B1 of the full lattice: on the lattice thinned by 2, w of a given
##      wavelength is about 4 times larger, so B1 = {j: 0 < w_j / 4 < 0.05} (41 modes; the same modes (k1, k2) as
##      B1 of the 108 x 83 lattice, whose eigenvalue formula gives the same set).
##   M3 site AR(1) per node (formulas of star_fe_buf.R).
##   M2 separable SPDE: R/spde_kalman.R.
## Scores on the 1107 study nodes: CRPS, squared error, 90% coverage of the marginals, joint log score per node of the
## 1107-dimensional Gaussian predictive on the deviance scale (-2 log density / 1107; half of it in nats), z^2 by
## distance to the study-region edge.
spde_lattice <- function() { L <- star_light_pr(54, 41); w <- (2 - L$D1) + (2 - L$D2); L$B1idx <- which(w / 4 > 0 & w / 4 < 0.05)
  k1 <- rep(0:53, each = 41); k2 <- rep(0:40, times = 54); wf <- (2 - 2 * cos(pi * k1 / 108)) + (2 - 2 * cos(pi * k2 / 83))
  stopifnot(identical(L$B1idx, which(wf > 0 & wf < 0.05)), length(L$B1idx) == 41); L }
spde_windows <- list(winter = 1:60, spring = 91:150, summer = 182:241, autumn = 274:333, year2023 = 1:365)
star_thin_fit <- function(r, L, th0) {             # r: days x 2214, centred; returns theta (ML) and log-likelihood
  Z <- t(sapply(seq_len(nrow(r)), function(t) as.vector(crossprod(L$B2$E, matrix(r[t, ], 41, 54)) %*% L$B1$E)))
  TT <- nrow(Z); zs <- list(G = colSums(Z^2), H = colSums(Z[-1, , drop = FALSE] * Z[-TT, , drop = FALSE]), f = Z[1, ], l = Z[TT, ], T = TT)
  nm <- names(th0); B1idx <- L$B1idx
  modes_of <- function(th) { md <- star_modes(star_eta_to_psi(th[ETA_NAMES_I]), L); md$lam[B1idx] <- md$lam[B1idx] * exp(-th[["log_kap1"]]); md }
  ll <- function(th) { names(th) <- nm; if (abs(th[["log_kap1"]]) > 8) return(-1e12)
    md <- modes_of(th); if (!star_psi_ok(md)) return(-1e12); q <- exp(th[["log_sq"]]) / md$lam; ph <- md$phi
    Q <- (1 + ph^2) * zs$G - ph^2 * (zs$f^2 + zs$l^2) - 2 * ph * zs$H
    v <- -0.5 * sum(zs$T * log(2 * pi) + log(q / (1 - ph^2)) + (zs$T - 1) * log(q) + Q / q); if (is.finite(v)) v else -1e12 }
  o <- optim(th0, function(t) -ll(t), method = "BFGS", control = list(maxit = 3000, reltol = 1e-15, ndeps = rep(1e-5, length(nm))))
  th <- setNames(o$par, nm); g0 <- function(v) { t2 <- th; t2[c("a0", "log_lam0")] <- v; -ll(t2) }
  o0 <- optim(c(atanh(0.65), th[["log_lam0"]]), g0, method = "Nelder-Mead", control = list(reltol = 1e-12, maxit = 500))
  if (-o0$value > -o$value) { th[c("a0", "log_lam0")] <- o0$par
    o2 <- optim(th, function(t) -ll(t), method = "BFGS", control = list(maxit = 2000, reltol = 1e-15, ndeps = rep(1e-5, length(nm))))
    if (-o2$value > -o0$value) th <- setNames(o2$par, nm) }
  md <- modes_of(th); list(theta = th, ll = ll(th), phi = md$phi, q = exp(th[["log_sq"]]) / md$lam) }
site_fit <- function(r) { TT <- nrow(r); G <- colSums(r^2); H <- colSums(r[-1, , drop = FALSE] * r[-TT, , drop = FALSE])
  rho <- H / (G - r[TT, ]^2); s <- sqrt((G - r[1, ]^2 - 2 * rho * H + rho^2 * (G - r[TT, ]^2)) / (TT - 1)); list(rho = rho, s = s) }
crps_g <- function(e, s) { z <- e / s; s * (z * (2 * pnorm(z) - 1) + 2 * dnorm(z) - 1 / sqrt(pi)) }
## per-day scores on the study nodes, from predictive means/variances and a (constant) predictive covariance on them
day_scores <- function(e, v, Rchol) { st <- attr(Rchol, "study"); es <- e[, st, drop = FALSE]; vs <- v[, st, drop = FALSE]; no <- sum(st)
  ld <- 2 * sum(log(diag(Rchol))); qf <- colSums(backsolve(Rchol, t(es), transpose = TRUE)^2)
  list(crps = rowMeans(crps_g(es, sqrt(vs))), se = rowMeans(es^2), cov90 = rowMeans(abs(es / sqrt(vs)) <= qnorm(0.95)),
       logscore = (no * log(2 * pi) + ld + qf) / no, z2day = es^2 / vs) }
## one-step forecasts of the three models for the test days (indices `test` of the rows of r), filters running
## continuously from the start of 2023; returns per-model day scores
forecast_models <- function(r, test, star, site, spde, M, L, study) {
  out <- list(); prev <- r[test - 1, , drop = FALSE]
  ## STAR: e_t = E (z_t - phi z_{t-1}), predictive covariance E diag(q) E'
  Ek <- kronecker(L$B1$E, L$B2$E)                                    # 2214 x 2214, node s = (i-1) 41 + j
  es <- t(Ek %*% (t(r[test, , drop = FALSE] %*% Ek) - star$phi * t(prev %*% Ek)))
  Sg <- Ek[study, ] %*% (star$q * t(Ek[study, ])); vs <- matrix(rowSums(sweep(Ek^2, 2, star$q, `*`)), length(test), ncol(r), byrow = TRUE)
  R <- chol(Sg); attr(R, "study") <- study; out$STAR <- day_scores(es, vs, R)
  ## site AR(1): independent marginals
  e1 <- r[test, , drop = FALSE] - sweep(prev, 2, site$rho, `*`); v1 <- matrix(site$s^2, length(test), ncol(r), byrow = TRUE)
  R1 <- diag(site$s[study]); attr(R1, "study") <- study; out$siteAR1 <- day_scores(e1, v1, R1)
  ## SPDE: Kalman filter from 2023-01-01
  if (!is.null(spde)) { KF <- spde_filter(r[seq_len(max(test)), , drop = FALSE], spde, M); stopifnot(KF$t_conv < min(test))
    e2 <- r[test, , drop = FALSE] - KF$mean[test, , drop = FALSE]; v2 <- KF$var[test, , drop = FALSE]
    R2 <- chol(KF$S_conv[study, study]); attr(R2, "study") <- study; out$SPDE <- day_scores(e2, v2, R2); out$SPDE$t_conv <- KF$t_conv }
  out }
