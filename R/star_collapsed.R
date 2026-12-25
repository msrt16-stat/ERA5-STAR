## =============================================================================
## star_collapsed.R -- COLLAPSED MCMC for the GMRF + STAR model with nugget on a
## torus lattice (domestic paper, option A).  Source after star_mcmc.R.
##
## Model as in star_mcmc.R:  Y_t = X_t beta + U_t + e_t,  U_t = Phi U_{t-1} + w_t,
##   w_t ~ N(0, sigma_q Lambda^{-1}),  U_1 stationary,  e_t ~ N(0, sigma_e2 I).
## Spectral proposition (DRAFT; proof in the manuscript): on the torus a real
## orthonormal Fourier basis E (= E1 x E2) diagonalises Lambda and Phi, with
##   lambda_j = 1 + b100 d2_j + b010 d1_j + b110 d1_j d2_j,
##   phi_j    = b001 + b101 d2_j + b011 d1_j + b111 d1_j d2_j,   d = 2 cos(2 pi k / m).
## Then z_tj = (E' Y_t)_j is, independently over modes j, an AR(1) observed with noise:
##   z_tj = (E' X_t beta)_j + u_tj + e_tj,  u_tj = phi_j u_{t-1,j} + N(0, sigma_q / lambda_j),
##   u_1j ~ N(0, sigma_q / (lambda_j (1 - phi_j^2))),  e_tj ~ N(0, sigma_e2).
## A scalar Kalman filter per mode gives the exact likelihood.  Its gains and
## prediction variances F_tj do not depend on the data, so one pass whitens y and
## every column of X (linear), and beta ~ N(0, tau2 I) is integrated analytically:
##   log p(Y | theta) = -1/2 [ nT log 2pi + sum log F + y~'y~ - b' A^{-1} b + log|A| + p log tau2 ],
##   A = X~'X~ + I / tau2,  b = X~'y~   (y~, X~: standardised innovations).
## MCMC targets p(theta | Y), theta = (psi, log sigma_e2, log sigma_q), with
##   psi ~ N(0, prior_sd^2 I) on {lambda_j > 0, |phi_j| < 1 for all j},
##   uniform priors on the standard deviations: p(log sigma2) propto sigma2^{1/2},
## by adaptive random-walk Metropolis (Haario et al. 2001: proposal covariance learned
## during burn-in, then frozen); beta | theta, Y is drawn exactly at every iteration.
## =============================================================================

#' Transform data once: Fourier coefficients of y and of every column of X.
#' Y: T x n;  X: T x n x p  (index s = (i-1) m2 + j as in star_stencils).
#' boundary = "torus" (real Fourier basis, the student's periodic stencils) or "neumann"
#' (reflecting boundary: DCT-II basis, d = 2 cos(pi k / m); the same proposition holds because the
#' 1-D reflecting adjacency, its tensor products and hence Lambda and Phi are all diagonal in it).
star_prep <- function(Y, X, st, boundary = "torus") {
  bas <- if (boundary == "torus") star_fourier_basis else function(m) {
    k <- seq_len(m); p <- 0:(m - 1); E <- outer(k, p, function(k, p) cos(pi * p * (k - 0.5) / m))
    list(E = sweep(E, 2, c(sqrt(1 / m), rep(sqrt(2 / m), m - 1)), `*`), d = 2 * cos(pi * p / m)) }
  B1 <- bas(st$m1); B2 <- bas(st$m2); Ek <- kronecker(B1$E, B2$E)
  p <- dim(X)[3]; TT <- nrow(Y)
  Zx <- array(0, c(TT, st$n, p)); for (k in 1:p) Zx[, , k] <- matrix(X[, , k], TT) %*% Ek
  list(Zy = Y %*% Ek, Zx = Zx, D1 = rep(B1$d, each = st$m2), D2 = rep(B2$d, times = st$m1),
       j0 = which(rep(B1$d, each = st$m2) == 2 & rep(B2$d, times = st$m1) == 2),   # constant (spatial-mean) mode
       n = st$n, TT = TT, p = p, Ek = Ek, boundary = boundary, Zxc = aperm(Zx, c(3, 1, 2)))   # Zxc: p x T x n for the C++ kernel
}
#' Separate constant mode (option B): if psi also carries "phi0" and "log_lam0", the constant mode j0
#' (the daily spatial mean, up to the factor sqrt(n)) is an AR(1) with its own coefficient phi0 and
#' innovation variance sigma_q / lam0 = sigma_q exp(-log_lam0); the stencils then act on modes j != j0
#' only (equivalently an intrinsic STAR field with a sum-to-zero constraint plus a scalar daily level).
#' The admissibility constraint lambda_j > 0, |phi_j| < 1 is then required for j != j0 only.
star_modes <- function(psi, pr) {
  md <- list(lam = 1 + psi[["b100"]] * pr$D2 + psi[["b010"]] * pr$D1 + psi[["b110"]] * pr$D1 * pr$D2,
             phi = psi[["b001"]] + psi[["b101"]] * pr$D2 + psi[["b011"]] * pr$D1 + psi[["b111"]] * pr$D1 * pr$D2)
  if ("phi0" %in% names(psi)) { md$lam[pr$j0] <- exp(psi[["log_lam0"]]); md$phi[pr$j0] <- psi[["phi0"]] }
  md
}
star_psi_ok <- function(md) all(is.finite(md$lam), is.finite(md$phi)) && min(md$lam) > 0 && max(abs(md$phi)) < 1
#' Whitened innovations of y and X (T x n and T x n x p) and sum log F.
star_whiten <- function(psi, se2, sq, pr) {
  md <- star_modes(psi, pr); q <- sq / md$lam; phi <- md$phi
  TT <- pr$TT; p <- pr$p
  ay <- rep(0, pr$n); ax <- matrix(0, pr$n, p); P <- q / (1 - phi^2)
  wy <- matrix(0, TT, pr$n); wx <- array(0, c(TT, pr$n, p)); slf <- 0
  for (t in 1:TT) {
    F <- P + se2; sF <- sqrt(F); K <- P / F
    vy <- pr$Zy[t, ] - ay; vx <- matrix(pr$Zx[t, , ], pr$n, p) - ax
    wy[t, ] <- vy / sF; wx[t, , ] <- vx / sF; slf <- slf + sum(log(F))
    ay <- phi * (ay + K * vy); ax <- phi * (ax + K * vx)
    P <- phi^2 * P * (1 - K) + q
  }
  list(wy = wy, wx = wx, slf = slf)
}
#' Sufficient statistics of the whitened data: C++ kernel (R/star_kernel.cpp) if Rcpp is available,
#' otherwise the pure-R filter above.  Both give identical results (tests/test_star_collapsed.R).
.star_kernel_env <- new.env()
star_use_cpp <- function() {
  if (is.null(.star_kernel_env$ok)) {
    .star_kernel_env$ok <- requireNamespace("Rcpp", quietly = TRUE) &&
      !inherits(try(Rcpp::sourceCpp(file.path("R", "star_kernel.cpp"), env = .star_kernel_env), silent = TRUE), "try-error")
  }
  isTRUE(.star_kernel_env$ok) && isTRUE(getOption("star.cpp", TRUE))
}
star_ss <- function(psi, se2, sq, pr) {
  md <- star_modes(psi, pr)
  if (star_use_cpp()) return(.star_kernel_env$star_kalman_ss(pr$Zy, pr$Zxc, md$lam, md$phi, se2, sq, pr$p))
  w <- star_whiten(psi, se2, sq, pr); y <- as.vector(w$wy); Xw <- matrix(w$wx, ncol = pr$p)
  list(slf = w$slf, yy = sum(y^2), Xy = drop(crossprod(Xw, y)), XX = crossprod(Xw))
}
#' log p(Y | psi, sigma_e2, sigma_q) with beta ~ N(0, tau2 I) integrated out; also beta | theta, Y.
star_logmarg <- function(psi, se2, sq, pr, tau2 = 100, draw_beta = FALSE) {
  if (!star_psi_ok(star_modes(psi, pr))) return(if (draw_beta) list(lm = -Inf) else -Inf)
  ss <- star_ss(psi, se2, sq, pr)
  R <- chol(ss$XX + diag(pr$p) / tau2); z <- backsolve(R, ss$Xy, transpose = TRUE)
  lm <- -0.5 * (pr$n * pr$TT * log(2 * pi) + ss$slf + ss$yy - sum(z^2) + 2 * sum(log(diag(R))) + pr$p * log(tau2))
  if (!draw_beta) return(lm)
  list(lm = lm, beta = drop(backsolve(R, z + rnorm(pr$p))), beta_mean = drop(backsolve(R, z)))
}
#' log prior of theta = (psi, log se2, log sq): N(0, prior_sd^2) on psi; uniform on the SDs.
#' Name-based: every element other than log_se2 / log_sq is a psi component (7 stencil coefficients,
#' plus phi0 and log_lam0 when the constant mode is separate).
star_logprior <- function(th, prior_sd = 10) {
  ip <- setdiff(names(th), c("log_se2", "log_sq"))
  sum(dnorm(th[ip], 0, prior_sd, log = TRUE)) + 0.5 * th[["log_se2"]] + 0.5 * th[["log_sq"]]
}
#' Unconstrained ("corner") parametrisation eta of the admissible region.  lambda and phi are bilinear
#' in (d1, d2), so each is fixed by its values at the corners (d1, d2) in {(2,2), (2,-2), (-2,2), (-2,-2)}:
#'   f = a + b d2 + c d1 + e d1 d2,  a = sum(c)/4, b = (c1 - c2 + c3 - c4)/8, c = (c1 + c2 - c3 - c4)/8,
#'   e = (c1 - c2 - c3 + c4)/16.
#' lambda: corners = 4 softmax(0, l1, l2, l3) (positive; mean 1 gives the constant term 1);
#' phi: corners = tanh(a1..a4) in (-1, 1).  On the box [-2, 2]^2, which contains every d, this is a
#' bijection with {lambda > 0, |phi| < 1}.  Constant mode: phi0 = tanh(a0), lam0 = exp(log_lam0).
ETA_NAMES <- c("l1", "l2", "l3", "a1", "a2", "a3", "a4", "a0", "log_lam0")
corner_coef <- function(cc) { cc <- unname(cc); c(a = sum(cc) / 4, b = (cc[1] - cc[2] + cc[3] - cc[4]) / 8,
                              c = (cc[1] + cc[2] - cc[3] - cc[4]) / 8, e = (cc[1] - cc[2] - cc[3] + cc[4]) / 16) }
#' Intrinsic variant (names m1, m2 instead of l1..l3): lambda(2, 2) = 0 exactly and the other three
#' corners are 4 softmax(0, m1, m2); lambda_j > 0 for every j != j0 (bilinear, zero only at the corner).
#' The STAR field on the non-constant modes is then an intrinsic GMRF; the constant mode is the AR(1) level.
ETA_NAMES_I <- c("m1", "m2", "a1", "a2", "a3", "a4", "a0", "log_lam0")
star_eta_to_psi <- function(eta) {
  if ("m1" %in% names(eta)) { lw <- c(0, eta[["m1"]], eta[["m2"]]); w <- exp(lw - max(lw)); L <- corner_coef(c(0, 4 * w / sum(w))) } else {
  lw <- c(0, eta[["l1"]], eta[["l2"]], eta[["l3"]]); w <- exp(lw - max(lw))   # stable softmax
  L <- corner_coef(4 * w / sum(w)) }
  P <- corner_coef(tanh(eta[c("a1", "a2", "a3", "a4")]))
  c(b100 = L[["b"]], b010 = L[["c"]], b110 = L[["e"]], b001 = P[["a"]], b011 = P[["c"]], b101 = P[["b"]], b111 = P[["e"]],
    phi0 = tanh(eta[["a0"]]), log_lam0 = eta[["log_lam0"]])
}
#' Prior in the corner parametrisation (final domestic specification): l_k ~ N(0, 2^2) (lambda corner
#' weights within a factor of about e^4 of each other a priori), a_k ~ N(0, 1.5^2) (phi corners
#' roughly uniform on (-1, 1)), log_lam0 ~ N(0, 10^2); uniform priors on the SDs as before.
star_logprior_eta <- function(th) sum(dnorm(th[intersect(c("l1", "l2", "l3", "m1", "m2"), names(th))], 0, 2, log = TRUE)) +
  sum(dnorm(th[c("a1", "a2", "a3", "a4", "a0")], 0, 1.5, log = TRUE)) + dnorm(th[["log_lam0"]], 0, 10, log = TRUE) +
  (if ("log_se2" %in% names(th)) 0.5 * th[["log_se2"]] else 0) + 0.5 * th[["log_sq"]]
star_psi_names <- function(sep0 = FALSE) c(PSI_STAR, if (sep0) c("phi0", "log_lam0"))

#' Collapsed adaptive random-walk Metropolis.  Returns draws of psi, beta, sigma_e2, sigma_q.
#' Adaptation (burn-in only): every 50 iterations the proposal covariance is the empirical covariance
#' of the second half of the draws so far (the early, non-stationary part is discarded), scaled by
#' 2.38^2 / d and a factor tuned towards acceptance 0.234; frozen after burn-in.
#' beta | theta, Y uses the Cholesky factor cached from the last accepted likelihood evaluation.
star_collapsed_mcmc <- function(pr, n_iter = 6000, n_burn = 2000, init = NULL, tau2 = 100, prior_sd = 10,
                                seed = NULL, adapt_from = 200, verbose = 0, sep0 = FALSE, eta = FALSE, intrinsic = FALSE) {
  if (!is.null(seed)) set.seed(seed)
  if (eta) sep0 <- TRUE                     # the corner parametrisation includes the separate constant mode
  pn <- star_psi_names(sep0); np <- length(pn)
  en <- if (intrinsic) ETA_NAMES_I else ETA_NAMES
  nm <- c(if (eta) en else pn, "log_se2", "log_sq"); d <- length(nm)
  topsi <- if (eta) function(th) star_eta_to_psi(th[en]) else function(th) th[pn]
  lprior <- if (eta) star_logprior_eta else function(th) star_logprior(th, prior_sd)
  th <- if (is.null(init)) setNames(c(-0.15, -0.15, 0, 0.4, 0.1, 0.1, 0, if (sep0) c(0.5, 0), log(0.1), log(1)), nm) else init[nm]
  ev <- function(th) {
    psi <- topsi(th); md <- star_modes(psi, pr); if (!star_psi_ok(md)) return(list(lp = -Inf))
    ss <- star_ss(psi, exp(th[["log_se2"]]), exp(th[["log_sq"]]), pr)
    R <- chol(ss$XX + diag(pr$p) / tau2); z <- backsolve(R, ss$Xy, transpose = TRUE)
    lm <- -0.5 * (pr$n * pr$TT * log(2 * pi) + ss$slf + ss$yy - sum(z^2) + 2 * sum(log(diag(R))) + pr$p * log(tau2))
    list(lp = lm + lprior(th), R = R, z = z)
  }
  cur <- ev(th); stopifnot(is.finite(cur$lp))
  Sig <- if (eta) diag(rep(1e-3, d)) else diag(c(rep(1e-4, 7), if (sep0) c(1e-4, 1e-2), 1e-2, 1e-2)); sc <- 2.38^2 / d; hist <- matrix(NA, n_iter, d, dimnames = list(NULL, nm)); acc <- 0; acc_post <- 0
  out <- matrix(NA_real_, n_iter, np + pr$p + 2,
                dimnames = list(NULL, c(pn, paste0("beta", 1:pr$p), "sigma_e2", "sigma_q")))
  for (it in seq_len(n_iter)) {
    if (it > adapt_from && it <= n_burn && it %% 50 == 0) {
      Sig <- cov(hist[(it %/% 2):(it - 1), , drop = FALSE]) + diag(1e-10, d)
      sc <- sc * exp(acc / 50 - 0.234); acc <- 0
    }
    prop <- th + drop(t(chol(sc * Sig)) %*% rnorm(d)); names(prop) <- nm
    new <- ev(prop)
    if (log(runif(1)) < new$lp - cur$lp) { th <- prop; cur <- new; acc <- acc + 1; if (it > n_burn) acc_post <- acc_post + 1 }
    hist[it, ] <- th
    beta <- drop(backsolve(cur$R, cur$z + rnorm(pr$p)))
    out[it, ] <- c(topsi(th), beta, exp(th[["log_se2"]]), exp(th[["log_sq"]]))
    if (verbose && it %% verbose == 0) cat(sprintf("iter %d  lp %.2f  se2 %.4f  sq %.4f\n", it, cur$lp, exp(th[["log_se2"]]), exp(th[["log_sq"]])))
  }
  list(draws = out, theta = hist, burn = n_burn, prop_cov = sc * Sig, acc_rate = acc_post / max(1, n_iter - n_burn))
}


#' Blocked collapsed sampler for the final specification (eta = TRUE, intrinsic or not).
#'  * fix_se2: numeric -> sigma_e^2 is fixed at that value (0 allowed: the Kalman filter then
#'    observes the state exactly, F = P > 0) and log_se2 is not sampled; NULL -> sampled as before.
#'  * Block 1: stencil corners + log_sq (+ log_se2), one full likelihood evaluation.
#'    Block 2: (a0, log_lam0), which enter ONLY the constant mode j0.  The beta-integrated likelihood
#'    depends on the data through sums over modes of (slf, yy, Xy, XX), so block 2 needs only the
#'    j0 term: ss = ss_rest + ss_j0(a0, log_lam0), with ss_rest cached at the last block-1 move.
#'    Block 2 is updated n_inner0 times per iteration at negligible cost.
#'  Each block has its own adaptive RWM proposal (same rule as star_collapsed_mcmc, burn-in only).
star_collapsed_mcmc2 <- function(pr, n_iter = 6000, n_burn = 2000, init, tau2 = 100, fix_se2 = NULL,
                                 intrinsic = TRUE, n_inner0 = 5, seed = NULL, adapt_from = 200, verbose = 0) {
  if (!is.null(seed)) set.seed(seed)
  stopifnot(star_use_cpp())
  en <- if (intrinsic) ETA_NAMES_I else ETA_NAMES; pn <- star_psi_names(TRUE); np <- length(pn)
  nm <- c(en, if (is.null(fix_se2)) "log_se2", "log_sq"); d <- length(nm)
  b2 <- c("a0", "log_lam0"); b1 <- setdiff(nm, b2); B <- list(b1, b2)
  th <- init[nm]; j0 <- pr$j0; p <- pr$p
  se2_of <- function(th) if (is.null(fix_se2)) exp(th[["log_se2"]]) else fix_se2
  kern <- .star_kernel_env$star_kalman_ss
  ss0_of <- function(md, se2, sq) kern(pr$Zy[, j0, drop = FALSE], as.vector(pr$Zxc[, , j0]), md$lam[j0], md$phi[j0], se2, sq, p)
  finish <- function(ss, th) {
    R <- chol(ss$XX + diag(p) / tau2); z <- backsolve(R, ss$Xy, transpose = TRUE)
    lm <- -0.5 * (pr$n * pr$TT * log(2 * pi) + ss$slf + ss$yy - sum(z^2) + 2 * sum(log(diag(R))) + p * log(tau2))
    list(lp = lm + star_logprior_eta(th), R = R, z = z)
  }
  addss <- function(a, b) list(slf = a$slf + b$slf, yy = a$yy + b$yy, Xy = a$Xy + b$Xy, XX = a$XX + b$XX)
  subss <- function(a, b) list(slf = a$slf - b$slf, yy = a$yy - b$yy, Xy = a$Xy - b$Xy, XX = a$XX - b$XX)
  ev_full <- function(th) {
    md <- star_modes(star_eta_to_psi(th[en]), pr); if (!star_psi_ok(md)) return(list(lp = -Inf))
    se2 <- se2_of(th); sq <- exp(th[["log_sq"]])
    ss <- kern(pr$Zy, pr$Zxc, md$lam, md$phi, se2, sq, p); ss0 <- ss0_of(md, se2, sq)
    c(finish(ss, th), list(rest = subss(ss, ss0)))
  }
  ev_0 <- function(th, rest) {
    md <- star_modes(star_eta_to_psi(th[en]), pr); if (!star_psi_ok(md)) return(list(lp = -Inf))
    c(finish(addss(rest, ss0_of(md, se2_of(th), exp(th[["log_sq"]]))), th), list(rest = rest))
  }
  cur <- ev_full(th); stopifnot(is.finite(cur$lp))
  Sig <- lapply(B, function(b) diag(1e-3, length(b))); sc <- sapply(B, function(b) 2.38^2 / length(b))
  acc <- c(0, 0); acc_post <- c(0, 0); hist <- matrix(NA, n_iter, d, dimnames = list(NULL, nm))
  h2 <- matrix(NA, n_iter * n_inner0, 2)          # block-2 history for its adaptation
  out <- matrix(NA_real_, n_iter, np + p + 2, dimnames = list(NULL, c(pn, paste0("beta", 1:p), "sigma_e2", "sigma_q")))
  k2 <- 0
  for (it in seq_len(n_iter)) {
    if (it > adapt_from && it <= n_burn && it %% 50 == 0) {
      Sig[[1]] <- cov(hist[(it %/% 2):(it - 1), b1, drop = FALSE]) + diag(1e-10, length(b1))
      Sig[[2]] <- cov(h2[(k2 %/% 2):k2, , drop = FALSE]) + diag(1e-10, 2)
      sc[1] <- sc[1] * exp(acc[1] / 50 - 0.234); sc[2] <- sc[2] * exp(acc[2] / (50 * n_inner0) - 0.234); acc <- c(0, 0)
    }
    prop <- th; prop[b1] <- th[b1] + drop(t(chol(sc[1] * Sig[[1]])) %*% rnorm(length(b1)))
    new <- ev_full(prop)
    if (log(runif(1)) < new$lp - cur$lp) { th <- prop; cur <- new; acc[1] <- acc[1] + 1; if (it > n_burn) acc_post[1] <- acc_post[1] + 1 }
    L2 <- t(chol(sc[2] * Sig[[2]]))
    for (i in seq_len(n_inner0)) {
      prop <- th; prop[b2] <- th[b2] + drop(L2 %*% rnorm(2))
      new <- ev_0(prop, cur$rest)
      if (log(runif(1)) < new$lp - cur$lp) { th <- prop; cur <- new; acc[2] <- acc[2] + 1; if (it > n_burn) acc_post[2] <- acc_post[2] + 1 }
      k2 <- k2 + 1; h2[k2, ] <- th[b2]
    }
    hist[it, ] <- th
    beta <- drop(backsolve(cur$R, cur$z + rnorm(p)))
    out[it, ] <- c(star_eta_to_psi(th[en]), beta, se2_of(th), exp(th[["log_sq"]]))
    if (verbose && it %% verbose == 0) cat(sprintf("iter %d  lp %.2f  phi0 %.3f  sq %.4f\n", it, cur$lp, tanh(th[["a0"]]), exp(th[["log_sq"]])))
  }
  list(draws = out, theta = hist, burn = n_burn, prop_cov = Map(`*`, sc, Sig),
       acc_rate = acc_post / c(1, n_inner0) / max(1, n_iter - n_burn), fix_se2 = fix_se2)
}
