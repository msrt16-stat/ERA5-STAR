## =============================================================================
## star_mcmc.R -- corrected MCMC sampler for the GMRF + STAR model of the
## domestic paper (student's model; structure and notation as in
## legacy/ERA5_STAR_with_paper_figures.R).
##
## Model (torus lattice m1 x m2, n = m1 m2, sparse 9-point stencils):
##   Y_t = X_t beta + U_t + e_t,                e_t ~ N(0, sigma_e2 I)
##   U_t = Phi U_{t-1} + w_t,                   w_t ~ N(0, sigma_q Lambda^{-1})   (t >= 2)
##   U_1 ~ N(0, sigma_q IQ1^{-1}),  IQ1 = (I - Phi^2) Lambda   (stationary start)
##   Lambda = stencil(1; b100, b010; b110),  Phi = stencil(b001; b101, b011; b111)
## Lambda and Phi are symmetric and commute (same translation operators on the torus).
##
## Corrections relative to the student's sampler (see paper/CHANGES and tests):
##  (1) the Metropolis target for psi = (b100, b010, b110, b001, b011, b101, b111)
##      now includes the log-determinants of log f(U | psi, sigma_q):
##        + (T - 1)/2 log|Lambda| + 1/2 log|IQ1|  (both from sparse Cholesky factors);
##  (2) Gaussian draws from N(A^{-1} b, A^{-1}) with Matrix::Cholesky now undo the
##      fill-reducing permutation (A = P' L L' P):  x = P' L'^{-1} z;
##  (3) beta is drawn with a dense Cholesky (no permutation issue);
##  (4) random-walk proposal scales adapt during burn-in only (then fixed), several
##      chains, and convergence summaries (R-hat, ESS) are reported;
##  (5) the intercept is updated by ancillarity-sufficiency interweaving (ASIS; Yu & Meng,
##      2011): a non-centred draw beta0 | U, Y followed by a centred draw beta0 | W with
##      W_t = U_t + beta0 1.  Without it the intercept and the mean of U (a nearly intrinsic,
##      nearly unit-root field) are confounded and the chain does not mix (tests/test_star_mcmc.R).
##  (6) OPTIONAL (asis_scale, default OFF): interweaving for the innovation scale (non-centred
##      U~ = U / sqrt(sigma_q), as in Kastner & Fruhwirth-Schnatter 2014). Tried against the slow mixing of
##      sigma_e2 along the nugget-innovation ridge (ESS ~ 25 per 2000 draws) -- it did NOT help (ESS 12,
##      b001 ESS 234 -> 36), so it is off. The remaining remedy is to integrate U out (collapsed sampler).
##      Centred conditional (torus: Phi 1 = c_phi 1, Lambda 1 = c_lam 1):
##        prec = n c_lam [(1 - c_phi^2) + (T-1)(1 - c_phi)^2] / sigma_q + 1/tau2,
##        lin  = c_lam [(1 - c_phi^2) sum(W_1) + (1 - c_phi) sum_t sum(W_t - Phi W_{t-1})] / sigma_q.
## =============================================================================
suppressPackageStartupMessages(library(Matrix))

star_stencils <- function(m1, m2) {
  n <- m1 * m2; I <- rep(1:m1, each = m2); J <- rep(1:m2, times = m1)
  idx <- function(i, j) ((i - 1) %% m1) * m2 + ((j - 1) %% m2) + 1
  list(n = n, m1 = m1, m2 = m2, S = idx(I, J),
       hv1 = cbind(idx(I, J + 1), idx(I, J - 1)), hv2 = cbind(idx(I - 1, J), idx(I + 1, J)),
       dg = cbind(idx(I - 1, J + 1), idx(I - 1, J - 1), idx(I + 1, J + 1), idx(I + 1, J - 1)))
}
stencil_mat <- function(st, d0, a1, a2, a3) {
  n <- st$n
  sparseMatrix(i = rep(st$S, 9), j = c(st$S, st$hv1, st$hv2, st$dg),
               x = c(rep(d0, n), rep(a1, 2 * n), rep(a2, 2 * n), rep(a3, 4 * n)), dims = c(n, n))
}
PSI_STAR <- c("b100", "b010", "b110", "b001", "b011", "b101", "b111")
star_mats <- function(psi, st) {
  Lam <- forceSymmetric(stencil_mat(st, 1, psi[["b100"]], psi[["b010"]], psi[["b110"]]))
  Phi <- stencil_mat(st, psi[["b001"]], psi[["b101"]], psi[["b011"]], psi[["b111"]])
  IQ1 <- forceSymmetric(as((Diagonal(st$n) - Phi %*% Phi) %*% Lam, "CsparseMatrix"))
  list(Lam = as(Lam, "CsparseMatrix"), Phi = Phi, IQ1 = as(IQ1, "CsparseMatrix"))
}
## log|A| for a symmetric sparse matrix, NA if not positive definite
sp_logdet <- function(A) {
  r <- tryCatch(determinant(as(A, "dsCMatrix"), logarithm = TRUE), error = function(e) NULL,
                warning = function(w) NULL)
  if (is.null(r) || r$sign <= 0) NA_real_ else as.numeric(r$modulus)
}
## draw x ~ N(A^{-1} b, A^{-1}) from a (permuted) Matrix::Cholesky factor -- correction (2)
draw_gmrf <- function(ch, b) {
  if (isLDL(ch)) stop("draw_gmrf needs an LL' factor: use Cholesky(A, LDL = FALSE) (an LDL' factor drops D in system = \"Lt\")")
  mu <- as.numeric(solve(ch, b))
  z <- rnorm(length(b))
  mu + as.numeric(solve(ch, solve(ch, z, system = "Lt"), system = "Pt"))
}
## log f(U | psi, sigma_q) up to -nT/2 log(2 pi); U: T x n. Includes the log-determinants -- correction (1)
star_loglik_U <- function(U, M, sigma_q, ld = NULL) {
  TT <- nrow(U); n <- ncol(U)
  if (is.null(ld)) ld <- c(lam = sp_logdet(M$Lam), iq1 = sp_logdet(M$IQ1))
  if (any(!is.finite(ld))) return(-Inf)
  u1 <- U[1, ]
  D <- U[-1, , drop = FALSE] - as.matrix(U[-TT, , drop = FALSE] %*% t(M$Phi))
  quad <- sum(u1 * as.numeric(M$IQ1 %*% u1)) + sum(D * as.matrix(D %*% M$Lam))
  -0.5 * n * TT * log(sigma_q) + 0.5 * (TT - 1) * ld[["lam"]] + 0.5 * ld[["iq1"]] - quad / (2 * sigma_q)
}
## simulate from the model (for tests / simulation study)
star_sim <- function(psi, beta, sigma_e2, sigma_q, X, st, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  TT <- dim(X)[1]; n <- st$n; M <- star_mats(psi, st)
  chL <- Cholesky(as(M$Lam / sigma_q, "dsCMatrix"), LDL = FALSE, super = TRUE)
  chI <- Cholesky(as(M$IQ1 / sigma_q, "dsCMatrix"), LDL = FALSE, super = TRUE)
  U <- matrix(0, TT, n); U[1, ] <- draw_gmrf(chI, rep(0, n))
  for (t in 2:TT) U[t, ] <- as.numeric(M$Phi %*% U[t - 1, ]) + draw_gmrf(chL, rep(0, n))
  Y <- matrix(0, TT, n)
  for (t in 1:TT) Y[t, ] <- as.numeric(matrix(X[t, , ], ncol = dim(X)[3]) %*% beta) + U[t, ] + rnorm(n, 0, sqrt(sigma_e2))
  list(Y = Y, U = U)
}
## one chain.  Y: T x n;  X: T x n x p (array).  Priors: beta ~ N(0, tau2 I);
## variances: p(sigma2) propto sigma2^{-(a+1)} exp(-b / sigma2).  Default a = -1/2, b = 0, i.e. a UNIFORM
## prior on the standard deviation (Gelman 2006): weakly informative and the posterior stays proper
## (a Jeffreys prior, a = b = 0, makes it improper for the nugget).  The student's IG(2, 1) is strongly
## informative at the scale of these data (it penalises small variances through -1/sigma2) and biased
## sigma_e2 upward in the calibration study (scripts/star_calib.R; checked against the exact posterior).
## psi ~ N(0, prior_sd^2) restricted to {Lambda > 0, IQ1 > 0}.
star_mcmc <- function(Y, X, st, n_iter = 2000, n_burn = 1000, init = NULL, tau2 = 100,
                      a_e = -0.5, b_e = 0, a_q = -0.5, b_q = 0, prior_sd = 10, prop_sd0 = 0.02,
                      seed = NULL, verbose = 0, update = c("U", "beta", "se2", "sq", "psi"), asis = TRUE, asis_scale = FALSE) {
  if (!is.null(seed)) set.seed(seed)
  TT <- nrow(Y); n <- ncol(Y); p <- dim(X)[3]
  Xm <- matrix(aperm(X, c(2, 1, 3)), n * TT, p)                    # rows: (s fastest within t)
  XtX <- crossprod(Xm); yv <- as.vector(t(Y))
  psi <- if (is.null(init$psi)) setNames(c(-0.15, -0.15, 0, 0.4, 0.1, 0.1, 0), PSI_STAR) else init$psi
  beta <- if (is.null(init$beta)) rep(0, p) else init$beta
  se2 <- if (is.null(init$se2)) 1 else init$se2; sq <- if (is.null(init$sq)) 1 else init$sq
  U <- if (is.null(init$U)) matrix(0, TT, n) else init$U
  psd <- setNames(rep(prop_sd0, 7), PSI_STAR); acc <- setNames(numeric(7), PSI_STAR)
  out <- matrix(NA_real_, n_iter, 7 + p + 2, dimnames = list(NULL, c(PSI_STAR, paste0("beta", 1:p), "sigma_e2", "sigma_q")))
  M <- star_mats(psi, st); ld <- c(lam = sp_logdet(M$Lam), iq1 = sp_logdet(M$IQ1))
  stopifnot(all(is.finite(ld)))
  for (it in seq_len(n_iter)) {
    ## (a) U_t | rest, systematic scan t = 1..T
    if ("U" %in% update) {
    PLP <- crossprod(M$Phi, M$Lam %*% M$Phi) / sq; Iobs <- Diagonal(n, 1 / se2)
    chs <- list(first = Cholesky(as(forceSymmetric(M$IQ1 / sq + PLP + Iobs), "dsCMatrix"), LDL = FALSE, super = TRUE),
                mid = Cholesky(as(forceSymmetric(M$Lam / sq + PLP + Iobs), "dsCMatrix"), LDL = FALSE, super = TRUE),
                last = Cholesky(as(forceSymmetric(M$Lam / sq + Iobs), "dsCMatrix"), LDL = FALSE, super = TRUE))
    LamPhi <- M$Lam %*% M$Phi / sq; PhiLam <- crossprod(M$Phi, M$Lam) / sq
    for (t in 1:TT) {
      b <- (Y[t, ] - as.numeric(matrix(X[t, , ], ncol = dim(X)[3]) %*% beta)) / se2
      if (t > 1)  b <- b + as.numeric(LamPhi %*% U[t - 1, ])
      if (t < TT) b <- b + as.numeric(PhiLam %*% U[t + 1, ])
      U[t, ] <- draw_gmrf(if (t == 1) chs$first else if (t == TT) chs$last else chs$mid, b)
    }
    }
    ## (b) beta | rest (dense Cholesky, p small)
    Pb <- XtX / se2 + diag(p) / tau2; Rb <- chol(Pb)
    mb <- backsolve(Rb, backsolve(Rb, crossprod(Xm, yv - as.vector(t(U))) / se2, transpose = TRUE))
    if ("beta" %in% update) beta <- drop(mb + backsolve(Rb, rnorm(p)))
    ## (b') ASIS for the intercept (column 1 of X must be the constant 1)
    if (asis && "beta" %in% update) {
      cphi <- sum(M$Phi[1, ]); clam <- sum(M$Lam[1, ])
      W <- U + beta[1]
      Dw <- W[-1, , drop = FALSE] - as.matrix(W[-TT, , drop = FALSE] %*% t(M$Phi))
      prec0 <- n * clam * ((1 - cphi^2) + (TT - 1) * (1 - cphi)^2) / sq + 1 / tau2
      lin0 <- clam * ((1 - cphi^2) * sum(W[1, ]) + (1 - cphi) * sum(Dw)) / sq
      beta[1] <- rnorm(1, lin0 / prec0, sqrt(1 / prec0))
      U <- W - beta[1]
    }
    ## (c) sigma_e2, sigma_q | rest (conjugate inverse-gamma)
    res <- yv - as.vector(t(U)) - drop(Xm %*% beta)
    if ("se2" %in% update) se2 <- 1 / rgamma(1, a_e + n * TT / 2, b_e + sum(res^2) / 2)
    u1 <- U[1, ]; D <- U[-1, , drop = FALSE] - as.matrix(U[-TT, , drop = FALSE] %*% t(M$Phi))
    quad <- sum(u1 * as.numeric(M$IQ1 %*% u1)) + sum(D * as.matrix(D %*% M$Lam))
    if ("sq" %in% update) sq <- 1 / rgamma(1, a_q + n * TT / 2, b_q + quad / 2)
    ## (c') ASIS for the innovation scale: non-centred U~ = U / sqrt(sigma_q); then
    ##      Y - X beta = s U~ + e,  s = sqrt(sigma_q) >= 0, uniform prior on s (a_q = -1/2, b_q = 0)
    ##      => s | U~, Y ~ N(sum(r U~) / sum(U~^2), sigma_e2 / sum(U~^2)) truncated to s > 0.
    if (asis_scale && "sq" %in% update && a_q == -0.5 && b_q == 0) {
      Ut <- U / sqrt(sq); r0 <- matrix(yv - drop(Xm %*% beta), TT, n, byrow = TRUE)
      su2 <- sum(Ut^2); mu_s <- sum(r0 * Ut) / su2; sd_s <- sqrt(se2 / su2)
      lo <- pnorm(0, mu_s, sd_s); s_new <- qnorm(lo + runif(1) * (1 - lo), mu_s, sd_s)
      sq <- s_new^2; U <- s_new * Ut
    }
    ## (d) psi | U, sigma_q : component-wise random-walk Metropolis with the FULL target
    lp_cur <- star_loglik_U(U, M, sq, ld) + sum(dnorm(psi, 0, prior_sd, log = TRUE))
    if ("psi" %in% update) for (k in PSI_STAR) {
      prop <- psi; prop[[k]] <- prop[[k]] + rnorm(1, 0, psd[[k]])
      Mp <- star_mats(prop, st); ldp <- c(lam = sp_logdet(Mp$Lam), iq1 = sp_logdet(Mp$IQ1))
      lp_new <- if (all(is.finite(ldp))) star_loglik_U(U, Mp, sq, ldp) + sum(dnorm(prop, 0, prior_sd, log = TRUE)) else -Inf
      if (log(runif(1)) < lp_new - lp_cur) { psi <- prop; M <- Mp; ld <- ldp; lp_cur <- lp_new; acc[[k]] <- acc[[k]] + 1 }
    }
    ## proposal adaptation (burn-in only; target acceptance ~ 0.44 for 1-D updates)
    if (it <= n_burn && it %% 50 == 0) { ar <- acc / 50; psd <- psd * exp(ar - 0.44); acc[] <- 0 }
    if (it == n_burn) acc[] <- 0
    out[it, ] <- c(psi, beta, se2, sq)
    if (verbose && it %% verbose == 0) cat(sprintf("iter %d  sigma_q %.4f  sigma_e2 %.5f  b001 %.3f\n", it, sq, se2, psi[["b001"]]))
  }
  list(draws = out, burn = n_burn, U_mean = NULL, acc_rate = acc / max(1, n_iter - n_burn), prop_sd = psd, U_last = U)
}
## split R-hat (Gelman et al. 2013) and a simple ESS (initial positive sequence) per parameter
star_conv <- function(chains, burn) {
  ds <- lapply(chains, function(ch) ch$draws[-seq_len(burn), , drop = FALSE])
  par <- colnames(ds[[1]])
  t(sapply(par, function(k) {
    x <- sapply(ds, function(d) d[, k]); n <- nrow(x); h <- n %/% 2
    xs <- cbind(x[1:h, , drop = FALSE], x[(n - h + 1):n, , drop = FALSE])
    W <- mean(apply(xs, 2, var)); B <- h * var(colMeans(xs)); Rhat <- sqrt(((h - 1) / h * W + B / h) / W)
    ess <- sum(apply(x, 2, function(v) { a <- acf(v, lag.max = min(1000, length(v) - 1), plot = FALSE)$acf[-1]
      m <- which(a[-1] + a[-length(a)] < 0)[1]; if (is.na(m)) m <- length(a) - 1
      length(v) / (1 + 2 * sum(a[seq_len(m)])) }))
    c(mean = mean(x), sd = sd(as.vector(x)), q025 = unname(quantile(x, 0.025)), q975 = unname(quantile(x, 0.975)),
      Rhat = Rhat, ESS = ess)
  }))
}

## -----------------------------------------------------------------------------
## Exact marginal log-likelihood log p(Y | beta, sigma_e2, sigma_q, psi) on the TORUS (for validation):
## a real orthonormal Fourier basis diagonalises Lambda and Phi (eigenvalues from the stencils),
## so each mode is an AR(1) observed with noise -> scalar Kalman filter. R = Y - X beta (T x n).
## Used in tests/test_star_mcmc.R to check the sampler against the exact posterior.
## -----------------------------------------------------------------------------
star_fourier_basis <- function(m) {
  i <- 0:(m - 1); E <- matrix(0, m, m); d <- numeric(m)
  E[, 1] <- 1 / sqrt(m); d[1] <- 2; col <- 2
  for (k in seq_len(floor((m - 1) / 2))) {
    E[, col] <- sqrt(2 / m) * cos(2 * pi * k * i / m); d[col] <- 2 * cos(2 * pi * k / m); col <- col + 1
    E[, col] <- sqrt(2 / m) * sin(2 * pi * k * i / m); d[col] <- 2 * cos(2 * pi * k / m); col <- col + 1 }
  if (m %% 2 == 0) { E[, col] <- (-1)^i / sqrt(m); d[col] <- -2 }
  list(E = E, d = d)
}
star_exact_marg <- function(R, psi, sigma_e2, sigma_q, st) {
  B1 <- star_fourier_basis(st$m1); B2 <- star_fourier_basis(st$m2)
  D1 <- rep(B1$d, each = st$m2); D2 <- rep(B2$d, times = st$m1)
  lam <- 1 + psi[["b100"]] * D2 + psi[["b010"]] * D1 + psi[["b110"]] * D1 * D2
  phi <- psi[["b001"]] + psi[["b101"]] * D2 + psi[["b011"]] * D1 + psi[["b111"]] * D1 * D2
  if (min(lam) <= 0 || max(abs(phi)) >= 1) return(-Inf)
  Z <- R %*% kronecker(B1$E, B2$E); q <- sigma_q / lam
  a <- 0; P <- q / (1 - phi^2); ll <- 0
  for (t in seq_len(nrow(Z))) {
    F <- P + sigma_e2; v <- Z[t, ] - a; ll <- ll - 0.5 * sum(log(2 * pi * F) + v^2 / F)
    K <- P / F; a <- phi * (a + K * v); P <- phi^2 * P * (1 - K) + q }
  ll
}
