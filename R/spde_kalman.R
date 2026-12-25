## spde_kalman.R -- (2026-12-19; reconstructed 2026-12-23) exact Kalman filter of the separable AR(1) x Matern model
## in the space of mesh vertices (PREREG_SPDE_2026-12-18.md Section 4, deviation D4):
##   xi_t = rho xi_{t-1} + sqrt(1 - rho^2) omega_t,  omega_t ~ N(0, Qs^-1) (stationary Matern, alpha = 2, PC param.),
##   r_t = As xi_t + eps_t,  eps_t ~ N(0, s2e I).
## INLA's internal parametrisation: theta = (log_prec_obs, log_range, log_sigma, rho_intern), rho = 2/(1+exp(-rho_intern)) - 1.
## Qs = tau^2 (kappa^4 C0 + 2 kappa^2 G1 + G2), kappa = sqrt(8 nu)/range (nu = 1), tau = 1/(2 sqrt(pi) kappa sigma)
## (as inla.spde2.precision for inla.spde2.pcmatern(alpha = 2) in 2D; checked against the exported Qs).
## The model is time-invariant, so the filter covariance converges; the recursion is iterated exactly and, once the
## predictive covariance has converged (max relative change < 1e-12), the converged matrices are used (to machine
## precision the same as continuing the recursion).
spde_par <- function(theta) c(s2e = exp(-theta[["log_prec_obs"]]), rho = 2 / (1 + exp(-theta[["rho_intern"]])) - 1,
                              range = exp(theta[["log_range"]]), sigma = exp(theta[["log_sigma"]]))
spde_Qs <- function(theta, C0, G1, G2) { kap <- sqrt(8) / exp(theta[["log_range"]]); tau <- 1 / (2 * sqrt(pi) * kap * exp(theta[["log_sigma"]]))
  tau^2 * (kap^4 * C0 + 2 * kap^2 * G1 + G2) }
## y: days x nobs (already centred); returns one-step predictive means (days x nobs) and the predictive covariance
## per day is constant after convergence: list(mean, var (days x nobs marginal variances), Sig_conv, t_conv)
spde_filter <- function(y, theta, M, keep = NULL, tol = 1e-12) {
  p <- spde_par(theta); rho <- p[["rho"]]; s2e <- p[["s2e"]]; As <- as.matrix(M$As); nv <- ncol(As)
  Qs <- as.matrix(spde_Qs(theta, M$C0, M$G1, M$G2)); Sig_s <- chol2inv(chol(Qs))
  nd <- nrow(y); no <- ncol(y); mu <- numeric(nv); P <- Sig_s                       # stationary start (prediction for day 1)
  mean_out <- matrix(NA_real_, nd, no); var_out <- matrix(NA_real_, nd, no); conv <- FALSE; t_conv <- NA; K <- NULL; Ppred <- NULL
  for (t in seq_len(nd)) {
    if (!conv) { S <- As %*% P %*% t(As); diag(S) <- diag(S) + s2e; Rs <- chol(S)
      Kt <- t(backsolve(Rs, backsolve(Rs, As %*% P, transpose = TRUE)))             # P As' S^-1  (nv x no)
      Pf <- P - Kt %*% (As %*% P); Pf <- (Pf + t(Pf)) / 2
      Pn <- rho^2 * Pf + (1 - rho^2) * Sig_s
      if (!is.null(Ppred) && max(abs(P - Ppred)) / max(abs(P)) < tol) { conv <- TRUE; t_conv <- t }
      Ppred <- P; Sv <- diag(S); Sfull <- S; K <- Kt }
    m <- drop(As %*% mu); mean_out[t, ] <- m; var_out[t, ] <- Sv
    mu <- rho * (mu + drop(K %*% (y[t, ] - m)))
    if (!conv) P <- Pn }
  list(mean = mean_out, var = var_out, S_conv = Sfull, t_conv = t_conv, par = p) }
