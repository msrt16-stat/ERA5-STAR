## test_spde_kalman.R -- (2026-12-19; reconstructed 2026-12-23) the Kalman filter of R/spde_kalman.R against
## brute-force Gaussian conditioning: on a small 1-D "mesh" (path graph, nv = 25) with 18 observation locations and
## T = 12 days, the one-step predictive mean and variance of r_t given r_1..r_{t-1} from the filter must equal those
## obtained from the joint covariance of (r_1, ..., r_T). Also checks spde_Qs against the closed form.
suppressPackageStartupMessages(library(Matrix)); source(file.path("R", "spde_kalman.R"))
set.seed(1); nv <- 25; no <- 18; TT <- 12
C0 <- Diagonal(nv, runif(nv, 0.8, 1.2)); Gm <- Matrix(0, nv, nv); for (i in 1:(nv - 1)) { Gm[i, i + 1] <- Gm[i + 1, i] <- -1 }
G1 <- Gm; diag(G1) <- -rowSums(Gm); G2 <- t(G1) %*% solve(C0) %*% G1
As <- Matrix(0, no, nv); for (k in 1:no) { p <- runif(1, 1, nv - 1e-9); i <- floor(p); As[k, i] <- 1 - (p - i); As[k, i + 1] <- p - i }
theta <- c(log_prec_obs = log(4), log_range = log(6), log_sigma = log(1.3), rho_intern = 1.2); M <- list(As = As, C0 = C0, G1 = G1, G2 = G2)
p <- spde_par(theta); Sig <- solve(as.matrix(spde_Qs(theta, C0, G1, G2))); A <- as.matrix(As)
kap <- sqrt(8) / 6; tau <- 1 / (2 * sqrt(pi) * kap * 1.3)
stopifnot(max(abs(as.matrix(spde_Qs(theta, C0, G1, G2)) - as.matrix(tau^2 * (kap^4 * C0 + 2 * kap^2 * G1 + G2)))) < 1e-12)
## joint covariance of y = (r_1', ..., r_T')'
V <- matrix(0, TT * no, TT * no)
for (s in 1:TT) for (t in 1:TT) { V[(s - 1) * no + 1:no, (t - 1) * no + 1:no] <- p[["rho"]]^abs(s - t) * A %*% Sig %*% t(A) }
V <- V + diag(p[["s2e"]], TT * no); y <- matrix(drop(t(chol(V)) %*% rnorm(TT * no)), TT, no, byrow = TRUE)
KF <- spde_filter(y, theta, M, tol = 0)                           # tol = 0: exact recursion on every day
err_m <- err_v <- 0
for (t in 1:TT) { it <- (t - 1) * no + 1:no
  if (t == 1) { m <- numeric(no); v <- diag(V[it, it]) } else { ip <- 1:((t - 1) * no); W <- V[it, ip] %*% solve(V[ip, ip])
    m <- drop(W %*% as.vector(t(y[1:(t - 1), , drop = FALSE]))); v <- diag(V[it, it] - W %*% V[ip, it]) }
  err_m <- max(err_m, abs(KF$mean[t, ] - m)); err_v <- max(err_v, abs(KF$var[t, ] - v)) }
cat(sprintf("Kalman filter vs joint conditioning: max |mean diff| %.1e, max |var diff| %.1e\n", err_m, err_v))
stopifnot(err_m < 1e-10, err_v < 1e-10); cat("test_spde_kalman: OK\n")
