## tests/test_suffstat.R -- the sufficient-statistics likelihood (R/star_suffstat.R) must reproduce the C++
## Kalman kernel (sigma_e^2 = 0) exactly, and the separable DCT must equal the Kronecker basis of star_prep.
source(file.path("R", "star_mcmc.R")); source(file.path("R", "star_collapsed.R")); source(file.path("R", "star_suffstat.R"))
stopifnot(star_use_cpp()); kern <- .star_kernel_env$star_kalman_ss
set.seed(1); m1 <- 6; m2 <- 5; n <- m1 * m2; TT <- 40; p <- 4
Y <- matrix(rnorm(TT * n), TT, n); X <- array(rnorm(TT * n * p), c(TT, n, p)); X[, , 1] <- 1
pr <- star_prep(Y, X, list(m1 = m1, m2 = m2, n = n), boundary = "neumann"); L <- star_light_pr(m1, m2)
## 1. separable transform == Y %*% Ek, and the inverse
Zs <- t(sapply(1:TT, function(t) spec_transform(matrix(Y[t, ], n, 1), L$B1, L$B2)))
e1 <- max(abs(Zs - pr$Zy)); e1b <- max(abs(inv_transform(matrix(pr$Zy[3, ], n, 1), L$B1, L$B2) - Y[3, ]))
stopifnot(identical(L$j0, pr$j0), max(abs(L$D1 - pr$D1)) < 1e-14)
## 2. sufficient statistics vs kernel, for random admissible lam, phi
acc <- ss_new(n, p + 1); for (t in 1:TT) acc <- ss_add(acc, cbind(pr$Zy[t, ], matrix(pr$Zx[t, , ], n, p)))
lam <- runif(n, 0.2, 3); phi <- runif(n, -0.9, 0.95); sq <- 0.37
a <- kern(pr$Zy, pr$Zxc, lam, phi, 0, sq, p); b <- ss_kernel(acc, 1:n, 1:p, lam, phi, sq)
e2 <- max(abs(c(a$slf - b$slf, a$yy - b$yy, a$Xy - b$Xy, a$XX - b$XX))) / max(abs(unlist(a)))
## 3. subset of modes and columns (bands), and the residual combination
idx <- c(2, 5, 9, 17); cols <- c(2, 4)
a3 <- kern(pr$Zy[, idx, drop = FALSE], as.vector(pr$Zxc[cols, , idx, drop = FALSE]), lam[idx], phi[idx], 0, sq, length(cols))
b3 <- ss_kernel(acc, idx, cols, lam[idx], phi[idx], sq)
e3 <- max(abs(c(a3$slf - b3$slf, a3$yy - b3$yy, a3$Xy - b3$Xy, a3$XX - b3$XX)))
beta <- rnorm(p); Zr <- pr$Zy - Reduce(`+`, lapply(1:p, function(k) pr$Zx[, , k] * beta[k]))
a4 <- kern(Zr, array(0, c(1, TT, n)), lam, phi, 0, sq, 1); b4 <- ss_kernel_comb(acc, 1:n, c(1, -beta), lam, phi, sq)
e4 <- max(abs(c(a4$slf - b4$slf, a4$yy - b4$yy)))
cat(sprintf("DCT max err %.2e (inverse %.2e) | full kernel rel err %.2e | band subset err %.2e | residual comb err %.2e\n", e1, e1b, e2, e3, e4))
stopifnot(e1 < 1e-10, e1b < 1e-10, e2 < 1e-10, e3 < 1e-9, e4 < 1e-9)
cat("OK\n")
## 4. binned seasonal variance: g = 1 reproduces the kernel; general g matches a direct time-varying filter
bins <- rep(1:4, length.out = TT)[sample(TT)]; e <- ssb_new(n, p + 1, 4L)
for (t in 1:TT) ssb_add(e, cbind(pr$Zy[t, ], matrix(pr$Zx[t, , ], n, p)), bins[t])
r1 <- ssb_quadsum(e, 1:n, lam, phi, sq, rep(1, 4)); e5 <- max(abs(c(r1$slf - a$slf, r1$S[1, 1] - a$yy, r1$S[-1, 1] - a$Xy, r1$S[-1, -1] - a$XX)))
g <- c(0.5, 1.3, 2, 0.8); rg <- ssb_quadsum(e, 1:n, lam, phi, sq, g)
q <- sq / lam; slf <- 0; yy <- 0
for (jj in 1:n) { z <- pr$Zy[, jj]; v1 <- g[bins[1]] * q[jj] / (1 - phi[jj]^2); slf <- slf + log(v1); yy <- yy + z[1]^2 / v1
  for (t in 2:TT) { v <- g[bins[t]] * q[jj]; slf <- slf + log(v); yy <- yy + (z[t] - phi[jj] * z[t - 1])^2 / v } }
e6 <- max(abs(c(rg$slf - slf, rg$S[1, 1] - yy)))
cat(sprintf("binned, g = 1 vs kernel %.2e | binned, general g vs direct filter %.2e\n", e5, e6)); stopifnot(e5 < 1e-9, e6 < 1e-9)
cat("OK (binned)\n")
## 5. grouped (band) version equals the per-group version
gr <- list(c(1, 3, 7), setdiff(1:n, c(1, 3, 7))); RG <- ssb_quadsum_groups(e, gr, lam, phi, sq, g)
e7 <- max(sapply(1:2, function(k) { r <- ssb_quadsum(e, gr[[k]], lam[gr[[k]]], phi[gr[[k]]], sq, g); max(abs(c(r$slf - RG[[k]]$slf, r$S - RG[[k]]$S))) }))
cat(sprintf("grouped vs per-group %.2e\n", e7)); stopifnot(e7 < 1e-9); cat("OK (grouped)\n")
