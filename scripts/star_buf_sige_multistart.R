## star_buf_sige_multistart.R -- (2026-12-13) sigma_e^2 check, multi-start (review round 2, N2): for fixed sigma_e^2 in
## {1e-5, 1e-4, 1e-3, 1e-2}, the innovation scale log_sq and the AR(1) stencil intercept a1..a4 are re-optimised
## (the constant mode a0, log_lam0 and the precision stencil eta stay at the sigma_e^2 = 0 MLE, to avoid the
## degenerate phi0 -> -1 region reached by the unconstrained BFGS in star_buf_sige.R).
## Usage: Rscript scripts/run_buf15.R scripts/star_buf_sige_multistart.R -> results_buf/sige_multistart.rds
src <- readLines("scripts/star_buf_sige.R"); i <- grep("^th0 <- ", src); eval(parse(text = src[1:i]))
ll0 <- ll_kf(th0); free <- c("log_sq", "a1", "a2", "a3", "a4")
res <- t(sapply(c(1e-5, 1e-4, 1e-3, 1e-2), function(s2) {
  f <- function(v) { th <- th0; th[free] <- v; -ll_kf(c(th, log(s2))) }
  o <- optim(th0[free], f, method = "BFGS", control = list(maxit = 200, reltol = 1e-12, ndeps = rep(1e-5, length(free))))
  c(sigma_e2 = s2, gain = -o$value - ll0, conv = o$convergence) }))
print(res); saveRDS(list(ll0 = ll0, res = res), "results_buf/sige_multistart.rds")
