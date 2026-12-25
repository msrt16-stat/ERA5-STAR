## =============================================================================
## star_buf_sige.R -- (2026-12-12) is sigma_e^2 = 0 supported? Buffered domain, band-OLS + per-mode means fixed.
## With sigma_e^2 > 0 each spectral series is AR(1) + white noise; the exact likelihood is computed with a scalar
## Kalman filter per mode, vectorised over modes (cost O(NT) per evaluation). ML of (STAR parameters, log sigma_e^2)
## is compared with the sigma_e^2 = 0 fit on the same residuals; LR reference 0.5 chi2_0 + 0.5 chi2_1 (boundary).
## Usage: Rscript scripts/run_buf15.R scripts/star_buf_sige.R   -> results_buf/sige_buf.rds
## =============================================================================
source(file.path("R", "star_mcmc.R")); source(file.path("R", "star_collapsed.R")); source(file.path("R", "star_suffstat.R"))
F <- readRDS("results_buf/fe_buf.rds"); TR <- readRDS("results_buf/fe_buf_train.rds"); Z <- TR$RS_bandOLS
m1 <- F$grid[["m1"]]; m2 <- F$grid[["m2"]]; L <- star_light_pr(m1, m2); TT <- nrow(Z); n <- ncol(Z)
w <- (2 - L$D1) + (2 - L$D2); B1idx <- which(w > 0 & w < 0.05); nm <- c(ETA_NAMES_I, "log_sq", "log_kap1")
modes_of <- function(th) { md <- star_modes(star_eta_to_psi(th[ETA_NAMES_I]), L); md$lam[B1idx] <- md$lam[B1idx] * exp(-th[["log_kap1"]]); md }
ll_kf <- function(par) { th <- setNames(par[seq_along(nm)], nm); se2 <- if (length(par) > length(nm)) exp(par[[length(par)]]) else 0
  if (abs(th[["log_kap1"]]) > 8) return(-1e12); md <- modes_of(th); if (!star_psi_ok(md)) return(-1e12)
  q <- exp(th[["log_sq"]]) / md$lam; ph <- md$phi
  a <- numeric(n); P <- q / (1 - ph^2); ll <- 0
  for (t in seq_len(TT)) { Fv <- P + se2; v <- Z[t, ] - a; ll <- ll - 0.5 * sum(log(2 * pi * Fv) + v^2 / Fv)
    K <- P / Fv; au <- a + K * v; Pu <- P * (1 - K); a <- ph * au; P <- ph^2 * Pu + q }
  if (is.finite(ll)) ll else -1e12 }
th0 <- F$theta$bandOLS[nm]
t0 <- proc.time()[["elapsed"]]; ll0 <- ll_kf(th0)
cat(sprintf("sigma_e^2 = 0 at the band-OLS STAR ML estimate: loglik %.2f (%.1f s per evaluation)\n", ll0, proc.time()[["elapsed"]] - t0))
best <- NULL
for (s0 in c(-6)) { o <- optim(c(th0, s0), function(p) -ll_kf(p), method = "BFGS", control = list(maxit = 500, reltol = 1e-12, ndeps = rep(1e-5, length(nm) + 1)))
  cat(sprintf("start log se2 = %d: loglik %.2f, sigma_e^2 = %.3g, conv %d\n", s0, -o$value, exp(o$par[length(o$par)]), o$convergence))
  if (is.null(best) || -o$value > -best$value) best <- o }
LR <- 2 * (-best$value - ll0); p <- 0.5 * pchisq(LR, 1, lower.tail = FALSE)
cat(sprintf("ML sigma_e^2 = %.4g (residual variance scale: mean innovation var %.4g); LR = %.2f, p (0.5 chi2_0 + 0.5 chi2_1) = %.3g\n",
            exp(best$par[length(best$par)]), mean(exp(th0[["log_sq"]]) / modes_of(th0)$lam), LR, p))
print(round(star_eta_to_psi(setNames(best$par[seq_along(nm)], nm)[ETA_NAMES_I]), 5))
saveRDS(list(ll0 = ll0, fit = best, sigma_e2 = exp(best$par[length(best$par)]), LR = LR, p = p), "results_buf/sige_buf.rds")
