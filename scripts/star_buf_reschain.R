## =============================================================================
## star_buf_reschain.R -- (2026-12-13) posterior of the STAR dependence parameters for the MAIN (forecasting) model:
## band-OLS mean with per-mode means (within estimator, star_fe_buf.R) held fixed, STAR on its spectral residuals.
## Likelihood: exact per-mode AR(1) likelihood of the residual series from five residual sums per mode (ll_z in
## star_fe_buf.R; cost O(N) per evaluation). Priors as in R/star_ss_mcmc.R (star_logprior_eta; log kappa1 ~ N(0, 2^2)).
## Sampler: blocked random-walk Metropolis, block 1 = stencil + log_sq + log_kap1, block 2 = (a0, log_lam0);
## proposal covariance adapted during the burn-in only (2.38^2/d scaling) and then fixed, as in the paper.
## NOTE: beta is fixed at its OLS value, so these intervals are conditional on the estimated mean (two-stage).
## Variant "int" (2026-12-13, review round 2 m6): the per-mode means of B1, B2 are NOT fixed at their time averages but
## integrated out with a flat prior, exactly as in eq:fe but for the scalar residual series (removes the O(1/T)
## downward bias of phi that fixed means induce).
## Usage: Rscript scripts/run_buf15.R scripts/star_buf_reschain.R [n_iter 20000] [n_burn 10000] [fixed|int]
##        -> results_buf/reschain.rds (fixed) or results_buf/reschain_int.rds (int)
## =============================================================================
args <- commandArgs(trailingOnly = TRUE); n_iter <- if (length(args)) as.integer(args[1]) else 20000L; n_burn <- if (length(args) >= 2) as.integer(args[2]) else 10000L
variant <- if (length(args) >= 3) args[3] else "fixed"
source(file.path("R", "star_mcmc.R")); source(file.path("R", "star_collapsed.R")); source(file.path("R", "star_suffstat.R")); source(file.path("R", "star_conv2.R"))
S <- readRDS("results_my/stats_buf15_cspl8_2019-2023.rds"); acc <- S$acc_s; n <- acc$n; TT <- acc$T
source(file.path("R", "buf_bands.R")); suf <- buf_suf()   # BUF_K=5 -> files *_K5
TR <- readRDS(sprintf("results_buf/fe_buf%s_train.rds", suf)); F <- readRDS(sprintf("results_buf/fe_buf%s.rds", suf))
m1 <- F$grid[["m1"]]; m2 <- F$grid[["m2"]]; L <- star_light_pr(m1, m2)
w <- (2 - L$D1) + (2 - L$D2); B1idx <- which(w > 0 & w < 0.05); bands <- unname(buf_bands(L))
nm <- c(ETA_NAMES_I, "log_sq", "log_kap1")
## residual sums per mode (identical to res_stats in star_fe_buf.R)
Cb <- TR$C; m <- if (variant == "int") 0 * TR$m else TR$m; G <- H <- f1 <- fT <- sS_all <- numeric(n)
for (k in seq_along(bands)) { idx <- bands[[k]]; cc <- Cb[[k]]; ij <- acc$ij; wq <- cc[ij[, 1]] * cc[ij[, 2]] * ifelse(ij[, 1] == ij[, 2], 1, 2)
  e1 <- drop(acc$first[idx, , drop = FALSE] %*% cc); eT <- drop(acc$last[idx, , drop = FALSE] %*% cc); sS <- drop(acc$S[idx, , drop = FALSE] %*% cc); mm <- m[idx]
  G[idx] <- drop(acc$G[idx, , drop = FALSE] %*% wq) - 2 * mm * sS + TT * mm^2
  H[idx] <- 0.5 * drop(acc$Hs[idx, , drop = FALSE] %*% wq) - mm * (2 * sS - e1 - eT) + (TT - 1) * mm^2
  f1[idx] <- e1 - mm; fT[idx] <- eT - mm; sS_all[idx] <- sS }
fe_mode <- rep(TRUE, n); fe_mode[L$j0] <- FALSE
rm(acc, S); invisible(gc())
modes_of <- function(th) { md <- star_modes(star_eta_to_psi(th[ETA_NAMES_I]), L); md$lam[B1idx] <- md$lam[B1idx] * exp(-th[["log_kap1"]]); md }
ll <- function(th) { if (abs(th[["log_kap1"]]) > 8) return(-Inf); md <- modes_of(th); if (!star_psi_ok(md)) return(-Inf)
  q <- exp(th[["log_sq"]]) / md$lam; ph <- md$phi; Q <- (1 + ph^2) * G - ph^2 * (f1^2 + fT^2) - 2 * ph * H
  v <- -0.5 * sum(TT * log(2 * pi) + log(q / (1 - ph^2)) + (TT - 1) * log(q) + Q / q)
  if (variant == "int") { A <- (1 - ph^2) + (TT - 1) * (1 - ph)^2; b <- (1 - ph) * (ph * (f1 + fT) + (1 - ph) * sS_all)
    v <- v + 0.5 * sum((b^2 / (A * q) + log(2 * pi * q / A))[fe_mode]) }
  if (is.finite(v)) v else -Inf }
lpost <- function(th) { l <- ll(th); if (!is.finite(l)) return(-Inf); l + star_logprior_eta(th[c(ETA_NAMES_I, "log_sq")]) + dnorm(th[["log_kap1"]], 0, 2, log = TRUE) }
th_ml <- F$theta$bandOLS[nm]; cat(sprintf("log-likelihood at the ML estimate: %.2f\n", ll(th_ml)))
blocks <- list(setdiff(nm, c("a0", "log_lam0")), c("a0", "log_lam0"))
run_chain <- function(k) { set.seed(9100 + k); th <- th_ml + c(rnorm(6, 0, 0.05), rnorm(1, 0, 0.2), 0, rnorm(2, 0, 0.05)) * (k > 1); names(th) <- nm
  lp <- lpost(th); Sig <- lapply(blocks, function(b) diag(1e-6, length(b))); sc <- sapply(blocks, function(b) 2.38^2 / length(b))
  out <- matrix(NA_real_, n_iter, 12, dimnames = list(NULL, c("b100", "b010", "b110", "b001", "b011", "b101", "b111", "phi0", "sigma_q", "kappa1", "lam0", "lp")))
  hist <- matrix(NA_real_, n_iter, length(nm), dimnames = list(NULL, nm)); acc_n <- c(0, 0)
  for (it in seq_len(n_iter)) {
    for (bi in seq_along(blocks)) { b <- blocks[[bi]]; prop <- th; prop[b] <- th[b] + drop(rnorm(length(b)) %*% chol(sc[bi] * Sig[[bi]]))
      lq <- lpost(prop); if (log(runif(1)) < lq - lp) { th <- prop; lp <- lq; if (it > n_burn) acc_n[bi] <- acc_n[bi] + 1 } }
    hist[it, ] <- th
    if (it <= n_burn && it >= 200 && it %% 50 == 0) for (bi in seq_along(blocks)) { b <- blocks[[bi]]
      Sig[[bi]] <- cov(hist[ceiling(it / 2):it, b, drop = FALSE]) + diag(1e-10, length(b)) }
    psi <- star_eta_to_psi(th[ETA_NAMES_I])
    out[it, ] <- c(psi[c("b100", "b010", "b110", "b001", "b011", "b101", "b111")], tanh(th[["a0"]]), exp(th[["log_sq"]]), exp(th[["log_kap1"]]), exp(th[["log_lam0"]]), lp) }
  list(draws = out[(n_burn + 1):n_iter, ], theta = hist[(n_burn + 1):n_iter, ], acc_rate = acc_n / (n_iter - n_burn), burn = 0) }
t0 <- proc.time()[["elapsed"]]
chs <- parallel::mclapply(1:4, run_chain, mc.cores = 2); bad <- sapply(chs, inherits, "try-error"); if (any(bad)) stop(chs[[which(bad)[1]]])
cat(sprintf("4 chains in %.1f min\n", (proc.time()[["elapsed"]] - t0) / 60))
cols <- c("b100", "b010", "b110", "b001", "b011", "b101", "b111", "phi0", "sigma_q", "kappa1")
ps <- conv_table(chs, "draws", cols); th <- conv_table(chs, "theta")
cat(sprintf("acceptance: %s | max R-hat %.4f | min ESS %.0f\n", paste(sapply(chs, function(c) paste(round(c$acc_rate, 2), collapse = "/")), collapse = "  "),
            max(c(ps[, "rhat"], th[, "rhat"])), min(c(ps[, "ess"], th[, "ess"]))))
print(signif(ps[, c("median", "q025", "q975", "ess", "rhat")], 4))
of <- sprintf(if (variant == "int") "results_buf/reschain_int%s.rds" else "results_buf/reschain%s.rds", suf)
saveRDS(list(chains = chs, psi = ps, theta = th, theta_ml = th_ml, variant = variant), of); cat("wrote", of, "\n")
