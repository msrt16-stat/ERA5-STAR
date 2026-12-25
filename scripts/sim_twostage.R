## =============================================================================
## sim_twostage.R -- (2026-12-13) simulation study for the MAIN (two-stage) pipeline of Paper1_v2 (review round 2, N4/m6):
## data are simulated from the STAR model with band-wise coefficients and per-mode means; then
##   stage 1: band-wise within-OLS (per-mode demeaning in B1, B2) with Driscoll-Kraay SE (Bartlett, L = 30);
##   stage 2: STAR on the stage-1 residuals, posterior by blocked RW-Metropolis with the per-mode means either
##            integrated out (flat prior; as in the paper) or fixed at their time averages (for comparison).
## Reported: bias, RMSE and 95% coverage for the dependence parameters (both variants) and the coefficients (DK).
## Everything is simulated directly in the spectral (DCT) domain, which is exact because E is orthogonal.
## Grid 32 x 24 (N = 768), T = 1826, R replications. True values: the main-model ML estimate (results_buf/fe_buf.rds).
## Usage: Rscript scripts/sim_twostage.R [R 100] [cores 2] -> results_sim/sim_twostage.rds
## =============================================================================
args <- commandArgs(trailingOnly = TRUE); R <- if (length(args)) as.integer(args[1]) else 100L; cores <- if (length(args) >= 2) as.integer(args[2]) else 2L
source(file.path("R", "star_mcmc.R")); source(file.path("R", "star_collapsed.R")); source(file.path("R", "star_suffstat.R"))
m1 <- 32; m2 <- 24; n <- m1 * m2; TT <- 1826; L <- star_light_pr(m1, m2)
w <- (2 - L$D1) + (2 - L$D2); B1idx <- which(w > 0 & w < 0.05); bands <- list(B0 = L$j0, B1 = B1idx, B2 = which(w >= 0.05))
nm <- c(ETA_NAMES_I, "log_sq", "log_kap1"); th_true <- readRDS("results_buf/fe_buf.rds")$theta$bandOLS[nm]
modes_of <- function(th) { md <- star_modes(star_eta_to_psi(th[ETA_NAMES_I]), L); md$lam[B1idx] <- md$lam[B1idx] * exp(-th[["log_kap1"]]); md }
psi_of <- function(th) { p <- star_eta_to_psi(th[ETA_NAMES_I])
  c(p[c("b100", "b010", "b110", "b001", "b011", "b101", "b111")], phi0 = tanh(th[["a0"]]), sigma_q = exp(th[["log_sq"]]), kappa1 = exp(th[["log_kap1"]])) }
truth_psi <- psi_of(th_true); md0 <- modes_of(th_true); q0 <- exp(th_true[["log_sq"]]) / md0$lam
pcov <- 3; beta_true <- list(B0 = c(10, 1.0, -0.5, 0.3), B1 = c(0.8, -0.4, 0.2), B2 = c(0.3, -1.0, 0.1))   # B0 includes the intercept
cat(sprintf("modes per band: %s\n", paste(sapply(bands, length), collapse = "/")))
## covariates: per mode an AR(1) in time (rho 0.9) with variance decaying in w (smooth fields) + a strong level mode
sim_x <- function() { sx <- 1 / (1 + 20 * w); sx[L$j0] <- 5; X <- array(0, c(TT, n, pcov))
  for (k in seq_len(pcov)) { e <- matrix(rnorm(TT * n), TT, n) * rep(sqrt(sx * (1 - 0.81)), each = TT); x <- e
    x[1, ] <- e[1, ] / sqrt(1 - 0.81); for (t in 2:TT) x[t, ] <- 0.9 * x[t - 1, ] + e[t, ]
    X[, , k] <- x + rep(rnorm(n, 0, sqrt(sx)), each = TT) }                     # plus a time-constant per-mode level
  X }
one_rep <- function(r) { set.seed(5000 + r)
  X <- sim_x(); u <- matrix(0, TT, n); z <- matrix(rnorm(TT * n), TT, n) * rep(sqrt(q0), each = TT)
  u[1, ] <- z[1, ] / sqrt(1 - md0$phi^2); for (t in 2:TT) u[t, ] <- md0$phi * u[t - 1, ] + z[t, ]
  mj <- rnorm(n, 0, 0.5); mj[L$j0] <- 0
  y <- u + rep(mj, each = TT)
  for (b in names(bands)) { idx <- bands[[b]]; bt <- beta_true[[b]]; xb <- if (b == "B0") bt[-1] else bt
    for (k in seq_len(pcov)) y[, idx] <- y[, idx] + xb[k] * X[, idx, k]; if (b == "B0") y[, idx] <- y[, idx] + bt[1] * sqrt(n) }
  ## stage 1: within-OLS per band + DK
  bout <- list()
  for (b in names(bands)) { idx <- bands[[b]]; Xb <- lapply(seq_len(pcov), function(k) matrix(X[, idx, k], TT)); yb <- y[, idx, drop = FALSE]
    if (b == "B0") Xb <- c(list(matrix(sqrt(n), TT, length(idx))), Xb)
    if (b != "B0") { dm <- function(M) M - rep(colMeans(M), each = TT); yb <- dm(yb); Xb <- lapply(Xb, dm) }
    Xm <- sapply(Xb, as.vector); bh <- drop(solve(crossprod(Xm), crossprod(Xm, as.vector(yb)))); e <- as.vector(yb) - drop(Xm %*% bh)
    sc <- sapply(seq_along(Xb), function(k) rowSums(Xb[[k]] * matrix(e, TT))); sc <- scale(sc, scale = FALSE); V <- crossprod(sc)
    for (l in 1:30) { G <- crossprod(sc[-(1:l), , drop = FALSE], sc[1:(TT - l), , drop = FALSE]); V <- V + (1 - l / 31) * (G + t(G)) }
    Bi <- solve(crossprod(Xm)); bout[[b]] <- cbind(est = bh, se = sqrt(diag(Bi %*% V %*% Bi)), true = beta_true[[b]]) }
  ## stage-1 residuals in levels (mode means NOT removed): r = y - x'beta_hat (+ intercept for B0)
  r <- y; for (b in names(bands)) { idx <- bands[[b]]; bh <- bout[[b]][, "est"]; xb <- if (b == "B0") bh[-1] else bh
    for (k in seq_len(pcov)) r[, idx] <- r[, idx] - xb[k] * X[, idx, k]; if (b == "B0") r[, idx] <- r[, idx] - bh[1] * sqrt(n) }
  G0 <- colSums(r^2); H0 <- colSums(r[-1, ] * r[-TT, ]); f1 <- r[1, ]; fT <- r[TT, ]; sS <- colSums(r); fe <- rep(TRUE, n); fe[L$j0] <- FALSE
  mbar <- ifelse(fe, sS / TT, 0)
  ll <- function(th, variant) { if (abs(th[["log_kap1"]]) > 8) return(-Inf); md <- modes_of(th); if (!star_psi_ok(md)) return(-Inf)
    q <- exp(th[["log_sq"]]) / md$lam; ph <- md$phi
    if (variant == "fixed") { G <- G0 - 2 * mbar * sS + TT * mbar^2; H <- H0 - mbar * (2 * sS - f1 - fT) + (TT - 1) * mbar^2; a <- f1 - mbar; z <- fT - mbar }
    else { G <- G0; H <- H0; a <- f1; z <- fT }
    Q <- (1 + ph^2) * G - ph^2 * (a^2 + z^2) - 2 * ph * H
    v <- -0.5 * sum(TT * log(2 * pi) + log(q / (1 - ph^2)) + (TT - 1) * log(q) + Q / q)
    if (variant == "int") { A <- (1 - ph^2) + (TT - 1) * (1 - ph)^2; bb <- (1 - ph) * (ph * (f1 + fT) + (1 - ph) * sS); v <- v + 0.5 * sum((bb^2 / (A * q) + log(2 * pi * q / A))[fe]) }
    v }
  lpost <- function(th, variant) { l <- ll(th, variant); if (!is.finite(l)) return(-Inf); l + star_logprior_eta(th[c(ETA_NAMES_I, "log_sq")]) + dnorm(th[["log_kap1"]], 0, 2, log = TRUE) }
  blocks <- list(setdiff(nm, c("a0", "log_lam0")), c("a0", "log_lam0")); n_iter <- 8000; n_burn <- 4000
  run <- function(variant) { th <- th_true; lp <- lpost(th, variant); Sig <- lapply(blocks, function(b) diag(1e-6, length(b))); hist <- matrix(NA, n_iter, length(nm), dimnames = list(NULL, nm))
    for (it in seq_len(n_iter)) { for (bi in seq_along(blocks)) { b <- blocks[[bi]]; pr <- th; pr[b] <- th[b] + drop(rnorm(length(b)) %*% chol(2.38^2 / length(b) * Sig[[bi]]))
        lq <- lpost(pr, variant); if (log(runif(1)) < lq - lp) { th <- pr; lp <- lq } }
      hist[it, ] <- th; if (it <= n_burn && it >= 200 && it %% 50 == 0) for (bi in seq_along(blocks)) Sig[[bi]] <- cov(hist[ceiling(it / 2):it, blocks[[bi]], drop = FALSE]) + diag(1e-10, length(blocks[[bi]])) }
    P <- t(apply(hist[(n_burn + 1):n_iter, ], 1, psi_of)); cbind(median = apply(P, 2, median), q025 = apply(P, 2, quantile, 0.025), q975 = apply(P, 2, quantile, 0.975)) }
  list(int = run("int"), fixed = run("fixed"), beta = bout) }
dir.create("results_sim", showWarnings = FALSE); t0 <- proc.time()[["elapsed"]]
out <- parallel::mclapply(seq_len(R), function(r) tryCatch(one_rep(r), error = function(e) conditionMessage(e)), mc.cores = cores)
ok <- sapply(out, is.list); cat(sprintf("%d of %d replications ok, %.1f min\n", sum(ok), R, (proc.time()[["elapsed"]] - t0) / 60)); out <- out[ok]
summ <- function(v) { M <- sapply(out, function(o) o[[v]][, "median"]); lo <- sapply(out, function(o) o[[v]][, "q025"]); hi <- sapply(out, function(o) o[[v]][, "q975"])
  data.frame(par = names(truth_psi), true = truth_psi, bias = rowMeans(M - truth_psi), rmse = sqrt(rowMeans((M - truth_psi)^2)), cover95 = rowMeans(lo <= truth_psi & truth_psi <= hi)) }
S_int <- summ("int"); S_fix <- summ("fixed")
BE <- do.call(rbind, lapply(names(bands), function(b) { E <- sapply(out, function(o) o$beta[[b]][, "est"]); SEm <- sapply(out, function(o) o$beta[[b]][, "se"]); tr <- beta_true[[b]]
  data.frame(band = b, k = seq_along(tr), true = tr, bias = rowMeans(E - tr), rmse = sqrt(rowMeans((E - tr)^2)), cover95 = rowMeans(abs(E - tr) <= 1.96 * SEm), sd_est = apply(E, 1, sd), mean_se = rowMeans(SEm)) }))
cat("\nSTAR parameters, means integrated:\n"); print(S_int, digits = 3); cat("\nSTAR parameters, means fixed at time averages:\n"); print(S_fix, digits = 3)
cat("\ncoefficients (within-OLS, DK L=30):\n"); print(BE, digits = 3)
saveRDS(list(int = S_int, fixed = S_fix, beta = BE, R = length(out), grid = c(m1, m2), T = TT, truth = truth_psi), "results_sim/sim_twostage.rds")
