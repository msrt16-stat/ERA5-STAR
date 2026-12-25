## =============================================================================
## star_buf_multistart.R -- (2026-12-20; reconstructed 2026-12-23) multimodality checks for the MAIN model
## (second stage, mode means integrated out; Section 5.4 "Multimodality and dispersed starts"):
##  (1) ML of the residual likelihood from 20 dispersed starting points: corner parameters drawn from their priors
##      (m1, m2 ~ N(0, 2^2); a1..a4, a0 ~ N(0, 1.5^2)), log lambda0 and log sigma_q^2 shifted from the ML estimate by
##      U(-5, 5) and U(-3, 3), log kappa1 ~ N(0, 2^2). Each run: BFGS + (a0, log lambda0) polish + BFGS restarts until
##      no gain + Newton steps with numerical derivatives (R/buf_reslik.R::reslik_ml). A run that stops where a corner of Phi or phi0 is +-1 to machine precision
##      (1 - |tanh(a)| < 1e-8, where the numerical gradient in a vanishes) is "saturated"; it is restarted from the
##      same point with the saturated components set to +-1 on the unconstrained scale (repeated while saturated
##      components remain, at most 5 rounds).
##  (2) four chains of n_iter iterations (sampler of star_buf_reschain.R) started 100 posterior SDs from the mode in
##      every unconstrained parameter, with random signs; initial proposal covariance = posterior covariance of
##      reschain_int{suf}.rds (the default 1e-6 I does not move from such starts), adapted during the burn-in.
## Output: results_buf/multistart{suf}.rds
## Usage: BUF_K=5 Rscript scripts/run_buf15.R scripts/star_buf_multistart.R [n_iter 100000] [n_burn 50000]
## =============================================================================
args <- commandArgs(trailingOnly = TRUE); n_iter <- if (length(args)) as.integer(args[1]) else 100000L; n_burn <- if (length(args) >= 2) as.integer(args[2]) else 50000L
source(file.path("R", "star_mcmc.R")); source(file.path("R", "star_collapsed.R")); source(file.path("R", "star_suffstat.R"))
source(file.path("R", "star_conv2.R")); source(file.path("R", "buf_bands.R")); source(file.path("R", "buf_reslik.R")); suf <- buf_suf()
S <- readRDS("results_my/stats_buf15_cspl8_2019-2023.rds"); acc <- S$acc_s
TR <- readRDS(sprintf("results_buf/fe_buf%s_train.rds", suf)); F <- readRDS(sprintf("results_buf/fe_buf%s.rds", suf))
R0 <- readRDS(sprintf("results_buf/reschain_int%s.rds", suf))
L <- star_light_pr(F$grid[["m1"]], F$grid[["m2"]]); w <- (2 - L$D1) + (2 - L$D2); B1idx <- which(w > 0 & w < 0.05); bands <- unname(buf_bands(L))
zs <- reslik_sums(acc, bands, TR$C, 0 * TR$m); rm(acc, S); invisible(gc())
RL <- reslik_make(zs, L, B1idx, L$j0, "int"); nm <- c(ETA_NAMES_I, "log_sq", "log_kap1")
th_fixed <- F$theta$bandOLS[nm]; psi_ml <- reslik_psi(th_fixed)                 # ML with the mode means fixed (fe_buf)
best <- reslik_ml(RL$ll, th_fixed, nm); best$psi <- reslik_psi(best$theta)
cat(sprintf("ML, means integrated: ll %.3f, psi001 %.5f (means fixed: %.5f)\n", best$ll, best$psi[["b001"]], psi_ml[["b001"]]))
## ---- (1) dispersed ML starts ----
set.seed(20261220); sat_comp <- c("a1", "a2", "a3", "a4", "a0")
starts <- lapply(1:20, function(i) { th <- best$theta; th[c("m1", "m2")] <- rnorm(2, 0, 2); th[sat_comp] <- rnorm(5, 0, 1.5)
  th[["log_lam0"]] <- th[["log_lam0"]] + runif(1, -5, 5); th[["log_sq"]] <- th[["log_sq"]] + runif(1, -3, 3); th[["log_kap1"]] <- rnorm(1, 0, 2); th })
t0 <- proc.time()[["elapsed"]]
multistart <- parallel::mclapply(starts, function(th) { r <- reslik_ml(RL$ll, th, nm); r$start <- th; r$ll_start <- RL$ll(th); r }, mc.cores = 2)
cat(sprintf("20 dispersed ML runs: %.1f min\n", (proc.time()[["elapsed"]] - t0) / 60))
llv <- sapply(multistart, `[[`, "ll") - best$ll
is_sat <- function(th) 1 - abs(tanh(th[sat_comp])) < 1e-8
saturated <- which(sapply(multistart, function(r) any(is_sat(r$theta))))
print(data.frame(run = 1:20, ll_minus_best = signif(llv, 4), max_par_diff = signif(sapply(multistart, function(r) max(abs(r$theta - best$theta))), 3),
                 saturated = seq_len(20) %in% saturated))
restarts <- parallel::mclapply(saturated, function(i) { th <- multistart[[i]]$theta; ns <- 0; rounds <- 0
  while (any(is_sat(th)) && rounds < 5) { s <- sat_comp[is_sat(th)]; ns <- ns + length(s); th[s] <- sign(th[s]); th <- reslik_ml(RL$ll, th, nm)$theta; rounds <- rounds + 1 }
  c(run = i, n_saturated = ns, rounds = rounds, ll_minus_best = RL$ll(th) - best$ll, max_par_diff = max(abs(th - best$theta))) }, mc.cores = 2)
if (length(restarts)) print(do.call(rbind, restarts))
## ---- (2) four chains started 100 posterior SDs away ----
post_th <- do.call(rbind, lapply(R0$chains, `[[`, "theta"))[, nm]; Sig0 <- cov(post_th); sd0 <- sqrt(diag(Sig0))
blocks <- list(setdiff(nm, c("a0", "log_lam0")), c("a0", "log_lam0"))
run_chain <- function(k) { set.seed(9200 + k); tries <- 0
  repeat { tries <- tries + 1; th <- best$theta + 100 * sd0 * sample(c(-1, 1), length(nm), TRUE); names(th) <- nm; lp <- RL$lpost(th); if (is.finite(lp)) break }
  lp0 <- lp; Sig <- lapply(blocks, function(b) Sig0[b, b]); sc <- sapply(blocks, function(b) 2.38^2 / length(b))
  out <- matrix(NA_real_, n_iter, 12, dimnames = list(NULL, c("b100", "b010", "b110", "b001", "b011", "b101", "b111", "phi0", "sigma_q", "kappa1", "lam0", "lp")))
  hist <- matrix(NA_real_, n_iter, length(nm), dimnames = list(NULL, nm)); acc_n <- c(0, 0)
  for (it in seq_len(n_iter)) {
    for (bi in seq_along(blocks)) { b <- blocks[[bi]]; prop <- th; prop[b] <- th[b] + drop(rnorm(length(b)) %*% chol(sc[bi] * Sig[[bi]]))
      lq <- RL$lpost(prop); if (log(runif(1)) < lq - lp) { th <- prop; lp <- lq; if (it > n_burn) acc_n[bi] <- acc_n[bi] + 1 } }
    hist[it, ] <- th
    if (it <= n_burn && it >= 200 && it %% 50 == 0) for (bi in seq_along(blocks)) { b <- blocks[[bi]]
      Sig[[bi]] <- cov(hist[ceiling(it / 2):it, b, drop = FALSE]) + diag(1e-10, length(b)) }
    out[it, ] <- c(reslik_psi(th), exp(th[["log_lam0"]]), lp) }
  list(draws = out[(n_burn + 1):n_iter, ], theta = hist[(n_burn + 1):n_iter, ], acc_rate = acc_n / (n_iter - n_burn), burn = 0,
       start = hist[1, ], lp_start = lp0, tries = tries) }
t0 <- proc.time()[["elapsed"]]
chs <- parallel::mclapply(1:4, run_chain, mc.cores = 2); bad <- sapply(chs, inherits, "try-error"); if (any(bad)) stop(chs[[which(bad)[1]]])
cat(sprintf("4 dispersed chains: %.1f min\n", (proc.time()[["elapsed"]] - t0) / 60))
lp_mode <- RL$lpost(best$theta); cat("log posterior of the starts below the mode:", signif(lp_mode - sapply(chs, `[[`, "lp_start"), 3), "\n")
cols <- c("b100", "b010", "b110", "b001", "b011", "b101", "b111", "phi0", "sigma_q", "kappa1")
ps <- conv_table(chs, "draws", cols); thc <- conv_table(chs, "theta")
cat(sprintf("max R-hat %.4f | min ESS %.0f\n", max(c(ps[, "rhat"], thc[, "rhat"])), min(c(ps[, "ess"], thc[, "ess"]))))
compare <- cbind(ps[, c("median", "q025", "q975")], published_median = R0$psi[cols, "median"], published_q025 = R0$psi[cols, "q025"], published_q975 = R0$psi[cols, "q975"])
print(signif(compare, 4))
saveRDS(list(best = best, psi_ml = psi_ml, multistart = multistart, saturated = saturated, restarts = restarts,
             chains = lapply(chs, function(c) c[c("acc_rate", "start", "lp_start", "tries")]), lp_mode = lp_mode,
             psi = ps, theta = thc, compare = compare, n_iter = n_iter, n_burn = n_burn), sprintf("results_buf/multistart%s.rds", suf))
cat(sprintf("wrote results_buf/multistart%s.rds\n", suf))
