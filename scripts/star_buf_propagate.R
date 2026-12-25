## =============================================================================
## star_buf_propagate.R -- (2026-12-20; reconstructed 2026-12-23) first-stage uncertainty for the STAR parameters
## of the MAIN model (Sections 3.1 and 5.4, Table 6 column 3). beta is drawn R = 200 times from
## N(beta_hat, V_DK) with the full Driscoll-Kraay covariance of the 190 coefficients (star_buf_dkcov.R; L = 30 and
## 90); for each draw the five per-mode residual sums are recomputed (quadratic in beta, no pass over the data) and
## the STAR parameters are re-estimated by ML (mode means integrated, as in the main model). Combined uncertainty =
## conditional posterior (reschain_int{suf}.rds, centred at its median) + between-draw variability of the estimate:
## mixture draws theta_r + (theta_post - median), 1e5 of each, set.seed(1).
## Table per L (rows: the ten dependence parameters): conditional median / interval / sd, between-draw sd,
## combined median / interval, inflation = combined sd / conditional sd (sqrt(sd_cond^2 + sd_between^2) / sd_cond),
## and the corresponding ratio of 95% interval widths.
## Output: results_buf/propagate{suf}.rds
## Usage: BUF_K=5 Rscript scripts/run_buf15.R scripts/star_buf_propagate.R [R 200]
## =============================================================================
args <- commandArgs(trailingOnly = TRUE); Rn <- if (length(args)) as.integer(args[1]) else 200L
source(file.path("R", "star_mcmc.R")); source(file.path("R", "star_collapsed.R")); source(file.path("R", "star_suffstat.R"))
source(file.path("R", "buf_bands.R")); source(file.path("R", "buf_reslik.R")); suf <- buf_suf()
S <- readRDS("results_my/stats_buf15_cspl8_2019-2023.rds"); acc <- S$acc_s; xn <- S$xnames; d <- acc$d
F <- readRDS(sprintf("results_buf/fe_buf%s.rds", suf)); DKC <- readRDS(sprintf("results_buf/dkcov%s.rds", suf))
R0 <- readRDS(sprintf("results_buf/reschain_int%s.rds", suf)); MS <- readRDS(sprintf("results_buf/multistart%s.rds", suf))
L <- star_light_pr(F$grid[["m1"]], F$grid[["m2"]]); w <- (2 - L$D1) + (2 - L$D2); B1idx <- which(w > 0 & w < 0.05); bands <- buf_bands(L)
nm <- c(ETA_NAMES_I, "log_sq", "log_kap1"); th_best <- MS$best$theta
cvec_from <- function(b) lapply(names(bands), function(bn) { v <- c(1, rep(0, d - 1)); ii <- DKC$band == bn; v[1 + match(DKC$var[ii], xn)] <- -b[ii]; v })
fit_draw <- function(b) { zs <- reslik_sums(acc, unname(bands), cvec_from(b), numeric(acc$n)); RL <- reslik_make(zs, L, B1idx, L$j0, "int")
  r <- reslik_ml(RL$ll, th_best, nm); c(reslik_psi(r$theta), ll = r$ll, conv = r$conv) }
chk0 <- fit_draw(DKC$beta); cat(sprintf("refit at beta_hat: max |psi - psi(best)| = %.1e\n", max(abs(chk0[names(MS$best$psi)] - MS$best$psi))))
pcn <- c("b100", "b010", "b110", "b001", "b011", "b101", "b111", "phi0", "sigma_q", "kappa1")
post <- do.call(rbind, lapply(R0$chains, function(c) c$draws[, pcn])); postc <- sweep(post, 2, apply(post, 2, median))
results <- list()
for (Lb in c("30", "90")) { set.seed(20261220 + as.integer(Lb)); Rc <- chol(DKC$V[[Lb]])
  B <- t(DKC$beta + t(matrix(rnorm(Rn * length(DKC$beta)), Rn) %*% Rc))       # Rn x 190 draws
  t0 <- proc.time()[["elapsed"]]
  out <- do.call(rbind, parallel::mclapply(seq_len(Rn), function(r) fit_draw(B[r, ]), mc.cores = 2))
  cat(sprintf("L = %s: %d refits in %.1f min; non-converged %d\n", Lb, Rn, (proc.time()[["elapsed"]] - t0) / 60, sum(out[, "conv"] != 0)))
  Pd <- out[, pcn, drop = FALSE]
  set.seed(1); mixp <- Pd[sample.int(nrow(Pd), 1e5, TRUE), ] + postc[sample.int(nrow(postc), 1e5, TRUE), ]
  q <- function(x, p) unname(quantile(x, p))
  tab <- data.frame(median_cond = apply(post, 2, median), q025_cond = apply(post, 2, q, 0.025), q975_cond = apply(post, 2, q, 0.975),
                    sd_cond = apply(post, 2, sd), sd_between = apply(Pd, 2, sd), median_comb = apply(mixp, 2, median),
                    q025_comb = apply(mixp, 2, q, 0.025), q975_comb = apply(mixp, 2, q, 0.975), row.names = pcn)
  tab$inflation <- sqrt(tab$sd_cond^2 + tab$sd_between^2) / tab$sd_cond                 # combined sd / conditional sd
  tab$inflation_width <- (tab$q975_comb - tab$q025_comb) / (tab$q975_cond - tab$q025_cond)
  cat(sprintf("\nL = %s\n", Lb)); print(signif(tab, 4))
  results[[Lb]] <- list(table = tab, draws = Pd, ll = out[, "ll"], beta_draws = B) }
saveRDS(list(Rn = Rn, results = results, check_refit = chk0), sprintf("results_buf/propagate%s.rds", suf))
cat(sprintf("wrote results_buf/propagate%s.rds\n", suf))
