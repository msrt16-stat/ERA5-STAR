## =============================================================================
## star_buf_chain.R -- (2026-12-12) one chain of the collapsed blocked sampler (R/star_ss_mcmc.R) for the final
## model on the BUFFERED domain: band-wise beta + kappa1 + per-mode means (flat prior, integrated) in B1 and B2.
## Start: the band-GLS ML estimate of star_fe_buf.R with a chain-specific jitter (chain 1: no jitter).
## Progress goes to logs/chain_<k>.log (unbuffered); a checkpoint results_buf/chain_<k>_ckpt.rds is written every
## 1000 iterations and a restarted run resumes from it.
## Usage: Rscript scripts/star_buf_chain.R <chain k> [n_iter 20000] [n_burn 10000] [stats file]
## Output: results_buf/chain_<k>.rds
## =============================================================================
args <- commandArgs(trailingOnly = TRUE); k <- as.integer(args[1])
n_iter <- if (length(args) >= 2) as.integer(args[2]) else 20000L; n_burn <- if (length(args) >= 3) as.integer(args[3]) else 10000L
fs <- if (length(args) >= 4) args[4] else "results_my/stats_buf15_cspl8_2019-2023.rds"
source(file.path("R", "star_mcmc.R")); source(file.path("R", "star_collapsed.R"))
source(file.path("R", "star_suffstat.R")); source(file.path("R", "star_ss_mcmc.R"))
S <- readRDS(fs); acc <- S$acc_s; stopifnot(!is.null(acc$S)); xn <- S$xnames; n <- acc$n
m1 <- length(unique(S$lon)); m2 <- n / m1; L <- star_light_pr(m1, m2); cut <- 0.05
w <- (2 - L$D1) + (2 - L$D2); B1idx <- which(w > 0 & w < cut)
diag_cols <- sapply(seq_len(acc$d), function(j) which(acc$ij[, 1] == j & acc$ij[, 2] == j)); Gd <- acc$G[, diag_cols, drop = FALSE]
bands <- list(B0 = L$j0, B1 = B1idx, B2 = which(w >= cut)); fe <- c(B0 = FALSE, B1 = TRUE, B2 = TRUE)
BL <- lapply(names(bands), function(b) { idx <- bands[[b]]
  keep <- colSums(Gd[idx, -1, drop = FALSE]) > 1e-14 * colSums(Gd[, -1, drop = FALSE])
  keep[xn %in% c("elevation_m", "land_sea_mask")] <- FALSE
  list(name = b, idx = idx, cols = which(keep), fe = fe[[b]]) })
F <- readRDS(file.path("results_buf", "fe_buf.rds")); th_ml <- F$theta$bandGLS[c(ETA_NAMES_I, "log_sq", "log_kap1")]
set.seed(7700 + k); init <- th_ml + c(rnorm(6, 0, 0.05), rnorm(1, 0, 0.2), 0, rnorm(2, 0, 0.05)) * (k > 1)
t0 <- proc.time()[["elapsed"]]
dir.create("results_buf", showWarnings = FALSE); dir.create("logs", showWarnings = FALSE)
lf <- sprintf("logs/chain_%d.log", k); ckf <- sprintf("results_buf/chain_%d_ckpt.rds", k)
cat(sprintf("%s chain %d start (n_iter %d, burn %d)%s\n", format(Sys.time(), "%H:%M"), k, n_iter, n_burn, if (file.exists(ckf)) ", checkpoint found" else ""), file = lf, append = TRUE)
res <- tryCatch(star_ss_mcmc(acc, L, BL, B1idx, init, n_iter = n_iter, n_burn = n_burn, seed = 7800 + k, verbose = 500, log_file = lf, ckpt_file = ckf),
                error = function(e) { cat("ERROR: ", conditionMessage(e), "\n", file = lf, append = TRUE); stop(e) })
res$xnames <- xn; res$bands <- lapply(BL, function(b) list(name = b$name, cols = b$cols, fe = b$fe)); res$init <- init; res$theta_ml <- th_ml
res$minutes <- (proc.time()[["elapsed"]] - t0) / 60
dir.create("results_buf", showWarnings = FALSE)
saveRDS(res, file.path("results_buf", sprintf("chain_%d.rds", k)))
if (file.exists(ckf)) file.remove(ckf)
cat(sprintf("%s chain %d done in %.1f min (this run) | acceptance %s\n", format(Sys.time(), "%H:%M"), k, res$minutes, paste(round(res$acc_rate, 3), collapse = " / ")), file = lf, append = TRUE)
