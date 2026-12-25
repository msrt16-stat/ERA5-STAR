## star_buf_se.R -- (2026-12-13) standard-error comparison for the band-wise coefficients (buffered domain):
## naive OLS (i.i.d.) SE of the within estimator, Driscoll-Kraay SEs (L = 7, 30, 90, 120; from star_fe_buf.R),
## and the posterior SD of the band-GLS model (chains of star_buf_chain.R). -> results_buf/se_buf.rds
source(file.path("R", "star_suffstat.R"))
S <- readRDS("results_my/stats_buf15_cspl8_2019-2023.rds"); acc <- S$acc_s; xn <- S$xnames; n <- acc$n; TT <- acc$T
source(file.path("R", "buf_bands.R")); K <- buf_K(); suf <- buf_suf()   # BUF_K=5: sub-bands; posterior columns only for K = 1 (joint chains)
F <- readRDS(sprintf("results_buf/fe_buf%s.rds", suf)); CS <- if (K == 1) readRDS("results_buf/chain_summary.rds") else NULL
L <- star_light_pr(F$grid[["m1"]], F$grid[["m2"]]); w <- (2 - L$D1) + (2 - L$D2)
bands <- buf_bands(L, K); fe <- setNames(names(bands) != "B0", names(bands))
out <- NULL
for (b in names(bands)) { idx <- bands[[b]]; G <- ss_Gsum(acc, idx); if (fe[[b]]) G <- G - crossprod(acc$S[idx, , drop = FALSE]) / TT
  v <- names(F$betas$bandOLS[[b]]); k <- 1 + match(v, xn); bh <- solve(G[k, k], G[k, 1]); rss <- G[1, 1] - sum(G[1, k] * bh)
  dfree <- length(idx) * TT - length(k) - fe[[b]] * length(idx); naive <- sqrt(diag(solve(G[k, k])) * rss / dfree)
  dk <- sapply(c(7, 30, 90, 120), function(Lb) { d <- F$DK[F$DK$band == b & F$DK$L == Lb, ]; d$se[match(v, d$var)] })
  pr <- if (!is.null(CS)) CS$beta[paste0(b, ":", v), ] else { M <- matrix(NA, length(v), 4, dimnames = list(NULL, c("median", "sd", "q025", "q975"))); { g <- F$DK[F$DK$band == b & F$DK$L == 30, ]; M[, "median"] <- g$gls[match(v, g$var)] }; M }
  out <- rbind(out, data.frame(band = b, var = v, ols = drop(bh), naive = naive, dk7 = dk[, 1], dk30 = dk[, 2], dk90 = dk[, 3], dk120 = dk[, 4],
                               gls_post_median = pr[, "median"], post_sd = pr[, "sd"], post_q025 = pr[, "q025"], post_q975 = pr[, "q975"])) }
out$r_naive <- out$naive / out$dk30; out$r_post <- out$post_sd / out$dk30; out$z_gls_ols <- (out$gls_post_median - out$ols) / out$dk30
med <- aggregate(cbind(r_naive, g7_120 = dk120 / dk7) ~ band, out, median); if (K == 1) med$r_post <- aggregate(r_post ~ band, out, median)$r_post
cat("median SE ratios relative to Driscoll-Kraay (L = 30):\n"); print(med, digits = 3)
cat("\n|z| > 2 for (GLS (posterior median; ML for K > 1) - OLS)/DK30:\n"); print(tapply(abs(out$z_gls_ols) > 2, out$band, function(v) c(sum(v), length(v))))
saveRDS(list(table = out, medians = med), sprintf("results_buf/se_buf%s.rds", suf))
