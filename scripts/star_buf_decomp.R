## star_buf_decomp.R -- (2026-12-13; adopted from the round-3 independent review, chk_decomp.R, and parameterized by
## BUF_K via R/buf_bands.R) 2x2 decomposition of the GLS-OLS coefficient gap and the in-sample one-step MSE, per band.
## Estimators (band-wise, per-mode means where the paper has them):
##   LEV1 = OLS-within (levels, equal weights)        LEVQ = WLS-within (levels, weights 1/q_j)
##   QD1  = quasi-differenced, equal weights          QDQ  = quasi-differenced, weights 1/q_j (= GLS at fixed theta)
## QD estimators integrate the per-mode mean exactly (eq. fe), which for beta equals profiling it.
## QD1 at the main model's phi_j minimises the UNWEIGHTED in-sample one-step squared error = the evaluation metric.
source("R/star_mcmc.R"); source("R/star_collapsed.R"); source("R/star_suffstat.R"); source("R/buf_bands.R"); suf <- buf_suf()
S <- readRDS("results_my/stats_buf15_cspl8_2019-2023.rds"); acc <- S$acc_s; xn <- S$xnames; d <- acc$d; TT <- acc$T; n <- acc$n
F <- readRDS(sprintf("results_buf/fe_buf%s.rds", suf)); L <- star_light_pr(F$grid[["m1"]], F$grid[["m2"]])
w <- (2 - L$D1) + (2 - L$D2); B1idx <- which(w > 0 & w < 0.05)
bands <- buf_bands(L); fe <- setNames(names(bands) != "B0", names(bands))
## optional diagnostic (in-sample MSE only): split B1 into S1 log-spaced sub-bands; their DK SEs are those of the whole B1
S1 <- as.integer(Sys.getenv("DECOMP_B1SPLIT", "1"))
if (S1 > 1) { wb <- w[bands$B1]; ct <- exp(seq(log(min(wb)), log(0.05), length.out = S1 + 1)); ct[1] <- 0.999 * min(wb); ct[S1 + 1] <- 0.05; g <- cut(wb, ct, include.lowest = TRUE, labels = FALSE)
  b1 <- setNames(lapply(seq_len(S1), function(k) bands$B1[g == k]), paste0("B1_", seq_len(S1))); print(sapply(b1, length))
  bands <- c(bands["B0"], b1, bands[!names(bands) %in% c("B0", "B1")]); fe <- setNames(names(bands) != "B0", names(bands)) }
bandkey <- function(b) if (startsWith(b, "B1_")) "B1" else b
nm <- c(ETA_NAMES_I, "log_sq", "log_kap1")
modes_of <- function(th) { md <- star_modes(star_eta_to_psi(th[ETA_NAMES_I]), L); md$lam[B1idx] <- md$lam[B1idx] * exp(-th[["log_kap1"]]); md }
mdO <- modes_of(F$theta$bandOLS); qO <- exp(F$theta$bandOLS[["log_sq"]]) / mdO$lam
mdG <- modes_of(F$theta$bandGLS); qG <- exp(F$theta$bandGLS[["log_sq"]]) / mdG$lam
i <- acc$ij[, 1]; j <- acc$ij[, 2]
Mlev <- function(idx, wt, isfe) { M <- ut_to_sym(colSums(acc$G[idx, , drop = FALSE] * wt), d, acc$ij)
  if (isfe) M <- M - crossprod(acc$S[idx, , drop = FALSE] * sqrt(wt)) / TT; M }
Mqd <- function(idx, wt, ph, isfe) { F1 <- acc$first[idx, i, drop = FALSE] * acc$first[idx, j, drop = FALSE]; FT <- acc$last[idx, i, drop = FALSE] * acc$last[idx, j, drop = FALSE]
  Q <- ((1 + ph^2) * acc$G[idx, , drop = FALSE] - ph^2 * (F1 + FT) - ph * acc$Hs[idx, , drop = FALSE]) * wt
  M <- ut_to_sym(colSums(Q), d, acc$ij)
  if (isfe) { A <- (1 - ph^2) + (TT - 1) * (1 - ph)^2; Bm <- (1 - ph) * (ph * (acc$first[idx, , drop = FALSE] + acc$last[idx, , drop = FALSE]) + (1 - ph) * acc$S[idx, , drop = FALSE])
    M <- M - crossprod(Bm * sqrt(wt / A)) }
  M }
est <- function(M, k) drop(solve(M[k, k] + diag(1e-12, length(k)), M[k, 1]))
res_stats <- function(idx, cc, mm) { wq <- cc[i] * cc[j] * ifelse(i == j, 1, 2)
  e1 <- drop(acc$first[idx, , drop = FALSE] %*% cc); eT <- drop(acc$last[idx, , drop = FALSE] %*% cc); sS <- drop(acc$S[idx, , drop = FALSE] %*% cc)
  list(G = drop(acc$G[idx, , drop = FALSE] %*% wq) - 2 * mm * sS + TT * mm^2,
       H = 0.5 * drop(acc$Hs[idx, , drop = FALSE] %*% wq) - mm * (2 * sS - e1 - eT) + (TT - 1) * mm^2, f = e1 - mm, l = eT - mm, sS = sS) }
sse1 <- function(z, ph) (z$G - z$f^2) - 2 * ph * z$H + ph^2 * (z$G - z$l^2)
tv <- c("dewpoint_2m", "mslp", "wind_speed", "cloud_cover", "solar_rad", "precip", "soil_moisture", "snow_depth")
out <- NULL; mse <- NULL; coefs <- list()
for (b in names(bands)) { idx <- bands[[b]]; v <- names(F$betas$bandOLS[[bandkey(b)]]); k <- 1 + match(v, xn)
  one <- rep(1, length(idx))
  B <- list(LEV1 = est(Mlev(idx, one, fe[[b]]), k), LEVQ = est(Mlev(idx, 1 / qO[idx], fe[[b]]), k),
            QD1 = est(Mqd(idx, one, mdO$phi[idx], fe[[b]]), k), QDQ = est(Mqd(idx, 1 / qO[idx], mdO$phi[idx], fe[[b]]), k),
            QDQ_G = est(Mqd(idx, 1 / qG[idx], mdG$phi[idx], fe[[b]]), k))
  B$OLS_paper <- F$betas$bandOLS[[bandkey(b)]][v]; B$GLS_paper <- F$betas$bandGLS[[bandkey(b)]][v]
  dk <- F$DK[F$DK$band == bandkey(b) & F$DK$L == 30, ]; se <- dk$se[match(v, dk$var)]
  coefs[[b]] <- cbind(do.call(cbind, B), DK30 = se); rownames(coefs[[b]]) <- v
  cnt <- sapply(B, function(x) sum(abs(x - B$LEV1) / se > 2))
  ## share of the GLS-OLS gap reproduced: regression-free summary = median over coefficients of (X-OLS)/(GLS-OLS) for big gaps
  big <- abs(B$GLS_paper - B$LEV1) / se > 2
  shr <- sapply(B[c("LEVQ", "QD1", "QDQ")], function(x) median(((x - B$LEV1) / (B$GLS_paper - B$LEV1))[big]))
  out <- rbind(out, data.frame(band = b, n_big = sum(big), t(cnt), t(setNames(shr, paste0("share_", names(shr))))))
  ## in-sample unweighted one-step MSE contribution of this band (phi from main model), for each beta
  for (nmx in c("LEV1", "LEVQ", "QD1", "QDQ")) { cc <- c(1, rep(0, d - 1)); cc[k] <- -B[[nmx]]
    if (fe[[b]]) { mm <- if (startsWith(nmx, "LEV")) drop(acc$S[idx, , drop = FALSE] %*% cc) / TT else {
        ph <- mdO$phi[idx]; A <- (1 - ph^2) + (TT - 1) * (1 - ph)^2
        drop(((1 - ph) * (ph * (acc$first[idx, , drop = FALSE] + acc$last[idx, , drop = FALSE]) + (1 - ph) * acc$S[idx, , drop = FALSE])) %*% cc) / A } } else mm <- 0
    z <- res_stats(idx, cc, mm); mse <- rbind(mse, data.frame(band = b, est = nmx, mse = sum(sse1(z, mdO$phi[idx])) / ((TT - 1) * n),
                                                               contemp = sum(z$G) / (TT * n))) } }
cat("Counts |X - OLSwithin|/DK30 > 2 (X = estimator), and median share of the GLS-OLS gap reproduced (coefs with |GLS-OLS|>2 DK):\n")
print(out, digits = 3)
cat("\nselected coefficients:\n"); for (b in names(coefs)) { cat("--", b, "\n"); print(round(coefs[[b]][intersect(tv, rownames(coefs[[b]])), ], 3)) }
cat("\nmax |QDQ_G - GLS_paper| (reproduction check):", signif(max(sapply(coefs, function(M) max(abs(M[, "QDQ_G"] - M[, "GLS_paper"])))), 3), "\n")
cat("\nIn-sample unweighted one-step MSE by band (phi_j of the main model):\n")
M <- reshape(mse[, c("band", "est", "mse")], idvar = "band", timevar = "est", direction = "wide"); print(M, digits = 4)
cat("totals:\n"); print(round(tapply(mse$mse, mse$est, sum), 4))
saveRDS(list(out = out, coefs = coefs, mse = mse), sprintf("results_buf/decomp%s%s.rds", suf, if (S1 > 1) sprintf("_B1x%d", S1) else ""))
