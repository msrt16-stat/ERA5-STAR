## star_buf_innov_acf.R -- (2026-12-13; adopted from the round-3 independent review, chk_innov_acf.R; BUF_K-parameterized)
## Lag-1/lag-2 autocorrelation of the one-step innovations e_t = r_t - phi_j r_{t-1} of the main model, by band
## (training residual spectral series results_buf/fe_buf_train.rds$RS_bandOLS; per-mode time mean removed first).
source("R/star_mcmc.R"); source("R/star_collapsed.R"); source("R/star_suffstat.R"); source("R/buf_bands.R"); suf <- buf_suf()
F <- readRDS(sprintf("results_buf/fe_buf%s.rds", suf)); L <- star_light_pr(F$grid[["m1"]], F$grid[["m2"]])
w <- (2 - L$D1) + (2 - L$D2); B1idx <- which(w > 0 & w < 0.05)
nm <- c(ETA_NAMES_I, "log_sq", "log_kap1")
modes_of <- function(th) { md <- star_modes(star_eta_to_psi(th[ETA_NAMES_I]), L); md$lam[B1idx] <- md$lam[B1idx] * exp(-th[["log_kap1"]]); md }
md <- modes_of(F$theta$bandOLS)
TR <- readRDS(sprintf("results_buf/fe_buf%s_train.rds", suf)); cat(names(TR), "\n"); Z <- TR$RS_bandOLS; rm(TR); invisible(gc())
cat("dim Z", dim(Z), "\n")
Z <- sweep(Z, 2, colMeans(Z)); TT <- nrow(Z)
E <- Z[-1, ] - rep(md$phi, each = TT - 1) * Z[-TT, ]
ac <- function(k) colSums(E[-(1:k), ] * E[1:(nrow(E) - k), ]) / colSums(E^2)
r1 <- ac(1); r2 <- ac(2); r7 <- ac(7)
band <- ifelse(seq_along(w) == L$j0, "B0", ifelse(w < 0.05, "B1", "B2"))
cuts <- exp(seq(log(0.05), log(8), length.out = 6)); sub <- band; sub[band == "B2"] <- paste0("B2_", cut(w[band == "B2"], cuts, include.lowest = TRUE, labels = FALSE))
f <- function(v) round(c(median = median(v), q10 = unname(quantile(v, .1)), q90 = unname(quantile(v, .9))), 3)
cat("\ninnovation autocorrelation lag 1 by (sub)band:\n"); print(do.call(rbind, tapply(r1, sub, f)))
cat("\nlag 2:\n"); print(do.call(rbind, tapply(r2, sub, f)))
cat("\nlag 7:\n"); print(do.call(rbind, tapply(r7, sub, f)))
cat("\nAR(1) coefficient of the innovations needed (lag-1 acf) -> sign tells whether AR(1) under-/over-damps\n")
## per-mode unrestricted AR(1) phi vs model phi
phi_free <- colSums(Z[-1, ] * Z[-TT, ]) / colSums(Z[-TT, ]^2)
cat("\nper-mode free lag-1 regression coef minus model phi_j:\n"); print(do.call(rbind, tapply(phi_free - md$phi, sub, f)))

saveRDS(list(r1 = tapply(r1, sub, median), r2 = tapply(r2, sub, median), r7 = tapply(r7, sub, median), dphi = tapply(phi_free - md$phi, sub, median)), sprintf("results_buf/innov_acf%s.rds", suf))
