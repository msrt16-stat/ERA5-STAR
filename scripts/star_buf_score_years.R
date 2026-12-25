## star_buf_score_years.R -- (2026-12-13) one-step scoring of the test years 2024 AND 2025 with parameters fixed at
## their 2019-2023 estimates (no refitting), for the 3x2 design of star_fe_buf.R plus QD1 + STAR (star_buf_qd1.R).
## The filter runs continuously: 2025 starts from the state on 2024-12-31. The 2024 part must reproduce
## fe_buf{suf}.rds$scores exactly (checked). BUF_K selects the band definition (R/buf_bands.R).
## Usage: BUF_K=5 Rscript scripts/run_buf15.R scripts/star_buf_score_years.R  -> results_buf/score_years{suf}.rds
source(file.path("R", "star_mcmc.R")); source(file.path("R", "star_collapsed.R")); source(file.path("R", "star_suffstat.R"))
source(file.path("R", "era5_design.R")); source(file.path("R", "buf_bands.R")); suf <- buf_suf()
S <- readRDS("results_my/stats_buf15_cspl8_2019-2023.rds"); acc <- S$acc_s; xn <- S$xnames; d <- acc$d; TT <- acc$T; n <- acc$n
F <- readRDS(sprintf("results_buf/fe_buf%s.rds", suf)); QF <- readRDS(sprintf("results_buf/qd1_K%d_fits.rds", buf_K()))
m1 <- F$grid[["m1"]]; m2 <- F$grid[["m2"]]; L <- star_light_pr(m1, m2); bands <- buf_bands(L)
w <- (2 - L$D1) + (2 - L$D2); B1idx <- which(w > 0 & w < 0.05)
modes_of <- function(th) { md <- star_modes(star_eta_to_psi(th[ETA_NAMES_I]), L); md$lam[B1idx] <- md$lam[B1idx] * exp(-th[["log_kap1"]]); md }
cvec <- function(betas) lapply(names(bands), function(b) { v <- c(1, rep(0, d - 1)); v[1 + match(names(betas[[b]]), xn)] <- -betas[[b]]; v })
bp <- lapply(names(bands), function(b) F$betas$pooled); names(bp) <- names(bands)
MEAN <- list(pooled = list(C = cvec(bp), m = F$means$pooled), bandOLS = list(C = cvec(F$betas$bandOLS), m = F$means$bandOLS),
             bandGLS = list(C = cvec(F$betas$bandGLS), m = F$means$bandGLS), QD1 = list(C = QF$C_qd, m = QF$m_qd))
TH <- c(F$theta, list(QD1 = QF$th_qd))
Emul <- function(x, A = L$B1$E, B = L$B2$E) as.vector(B %*% matrix(x, m2, m1) %*% t(A))
resid_spec <- function(As, Cb, m) { r <- numeric(n); for (k in seq_along(bands)) r[bands[[k]]] <- drop(As[bands[[k]], , drop = FALSE] %*% Cb[[k]]); r - m }
MD <- lapply(TH, modes_of); QS <- lapply(names(TH), function(k) exp(TH[[k]][["log_sq"]]) / MD[[k]]$lam); names(QS) <- names(TH)
SV <- lapply(QS, function(q) sqrt(Emul(q, L$B1$E^2, L$B2$E^2)))
cg <- function(e, s) { z <- e / s; s * (z * (2 * pnorm(z) - 1) + 2 * dnorm(z) - 1 / sqrt(pi)) }
orig <- F$orig; dist <- F$dist
mods <- c(as.vector(outer(c("pooled", "bandOLS", "bandGLS"), c("siteAR1", "STAR"), paste, sep = "_")), "QD1_STAR")
prev <- lapply(names(MEAN), function(mm) resid_spec(acc$last, MEAN[[mm]]$C, MEAN[[mm]]$m)); names(prev) <- names(MEAN)
prev_site <- lapply(prev, Emul)
RES <- list()
for (y in c(2024, 2025)) { D <- era5_year_design(y, S$spec, S$K, S$std); stopifnot(identical(D$xnames, xn)); nd <- length(D$dates)
  crd <- se2 <- c90 <- matrix(NA, nd, length(mods), dimnames = list(NULL, mods)); Z2 <- matrix(0, n, length(mods), dimnames = list(NULL, mods))
  for (t in seq_len(nd)) { As <- spec_transform(D$A[(t - 1) * n + seq_len(n), , drop = FALSE], L$B1, L$B2)
    for (mm in names(MEAN)) { r <- resid_spec(As, MEAN[[mm]]$C, MEAN[[mm]]$m); rp <- Emul(r)
      e <- list(STAR = Emul(r - MD[[mm]]$phi * prev[[mm]])); s <- list(STAR = SV[[mm]])
      if (mm != "QD1") { e$siteAR1 <- rp - F$site[[mm]]$rho * prev_site[[mm]]; s$siteAR1 <- F$site[[mm]]$s }
      for (dm in names(e)) { k <- paste(mm, dm, sep = "_"); c0 <- cg(e[[dm]], s[[dm]])
        crd[t, k] <- mean(c0[orig]); se2[t, k] <- mean(e[[dm]][orig]^2); c90[t, k] <- mean(abs(e[[dm]][orig] / s[[dm]][orig]) <= qnorm(0.95))
        Z2[, k] <- Z2[, k] + (e[[dm]] / s[[dm]])^2 }
      prev[[mm]] <- r; prev_site[[mm]] <- rp } }
  sc <- cbind(CRPS = colMeans(crd), RMSE = sqrt(colMeans(se2)), cov90 = colMeans(c90))
  cat(sprintf("\n%d one-step scores on the study domain (%d cells, %d days):\n", y, sum(orig), nd)); print(signif(sc, 4))
  mon <- as.integer(format(D$dates, "%m"))
  RES[[as.character(y)]] <- list(scores = sc, crps_day = crd, dates = D$dates, by_month = apply(crd, 2, function(x) tapply(x, mon, mean)),
                                 z2_edge = apply(Z2 / nd, 2, function(z) tapply(z, pmin(dist, 16), mean)))
  rm(D); invisible(gc()) }
chk <- max(abs(RES[["2024"]]$scores[rownames(F$scores), ] - F$scores[, c("CRPS", "RMSE", "cov90")]))
cat(sprintf("\nmax |2024 rescored - fe_buf%s scores| = %.2e\n", suf, chk)); stopifnot(chk < 1e-8)
saveRDS(RES, sprintf("results_buf/score_years%s.rds", suf)); cat(sprintf("wrote results_buf/score_years%s.rds\n", suf))
