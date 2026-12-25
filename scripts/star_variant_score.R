## =============================================================================
## star_variant_score.R -- (2026-12-17; reconstructed 2026-12-23) the two pre-declared checks (Sect. 5.7):
##   VAR_TAG = buf15     : main model on the buffered lattice (108 x 83); must reproduce score_years_K5.rds
##   VAR_TAG = buf15orig : the same procedure on the data cropped to the study region (81 x 53, no buffer;
##                         data from scripts/crop_buf15_to_study.R, statistics from star_my_stats.R with that tag)
##   VAR_B1SPLIT = 2     : B1 split into two log-spaced sub-bands (rule of star_buf_decomp.R) with separate coefficients
## The whole two-stage procedure is repeated for each variant: DCT basis of its own lattice, bands B0, B1 (0 < w < 0.05)
## and the five sub-bands of B2 with the same boundaries in w (R/buf_bands.R, K = 5), mode-specific means for all
## non-constant modes, band coefficients by the within estimator, STAR parameters (kappa1 on all of B1) by maximum
## likelihood on the fixed residuals, and the site AR(1) benchmark on the same residuals. Parameters are estimated on
## 2019-2023 and not refitted; the filter runs continuously through 2024 and 2025. Scores are computed on the
## evaluation nodes of the study region (4293 cells) for both lattices.
## Output: results_check/variant_<tag>_B1x<split>.rds
## Usage: VAR_TAG=buf15orig VAR_B1SPLIT=1 Rscript scripts/star_variant_score.R
## =============================================================================
tag <- Sys.getenv("VAR_TAG", "buf15"); s1 <- as.integer(Sys.getenv("VAR_B1SPLIT", "1")); DOMAIN_TAG <- tag
source(file.path("R", "star_mcmc.R")); source(file.path("R", "star_collapsed.R")); source(file.path("R", "star_suffstat.R"))
source(file.path("R", "era5_design.R")); source(file.path("R", "buf_bands.R"))
dir.create("results_check", showWarnings = FALSE)
S <- readRDS(sprintf("results_my/stats_%s_cspl8_2019-2023.rds", tag)); acc <- S$acc_s; xn <- S$xnames; d <- acc$d; TT <- acc$T; n <- acc$n
m1 <- length(unique(S$lon)); m2 <- n / m1; L <- star_light_pr(m1, m2)
w <- (2 - L$D1) + (2 - L$D2); B1idx <- which(w > 0 & w < 0.05)
bands <- buf_bands(L, K = 5)
if (s1 > 1) { wb <- w[bands$B1]; ct <- exp(seq(log(min(wb)), log(0.05), length.out = s1 + 1)); ct[1] <- 0.999 * min(wb); ct[s1 + 1] <- 0.05
  g <- cut(wb, ct, include.lowest = TRUE, labels = FALSE)
  b1 <- setNames(lapply(seq_len(s1), function(k) bands$B1[g == k]), paste0("B1_", seq_len(s1)))
  bands <- c(bands["B0"], b1, bands[!names(bands) %in% c("B0", "B1")]) }
fe_band <- setNames(names(bands) != "B0", names(bands))
cat(sprintf("variant %s, B1 x %d: lattice %d x %d, N = %d, T = %d\n", tag, s1, m1, m2, n, TT)); print(sapply(bands, length))
static <- c("elevation_m", "land_sea_mask")
diag_cols <- sapply(seq_len(d), function(k) which(acc$ij[, 1] == k & acc$ij[, 2] == k)); Gd <- acc$G[, diag_cols, drop = FALSE]
cols <- lapply(names(bands), function(b) { idx <- bands[[b]]; keep <- colSums(Gd[idx, -1, drop = FALSE]) > 1e-14 * colSums(Gd[, -1, drop = FALSE])
  keep[xn %in% static] <- FALSE; which(keep) }); names(cols) <- names(bands)
nm <- c(ETA_NAMES_I, "log_sq", "log_kap1")
modes_of <- function(th) { md <- star_modes(star_eta_to_psi(th[ETA_NAMES_I]), L); md$lam[B1idx] <- md$lam[B1idx] * exp(-th[["log_kap1"]]); md }
cvec <- function(betas) lapply(names(bands), function(b) { v <- c(1, rep(0, d - 1)); v[1 + match(names(betas[[b]]), xn)] <- -betas[[b]]; v })
## ---- first stage: within estimator per band (as star_fe_buf.R) ----
Gw <- function(idx, fe) { G <- ss_Gsum(acc, idx); if (fe) G <- G - crossprod(acc$S[idx, , drop = FALSE]) / TT; G }
beta_band <- lapply(names(bands), function(b) { G <- Gw(bands[[b]], fe_band[[b]]); k <- 1 + cols[[b]]
  setNames(drop(solve(G[k, k], G[k, 1])), xn[cols[[b]]]) }); names(beta_band) <- names(bands)
Cb <- cvec(beta_band); m <- numeric(n)
for (k in seq_along(bands)) if (fe_band[[k]]) { idx <- bands[[k]]; m[idx] <- drop(acc$S[idx, , drop = FALSE] %*% Cb[[k]]) / TT }
## ---- second stage: STAR by ML on the fixed residuals (likelihood and optimiser of star_fe_buf.R) ----
zs <- local({ G <- H <- f1 <- fT <- numeric(n)
  for (k in seq_along(bands)) { idx <- bands[[k]]; cc <- Cb[[k]]; ij <- acc$ij; wq <- cc[ij[, 1]] * cc[ij[, 2]] * ifelse(ij[, 1] == ij[, 2], 1, 2)
    e1 <- drop(acc$first[idx, , drop = FALSE] %*% cc); eT <- drop(acc$last[idx, , drop = FALSE] %*% cc); sS <- drop(acc$S[idx, , drop = FALSE] %*% cc); mm <- m[idx]
    G[idx] <- drop(acc$G[idx, , drop = FALSE] %*% wq) - 2 * mm * sS + TT * mm^2
    H[idx] <- 0.5 * drop(acc$Hs[idx, , drop = FALSE] %*% wq) - mm * (2 * sS - e1 - eT) + (TT - 1) * mm^2
    f1[idx] <- e1 - mm; fT[idx] <- eT - mm }
  list(G = G, H = H, f = f1, l = fT, T = TT) })
ll_z <- function(th) { names(th) <- nm; if (abs(th[["log_kap1"]]) > 8) return(-1e12)
  md <- modes_of(th); if (!star_psi_ok(md)) return(-1e12); q <- exp(th[["log_sq"]]) / md$lam; ph <- md$phi
  Q <- (1 + ph^2) * zs$G - ph^2 * (zs$f^2 + zs$l^2) - 2 * ph * zs$H
  v <- -0.5 * sum(zs$T * log(2 * pi) + log(q / (1 - ph^2)) + (zs$T - 1) * log(q) + Q / q); if (is.finite(v)) v else -1e12 }
fit_ml <- function(f, th0) { o <- optim(th0, function(t) -f(t), method = "BFGS", control = list(maxit = 3000, reltol = 1e-15, ndeps = rep(1e-5, length(nm))))
  th <- setNames(o$par, nm); g0 <- function(v) { t2 <- th; t2[c("a0", "log_lam0")] <- v; -f(t2) }
  o0 <- optim(c(atanh(0.65), th[["log_lam0"]]), g0, method = "Nelder-Mead", control = list(reltol = 1e-12, maxit = 500))
  if (-o0$value > -o$value) { th[c("a0", "log_lam0")] <- o0$par
    o2 <- optim(th, function(t) -f(t), method = "BFGS", control = list(maxit = 2000, reltol = 1e-15, ndeps = rep(1e-5, length(nm))))
    if (-o2$value > -o0$value) th <- setNames(o2$par, nm) }
  th }
F5 <- readRDS("results_buf/fe_buf_K5.rds"); th0 <- F5$theta$bandOLS[nm]
if (tag == "buf15" && s1 == 1) stopifnot(max(abs(unlist(beta_band) - unlist(F5$betas$bandOLS))) < 1e-10)   # same first stage
th <- fit_ml(ll_z, th0)                                          # start: main-model estimate (fe_buf_K5.rds)
cat(sprintf("max |theta - theta(main)| = %.2e\n", max(abs(th - th0))))
cat(sprintf("STAR ML: loglik %.1f, phi0 %.4f, kappa1 %.3f, sigma_q^2 %.5f\n", ll_z(th), tanh(th[["a0"]]), exp(th[["log_kap1"]]), exp(th[["log_sq"]])))
print(round(star_eta_to_psi(th[ETA_NAMES_I]), 5))
## ---- training pass: site AR(1) on the physical residuals ----
Emul <- function(x, A = L$B1$E, B = L$B2$E) as.vector(B %*% matrix(x, m2, m1) %*% t(A))
resid_spec <- function(As) { r <- numeric(n); for (k in seq_along(bands)) r[bands[[k]]] <- drop(As[bands[[k]], , drop = FALSE] %*% Cb[[k]]); r - m }
orig <- S$lon >= 5 - 1e-9 & S$lon <= 25 + 1e-9 & S$lat >= 42 - 1e-9 & S$lat <= 55 + 1e-9; stopifnot(sum(orig) == 4293)
is_ <- round((S$lon - 5) / 0.25) + 1; js <- round((S$lat - 42) / 0.25) + 1
dist_s <- pmin(is_, 82 - is_, js, 54 - js)                       # distance to the edge of the study region (orig cells)
a <- list(G = numeric(n), H = numeric(n), first = NULL, prev = NULL)
for (y in S$years) { D <- era5_year_design(y, S$spec, S$K, S$std); stopifnot(identical(D$xnames, xn))
  for (t in seq_along(D$dates)) { rp <- Emul(resid_spec(spec_transform(D$A[(t - 1) * n + seq_len(n), , drop = FALSE], L$B1, L$B2)))
    a$G <- a$G + rp^2; if (is.null(a$first)) a$first <- rp else a$H <- a$H + rp * a$prev; a$prev <- rp }
  cat("training pass", y, "\n"); rm(D); invisible(gc()) }
rho <- a$H / (a$G - a$prev^2); s_site <- sqrt((a$G - a$first^2 - 2 * rho * a$H + rho^2 * (a$G - a$prev^2)) / (TT - 1))
## ---- scoring 2024 and 2025 (continuous filter, parameters fixed) ----
md <- modes_of(th); sv <- sqrt(Emul(exp(th[["log_sq"]]) / md$lam, L$B1$E^2, L$B2$E^2))
cg <- function(e, s) { z <- e / s; s * (z * (2 * pnorm(z) - 1) + 2 * dnorm(z) - 1 / sqrt(pi)) }
mods <- c("siteAR1", "STAR"); prev <- resid_spec(acc$last); prev_site <- Emul(prev); RES <- list()
for (y in c(2024, 2025)) { D <- era5_year_design(y, S$spec, S$K, S$std); stopifnot(identical(D$xnames, xn)); nd <- length(D$dates)
  crd <- se2 <- c90 <- matrix(NA, nd, 2, dimnames = list(NULL, mods)); Z2 <- matrix(0, n, 2, dimnames = list(NULL, mods))
  for (t in seq_len(nd)) { r <- resid_spec(spec_transform(D$A[(t - 1) * n + seq_len(n), , drop = FALSE], L$B1, L$B2)); rp <- Emul(r)
    e <- list(siteAR1 = rp - rho * prev_site, STAR = Emul(r - md$phi * prev)); s <- list(siteAR1 = s_site, STAR = sv)
    for (k in mods) { c0 <- cg(e[[k]], s[[k]]); crd[t, k] <- mean(c0[orig]); se2[t, k] <- mean(e[[k]][orig]^2)
      c90[t, k] <- mean(abs(e[[k]][orig] / s[[k]][orig]) <= qnorm(0.95)); Z2[, k] <- Z2[, k] + (e[[k]] / s[[k]])^2 }
    prev <- r; prev_site <- rp }
  sc <- cbind(CRPS = colMeans(crd), RMSE = sqrt(colMeans(se2)), cov90 = colMeans(c90))
  z2n <- Z2[orig, , drop = FALSE] / nd; z2d <- apply(z2n, 2, function(z) tapply(z, dist_s[orig], mean))   # all distances (1..27)
  cat(sprintf("\n%d scores on the study region (%d cells, %d days):\n", y, sum(orig), nd)); print(signif(sc, 5))
  RES[[as.character(y)]] <- list(scores = sc, crps_day = crd, dates = D$dates, z2_dist = z2d, z2_node = z2n); rm(D); invisible(gc()) }
if (tag == "buf15" && s1 == 1) { SY <- readRDS("results_buf/score_years_K5.rds")
  dv <- max(sapply(names(RES), function(y) max(abs(RES[[y]]$scores - SY[[y]]$scores[c("bandOLS_siteAR1", "bandOLS_STAR"), ]))))
  cat(sprintf("main variant vs score_years_K5.rds: max |difference| = %.2e\n", dv)); stopifnot(dv < 5e-10) }
of <- sprintf("results_check/variant_%s_B1x%d.rds", tag, s1)
saveRDS(list(tag = tag, b1split = s1, grid = c(m1, m2), bands = sapply(bands, length), beta = beta_band, theta = th,
             site = list(rho = rho, s = s_site), res = RES), of); cat("wrote", of, "\n")
