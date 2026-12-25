## =============================================================================
## star_fe_buf.R -- (2026-12-12) full evaluation on the BUFFERED domain (data tag buf15, 108 x 83 cells,
## lon 2.00-28.75, lat 38.25-58.75) with per-mode means (see star_fe_fit.R for the likelihood algebra).
## The model is fitted on the whole buffered grid; forecasts are SCORED on the original study domain
## (lon 5-25, lat 42-55: 81 x 53 = 4293 cells), so that no scored cell lies within 12 cells of the
## reflecting boundary. Scores on the whole buffered grid and by distance to the edge are also kept.
##
## Mean models (rows) x dependence models (columns), all with per-mode / per-site means:
##   pooled : one beta for all bands, within (FE-OLS) estimator             x  site AR(1), STAR (ML on fixed residuals)
##   bandOLS: beta per band, within estimator                               x  site AR(1), STAR (ML on fixed residuals)
##   bandGLS: beta per band and m_j integrated jointly with STAR (exact ML)  x  site AR(1), STAR
## Output: results_buf/fe_buf.rds (parameters, betas, DK SEs, scores, daily CRPS series) and
##         results_buf/fe_buf_errors.rds (2024 one-step errors on the scored cells, for the joint evaluation).
## Usage: Rscript scripts/run_buf15.R scripts/star_fe_buf.R [stats file] [K]
## K (2026-12-13): B2 split into K sub-bands of equal width in log w (K = 1: three bands); outputs get suffix _K<K>
## when K > 1. Restartable: ML fits and the training pass (per year) are cached in results_buf/.
## =============================================================================
args <- commandArgs(trailingOnly = TRUE); fs <- if (length(args) && args[1] != "-") args[1] else "results_my/stats_buf15_cspl8_2019-2023.rds"
K <- if (length(args) >= 2) as.integer(args[2]) else 1L; suf <- if (K > 1) sprintf("_K%d", K) else ""
source(file.path("R", "star_mcmc.R")); source(file.path("R", "star_collapsed.R"))
source(file.path("R", "star_suffstat.R")); source(file.path("R", "era5_design.R"))
dir.create("results_buf", showWarnings = FALSE)
S <- readRDS(fs); acc <- S$acc_s; stopifnot(!is.null(acc$S)); xn <- S$xnames; d <- acc$d; TT <- acc$T; n <- acc$n
m1 <- length(unique(S$lon)); m2 <- n / m1; L <- star_light_pr(m1, m2); TAU2 <- 1e4; cut <- 0.05
cat(sprintf("grid %d x %d, N = %d, T = %d, d = %d\n", m1, m2, n, TT, d))
w <- (2 - L$D1) + (2 - L$D2); B1idx <- which(w > 0 & w < cut)
b2 <- which(w >= cut)
if (K == 1) { bands <- list(B0 = L$j0, B1 = B1idx, B2 = b2) } else {
  cuts <- exp(seq(log(cut), log(8), length.out = K + 1)); g2 <- cut(w[b2], cuts, include.lowest = TRUE, labels = FALSE)
  bands <- c(list(B0 = L$j0, B1 = B1idx), setNames(lapply(seq_len(K), function(k) b2[g2 == k]), paste0("B2_", seq_len(K)))) }
fe_band <- setNames(names(bands) != "B0", names(bands))
static <- c("elevation_m", "land_sea_mask")
diag_cols <- sapply(seq_len(d), function(k) which(acc$ij[, 1] == k & acc$ij[, 2] == k)); Gd <- acc$G[, diag_cols, drop = FALSE]
cols <- lapply(names(bands), function(b) { idx <- bands[[b]]; keep <- colSums(Gd[idx, -1, drop = FALSE]) > 1e-14 * colSums(Gd[, -1, drop = FALSE])
  keep[xn %in% static] <- FALSE; which(keep) }); names(cols) <- names(bands)
for (b in names(bands)) cat(sprintf("band %s: %d modes, %d coefficients%s\n", b, length(bands[[b]]), length(cols[[b]]), if (fe_band[b]) " + per-mode means" else ""))
nm <- c(ETA_NAMES_I, "log_sq", "log_kap1")
modes_of <- function(th) { md <- star_modes(star_eta_to_psi(th[ETA_NAMES_I]), L); md$lam[B1idx] <- md$lam[B1idx] * exp(-th[["log_kap1"]]); md }
A_of <- function(ph) (1 - ph^2) + (TT - 1) * (1 - ph)^2
Bm_of <- function(idx, ph) (1 - ph) * (ph * (acc$first[idx, , drop = FALSE] + acc$last[idx, , drop = FALSE]) + (1 - ph) * acc$S[idx, , drop = FALSE])

## ---------------- band-GLS: exact collapsed likelihood (beta and m_j integrated) ----------------
band_mat <- function(b, md, sq) { idx <- bands[[b]]; lam <- md$lam[idx]; ph <- md$phi[idx]; q <- sq / lam
  r <- ss_quad(acc, idx, lam, ph, sq); M <- ut_to_sym(colSums(r$Q), d, acc$ij); extra <- 0
  if (fe_band[[b]]) { A <- A_of(ph); M <- M - crossprod(Bm_of(idx, ph) / sqrt(A * q)); extra <- sum(log(2 * pi * q / A)) }
  list(M = M, slf = r$slf, extra = extra) }
loglik <- function(th, keep = FALSE) { names(th) <- nm; if (abs(th[["log_kap1"]]) > 8) return(-1e12)
  md <- modes_of(th); if (!star_psi_ok(md)) return(-1e12); sq <- exp(th[["log_sq"]])
  lm <- -0.5 * n * TT * log(2 * pi); betas <- list()
  for (b in names(bands)) { B <- band_mat(b, md, sq); k <- 1 + cols[[b]]
    lm <- lm - 0.5 * (B$slf + B$M[1, 1] + length(k) * log(TAU2)) + 0.5 * B$extra
    R <- tryCatch(chol(B$M[k, k] + diag(length(k)) / TAU2), error = function(e) NULL); if (is.null(R)) return(-1e12)
    z <- backsolve(R, B$M[k, 1], transpose = TRUE); lm <- lm - 0.5 * (-sum(z^2) + 2 * sum(log(diag(R))))
    if (keep) betas[[b]] <- setNames(drop(backsolve(R, z)), xn[cols[[b]]]) }
  if (keep) return(list(lm = lm, betas = betas)); if (is.finite(lm)) lm else -1e12 }
fit_ml <- function(f, th0) { o <- optim(th0, function(t) -f(t), method = "BFGS", control = list(maxit = 3000, reltol = 1e-15, ndeps = rep(1e-5, length(nm))))
  th <- setNames(o$par, nm); g0 <- function(v) { t2 <- th; t2[c("a0", "log_lam0")] <- v; -f(t2) }
  o0 <- optim(c(atanh(0.65), th[["log_lam0"]]), g0, method = "Nelder-Mead", control = list(reltol = 1e-12, maxit = 500))
  if (-o0$value > -o$value) { th[c("a0", "log_lam0")] <- o0$par
    o2 <- optim(th, function(t) -f(t), method = "BFGS", control = list(maxit = 2000, reltol = 1e-15, ndeps = rep(1e-5, length(nm))))
    if (-o2$value > -o0$value) th <- setNames(o2$par, nm) }
  th }
ck <- file.path("results_buf", sprintf("fe_buf%s_ml.rds", suf))
th0 <- readRDS(file.path("results_my", "fit_cspl8_band_kap.rds"))$theta[nm]
t0 <- proc.time()[["elapsed"]]; th_gls <- if (file.exists(ck)) readRDS(ck)$bandGLS else fit_ml(loglik, th0); if (!file.exists(ck)) saveRDS(list(bandGLS = th_gls), ck); LG <- loglik(th_gls, TRUE)
cat(sprintf("band-GLS: %.1f min, loglik %.1f, phi0 %.3f, kappa1 %.3f, sq %.5f\n", (proc.time()[["elapsed"]] - t0) / 60, LG$lm,
            tanh(th_gls[["a0"]]), exp(th_gls[["log_kap1"]]), exp(th_gls[["log_sq"]])))
print(round(star_eta_to_psi(th_gls[ETA_NAMES_I]), 5))
mode_means <- function(th, Cb) { md <- modes_of(th); m <- numeric(n)
  for (k in seq_along(bands)) if (fe_band[[k]]) { idx <- bands[[k]]; ph <- md$phi[idx]; m[idx] <- drop(Bm_of(idx, ph) %*% Cb[[k]]) / A_of(ph) }
  m }
cvec <- function(betas) lapply(names(bands), function(b) { v <- c(1, rep(0, d - 1)); v[1 + match(names(betas[[b]]), xn)] <- -betas[[b]]; v })

## ---------------- within (FE-OLS) estimators ----------------
Gw <- function(idx, fe) { G <- ss_Gsum(acc, idx); if (fe) G <- G - crossprod(acc$S[idx, , drop = FALSE]) / TT; G }
beta_band <- lapply(names(bands), function(b) { G <- Gw(bands[[b]], fe_band[[b]]); k <- 1 + cols[[b]]
  setNames(drop(solve(G[k, k], G[k, 1])), xn[cols[[b]]]) }); names(beta_band) <- names(bands)
## pooled: one beta, site means in every mode (B0 included), so intercept and static covariates drop out
cols_pool <- Reduce(union, cols[names(cols) != "B0"]); cols_pool <- setdiff(cols_pool, which(xn == "intercept"))
Gp <- Gw(seq_len(n), TRUE); kp <- 1 + cols_pool; b_pool <- setNames(drop(solve(Gp[kp, kp], Gp[kp, 1])), xn[cols_pool])
beta_pool <- lapply(names(bands), function(b) b_pool); names(beta_pool) <- names(bands)
fe_all <- setNames(rep(TRUE, length(bands)), names(bands))
mean_within <- function(Cb, fe) { m <- numeric(n); for (k in seq_along(bands)) if (fe[[k]]) { idx <- bands[[k]]; m[idx] <- drop(acc$S[idx, , drop = FALSE] %*% Cb[[k]]) / TT }; m }
MEAN <- list(pooled  = list(C = cvec(beta_pool), fe = fe_all),
             bandOLS = list(C = cvec(beta_band), fe = fe_band),
             bandGLS = list(C = cvec(LG$betas),  fe = fe_band))
MEAN$pooled$m  <- mean_within(MEAN$pooled$C, fe_all)
MEAN$bandOLS$m <- mean_within(MEAN$bandOLS$C, fe_band)
MEAN$bandGLS$m <- mode_means(th_gls, MEAN$bandGLS$C)

## ---------------- STAR (ML) on fixed residuals e_t = c'a_t - m ----------------
res_stats <- function(Cb, m) { G <- H <- f1 <- fT <- numeric(n)
  for (k in seq_along(bands)) { idx <- bands[[k]]; cc <- Cb[[k]]; ij <- acc$ij; wq <- cc[ij[, 1]] * cc[ij[, 2]] * ifelse(ij[, 1] == ij[, 2], 1, 2)
    e1 <- drop(acc$first[idx, , drop = FALSE] %*% cc); eT <- drop(acc$last[idx, , drop = FALSE] %*% cc); sS <- drop(acc$S[idx, , drop = FALSE] %*% cc); mm <- m[idx]
    G[idx] <- drop(acc$G[idx, , drop = FALSE] %*% wq) - 2 * mm * sS + TT * mm^2
    H[idx] <- 0.5 * drop(acc$Hs[idx, , drop = FALSE] %*% wq) - mm * (2 * sS - e1 - eT) + (TT - 1) * mm^2
    f1[idx] <- e1 - mm; fT[idx] <- eT - mm }
  list(G = G, H = H, f = f1, l = fT, T = TT) }
ll_z <- function(th, zs) { names(th) <- nm; if (abs(th[["log_kap1"]]) > 8) return(-1e12)
  md <- modes_of(th); if (!star_psi_ok(md)) return(-1e12); q <- exp(th[["log_sq"]]) / md$lam; ph <- md$phi
  Q <- (1 + ph^2) * zs$G - ph^2 * (zs$f^2 + zs$l^2) - 2 * ph * zs$H
  v <- -0.5 * sum(zs$T * log(2 * pi) + log(q / (1 - ph^2)) + (zs$T - 1) * log(q) + Q / q); if (is.finite(v)) v else -1e12 }
TH <- list(bandGLS = th_gls)
for (mm in c("bandOLS", "pooled")) { zs <- res_stats(MEAN[[mm]]$C, MEAN[[mm]]$m); t0 <- proc.time()[["elapsed"]]
  TH[[mm]] <- if (file.exists(ck) && !is.null(readRDS(ck)[[mm]])) readRDS(ck)[[mm]] else fit_ml(function(t) ll_z(t, zs), th_gls); saveRDS(TH, ck)
  cat(sprintf("%s + STAR: %.1f min, loglik %.1f, phi0 %.3f, kappa1 %.3f, sq %.5f\n", mm, (proc.time()[["elapsed"]] - t0) / 60, ll_z(TH[[mm]], zs),
              tanh(TH[[mm]][["a0"]]), exp(TH[[mm]][["log_kap1"]]), exp(TH[[mm]][["log_sq"]])))
  print(round(star_eta_to_psi(TH[[mm]][ETA_NAMES_I]), 5)) }
saveRDS(TH, ck)
## sigma_e^2 check is done separately (star_buf_sige.R); here sigma_e^2 = 0 as in the paper.

## ---------------- training pass: site AR(1) for each mean model; Driscoll-Kraay scores ----------------
## E = kron(E1, E2) applied separably: kron(A, B) vec(X) = vec(B X A')
Emul <- function(x, A = L$B1$E, B = L$B2$E) as.vector(B %*% matrix(x, m2, m1) %*% t(A))
resid_spec <- function(As, Cb, m) { r <- numeric(n); for (k in seq_along(bands)) r[bands[[k]]] <- drop(As[bands[[k]], , drop = FALSE] %*% Cb[[k]]); r - m }
orig <- S$lon >= 5 - 1e-9 & S$lon <= 25 + 1e-9 & S$lat >= 42 - 1e-9 & S$lat <= 55 + 1e-9; stopifnot(sum(orig) == 4293)
## site AR(1) from running sums (no T x N storage); scored-cell residuals kept for two models (training innovations)
AC <- lapply(MEAN, function(z) list(G = numeric(n), H = numeric(n), first = NULL, prev = NULL))
RPo <- list(bandOLS = matrix(0, TT, sum(orig)), bandGLS = matrix(0, TT, sum(orig)))
RSo <- matrix(0, TT, n)                                          # spectral band-OLS residuals (for the sigma_e^2 check)
sc <- lapply(names(bands), function(b) matrix(0, TT, length(cols[[b]]))); names(sc) <- names(bands); scp <- matrix(0, TT, length(cols_pool)); tt <- 0
for (y in S$years) { yck <- file.path("results_buf", sprintf("fe_buf%s_trainck_%d.rds", suf, y))
  if (file.exists(yck)) { list2env(readRDS(yck), environment()); cat("training pass", y, "from cache\n"); next }
  D <- era5_year_design(y, S$spec, S$K, S$std); stopifnot(identical(D$xnames, xn))
  for (t in seq_along(D$dates)) { tt <- tt + 1; As <- spec_transform(D$A[(t - 1) * n + seq_len(n), , drop = FALSE], L$B1, L$B2)
    for (mm in names(MEAN)) { rp <- Emul(resid_spec(As, MEAN[[mm]]$C, MEAN[[mm]]$m)); a <- AC[[mm]]
      a$G <- a$G + rp^2; if (is.null(a$first)) a$first <- rp else a$H <- a$H + rp * a$prev; a$prev <- rp; AC[[mm]] <- a
      if (!is.null(RPo[[mm]])) RPo[[mm]][tt, ] <- rp[orig] }
    rs <- resid_spec(As, MEAN$bandOLS$C, MEAN$bandOLS$m)
    RSo[tt, ] <- rs
    for (b in names(bands)) { idx <- bands[[b]]; X <- As[idx, 1 + cols[[b]], drop = FALSE]
      if (fe_band[[b]]) X <- X - acc$S[idx, 1 + cols[[b]], drop = FALSE] / TT; sc[[b]][tt, ] <- drop(crossprod(X, rs[idx])) }
    rp <- resid_spec(As, MEAN$pooled$C, MEAN$pooled$m); Xp <- As[, kp, drop = FALSE] - acc$S[, kp, drop = FALSE] / TT
    scp[tt, ] <- drop(crossprod(Xp, rp)) }
  saveRDS(list(AC = AC, RPo = RPo, RSo = RSo, sc = sc, scp = scp, tt = tt), yck, compress = FALSE)
  cat("training pass", y, "\n"); rm(D); invisible(gc()) }
SITE <- lapply(AC, function(a) { rho <- a$H / (a$G - a$prev^2)
  list(rho = rho, s = sqrt((a$G - a$first^2 - 2 * rho * a$H + rho^2 * (a$G - a$prev^2)) / (TT - 1)), last = a$prev) })
U_tr <- lapply(c("bandOLS", "bandGLS"), function(mm) { R <- RPo[[mm]]; (R[-1, ] - R[-TT, ] * rep(SITE[[mm]]$rho[orig], each = TT - 1)) })
names(U_tr) <- c("bandOLS", "bandGLS")                           # training site-AR(1) innovations on the scored cells
saveRDS(list(U = U_tr, RS_bandOLS = RSo, C = MEAN$bandOLS$C, m = MEAN$bandOLS$m, theta = TH$bandOLS), file.path("results_buf", sprintf("fe_buf%s_train.rds", suf)))
rm(RSo, U_tr, RPo, AC); invisible(gc())
dk <- function(Sm, Lb) { Sm <- scale(Sm, scale = FALSE); V <- crossprod(Sm)
  for (l in seq_len(Lb)) { G <- crossprod(Sm[-(1:l), , drop = FALSE], Sm[1:(TT - l), , drop = FALSE]); V <- V + (1 - l / (Lb + 1)) * (G + t(G)) }; V }
DK <- NULL
for (b in names(bands)) { G <- Gw(bands[[b]], fe_band[[b]]); k <- 1 + cols[[b]]; Bi <- solve(G[k, k])
  for (Lb in c(7, 30, 90, 120)) DK <- rbind(DK, data.frame(band = b, var = xn[cols[[b]]], L = Lb, se = sqrt(diag(Bi %*% dk(sc[[b]], Lb) %*% Bi)),
                                                           naive = NA, ols = beta_band[[b]], gls = LG$betas[[b]][xn[cols[[b]]]])) }
DK$z <- (DK$gls - DK$ols) / DK$se
Bip <- solve(Gp[kp, kp]); DKp <- do.call(rbind, lapply(c(7, 30, 90, 120), function(Lb) data.frame(var = xn[cols_pool], L = Lb, beta = b_pool,
                                                     se = sqrt(diag(Bip %*% dk(scp, Lb) %*% Bip)))))
cat("\nGLS-vs-OLS |z| > 2 (L = 30), by band:\n"); d30 <- DK[DK$L == 30, ]; print(tapply(abs(d30$z) > 2, d30$band, function(v) c(n_gt2 = sum(v), n = length(v))))
cat("DK SE growth L7 -> L120 (median ratio) by band:\n"); print(tapply(DK$se[DK$L == 120] / DK$se[DK$L == 7], DK$band[DK$L == 7], median))

## ---------------- scoring 2024 ----------------
cg <- function(e, s) { z <- e / s; s * (z * (2 * pnorm(z) - 1) + 2 * dnorm(z) - 1 / sqrt(pi)) }
ii <- rep(seq_len(m1), each = m2); jj <- rep(seq_len(m2), times = m1); dist <- pmin(ii, m1 + 1 - ii, jj, m2 + 1 - jj)
cat(sprintf("scored cells: %d (minimum distance to the edge: %d cells)\n", sum(orig), min(dist[orig])))
MD <- lapply(TH, modes_of); QS <- lapply(names(TH), function(k) exp(TH[[k]][["log_sq"]]) / MD[[k]]$lam); names(QS) <- names(TH)
SV <- lapply(QS, function(q) sqrt(Emul(q, L$B1$E^2, L$B2$E^2)))
D <- era5_year_design(2024, S$spec, S$K, S$std); nd <- length(D$dates)
mods <- as.vector(outer(names(MEAN), c("siteAR1", "STAR"), paste, sep = "_"))
crd <- crd_all <- se2 <- c90 <- matrix(NA, nd, length(mods), dimnames = list(NULL, mods))
site_crps <- matrix(0, n, length(mods), dimnames = list(NULL, mods)); Z2 <- matrix(0, n, length(mods), dimnames = list(NULL, mods))
ERR <- lapply(mods, function(m) matrix(NA_real_, nd, sum(orig))); names(ERR) <- mods
prev <- lapply(names(MEAN), function(mm) resid_spec(acc$last, MEAN[[mm]]$C, MEAN[[mm]]$m)); names(prev) <- names(MEAN)
prev_site <- lapply(SITE, function(s) s$last)
for (t in seq_len(nd)) { As <- spec_transform(D$A[(t - 1) * n + seq_len(n), , drop = FALSE], L$B1, L$B2)
  for (mm in names(MEAN)) { r <- resid_spec(As, MEAN[[mm]]$C, MEAN[[mm]]$m); rp <- Emul(r)
    e <- list(siteAR1 = rp - SITE[[mm]]$rho * prev_site[[mm]], STAR = Emul((r - MD[[mm]]$phi * prev[[mm]])))
    s <- list(siteAR1 = SITE[[mm]]$s, STAR = SV[[mm]])
    for (dm in names(e)) { k <- paste(mm, dm, sep = "_"); c0 <- cg(e[[dm]], s[[dm]])
      crd[t, k] <- mean(c0[orig]); crd_all[t, k] <- mean(c0); se2[t, k] <- mean(e[[dm]][orig]^2); c90[t, k] <- mean(abs(e[[dm]][orig] / s[[dm]][orig]) <= qnorm(0.95))
      site_crps[, k] <- site_crps[, k] + c0; Z2[, k] <- Z2[, k] + (e[[dm]] / s[[dm]])^2; ERR[[k]][t, ] <- e[[dm]][orig] }
    prev[[mm]] <- r; prev_site[[mm]] <- rp } }
site_crps <- site_crps / nd; Z2 <- Z2 / nd
sc_tab <- cbind(CRPS = colMeans(crd), RMSE = sqrt(colMeans(se2)), cov90 = colMeans(c90), CRPS_buffered_grid = colMeans(crd_all))
cat("\n2024 one-step scores on the original domain (4293 cells):\n"); print(signif(sc_tab, 4))
z2d <- apply(Z2, 2, function(z) tapply(z, pmin(dist, 16), mean)); cat("mean z^2 by distance to edge (1..15, >=16):\n"); print(round(z2d, 3))
crps_d <- apply(site_crps, 2, function(z) tapply(z, pmin(dist, 16), mean))
mon <- as.integer(format(D$dates, "%m"))
saveRDS(list(grid = c(m1 = m1, m2 = m2), orig = orig, dist = dist, theta = TH, betas = list(pooled = b_pool, bandOLS = beta_band, bandGLS = LG$betas),
             loglik_gls = LG$lm, means = lapply(MEAN, `[[`, "m"), site = lapply(SITE, function(s) s[c("rho", "s")]), DK = DK, DK_pooled = DKp,
             scores = sc_tab, crps_day = crd, crps_day_all = crd_all, by_month = apply(crd, 2, function(x) tapply(x, mon, mean)),
             z2_edge = z2d, crps_edge = crps_d, site_crps = site_crps, dates = D$dates), file.path("results_buf", sprintf("fe_buf%s.rds", suf)))
saveRDS(list(err = ERR, sd_site = lapply(SITE, function(s) s$s[orig]), q = QS, cells = which(orig)), file.path("results_buf", sprintf("fe_buf%s_errors.rds", suf)))
cat(sprintf("wrote results_buf/fe_buf%s.rds and fe_buf%s_errors.rds\n", suf, suf))
