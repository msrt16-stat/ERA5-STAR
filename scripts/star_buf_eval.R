## =============================================================================
## star_buf_eval.R -- (2026-12-12) evaluation of the buffered-domain fits (results of star_fe_buf.R), scored on the
## original domain (81 x 53 cells):
##  (1) Diebold-Mariano on day-level mean CRPS with Newey-West bandwidths 7, 30 and 90 days (HLN factor, t_{T-1},
##      Holm over the comparisons within each bandwidth);
##  (2) joint one-step predictive distribution: Gaussian log score of the whole 4293-cell field per day, and CRPS /
##      90% coverage of block means (3x3, 9x9 blocks, whole domain) for
##        site AR(1) (independent sites), site AR(1) + Ledoit-Wolf shrunk empirical correlation of the training
##        innovations (a fair "independent marginals + empirical covariance" baseline), and STAR
##      (the STAR covariance on the scored cells is the 4293 x 4293 sub-block of E diag(q) E');
##      DM tests on the day-level joint log score.
## Usage: Rscript scripts/run_buf15.R scripts/star_buf_eval.R   -> results_buf/eval_buf.rds
## =============================================================================
source(file.path("R", "star_suffstat.R"))
source(file.path("R", "buf_bands.R")); suf <- buf_suf()   # BUF_K=5 -> files *_K5
F <- readRDS(sprintf("results_buf/fe_buf%s.rds", suf)); ER <- readRDS(sprintf("results_buf/fe_buf%s_errors.rds", suf)); TR <- readRDS(sprintf("results_buf/fe_buf%s_train.rds", suf))
m1 <- F$grid[["m1"]]; m2 <- F$grid[["m2"]]; L <- star_light_pr(m1, m2); cells <- ER$cells; no <- length(cells); nd <- nrow(F$crps_day)

## ---- (1) DM on marginal CRPS ----
nw <- function(d, L) { d <- d - mean(d); T <- length(d); g0 <- mean(d^2)
  g0 + 2 * sum(sapply(seq_len(L), function(l) (1 - l / (L + 1)) * sum(d[-(1:l)] * d[1:(T - l)]) / T)) }
dm <- function(a, b, L) { d <- a - b; T <- length(d); st <- mean(d) / sqrt(nw(d, L) / T) * sqrt((T - 1) / T)
  c(diff = mean(d), rel = mean(d) / mean(b), stat = st, p = 2 * pt(-abs(st), T - 1)) }
C <- F$crps_day
cmp <- list(c("bandGLS_STAR", "pooled_siteAR1"), c("bandOLS_STAR", "pooled_siteAR1"), c("bandOLS_siteAR1", "pooled_siteAR1"),
            c("bandOLS_STAR", "bandOLS_siteAR1"), c("bandGLS_STAR", "bandOLS_STAR"), c("pooled_STAR", "pooled_siteAR1"), c("bandGLS_STAR", "bandGLS_siteAR1"))
DMm <- do.call(rbind, lapply(c(7, 30, 90), function(Lb) { t <- do.call(rbind, lapply(cmp, function(pp) data.frame(A = pp[1], B = pp[2], L = Lb, t(dm(C[, pp[1]], C[, pp[2]], Lb)))))
  t$p_holm <- p.adjust(t$p, "holm"); t }))
cat("DM on day-level CRPS (original domain; diff < 0: A better)\n"); print(format(DMm, digits = 3), row.names = FALSE)

## ---- (2) joint evaluation ----
E1o <- L$B1$E; E2o <- L$B2$E                                     # rows of E for the scored cells: kron of row subsets
lon_i <- (cells - 1) %/% m2 + 1; lat_j <- (cells - 1) %% m2 + 1
ri <- sort(unique(lon_i)); rj <- sort(unique(lat_j)); stopifnot(length(ri) * length(rj) == no)
Eo <- kronecker(E1o[ri, , drop = FALSE], E2o[rj, , drop = FALSE])  # no x n (cells in lon-major, lat-fastest order)
stopifnot(all(cells == as.vector(t(outer((ri - 1) * m2, rj, `+`)))))
cov_star <- function(q) tcrossprod(Eo * rep(sqrt(q), each = no))
## Ledoit-Wolf shrinkage of the correlation of standardised training innovations toward the identity
lw_cor <- function(U) { X <- scale(U); X[!is.finite(X)] <- 0; T <- nrow(X); S <- crossprod(X) / T; mu <- sum(diag(S)) / ncol(S)
  d2 <- sum(S^2) - 2 * mu * sum(diag(S)) + mu^2 * ncol(S); b2 <- min((sum(rowSums(X^2)^2) - T * sum(S^2)) / T^2, d2)
  del <- b2 / d2; list(R = (1 - del) * S + del * mu * diag(ncol(S)), delta = del) }
ls_chol <- function(R, Em) { n <- ncol(Em); z <- backsolve(R, t(Em), transpose = TRUE)          # per-day log score (per site)
  (n * log(2 * pi) + 2 * sum(log(diag(R))) + colSums(z^2)) / n }
ls_indep <- function(Em, s) rowMeans(log(2 * pi) + 2 * rep(log(s), each = nrow(Em)) + (Em / rep(s, each = nrow(Em)))^2)
## blocks on the 81 x 53 original grid (complete blocks only)
blocks <- function(b) { bi <- (match(lon_i, ri) - 1) %/% b; bj <- (match(lat_j, rj) - 1) %/% b
  ok <- bi < length(ri) %/% b & bj < length(rj) %/% b; g <- ifelse(ok, bi * 1000 + bj, NA); split(seq_len(no), g) }
BL <- list(b3 = blocks(3), b9 = blocks(9), all = list(seq_len(no)))
Wmat <- lapply(BL, function(bl) { W <- matrix(0, no, length(bl)); for (k in seq_along(bl)) W[bl[[k]], k] <- 1 / length(bl[[k]]); W })
cg <- function(e, s) { z <- e / s; s * (z * (2 * pnorm(z) - 1) + 2 * dnorm(z) - 1 / sqrt(pi)) }
BDAY <- list()   # day-level block-mean CRPS series (for DM tests between models; review round 2, m3)
block_scores <- function(Em, Sig, key = NULL) lapply(setNames(names(Wmat), names(Wmat)), function(bn) { W <- Wmat[[bn]]; eb <- Em %*% W; sb <- sqrt(colSums(W * (Sig %*% W)))
  cr <- cg(eb, rep(sb, each = nrow(eb))); if (!is.null(key)) BDAY[[paste(key, bn)]] <<- rowMeans(cr)
  c(CRPS = mean(cr), cov90 = mean(abs(eb / rep(sb, each = nrow(eb))) <= qnorm(0.95))) })
JS <- list(); LSday <- list()
for (mm in c("bandOLS", "bandGLS")) {
  e_site <- ER$err[[paste0(mm, "_siteAR1")]]; e_star <- ER$err[[paste0(mm, "_STAR")]]; s <- ER$sd_site[[mm]]
  ## independent sites
  LSday[[paste0(mm, "_siteAR1")]] <- ls_indep(e_site, s)
  JS[[paste0(mm, "_siteAR1")]] <- block_scores(e_site, diag(s^2), paste0(mm, "_siteAR1"))
  ## site AR(1) + LW correlation
  lw <- lw_cor(TR$U[[mm]]); Sig <- lw$R * tcrossprod(s); R <- chol(Sig)
  LSday[[paste0(mm, "_siteAR1_LW")]] <- ls_chol(R, e_site); JS[[paste0(mm, "_siteAR1_LW")]] <- block_scores(e_site, Sig, paste0(mm, "_siteAR1_LW"))
  cat(sprintf("%s: Ledoit-Wolf shrinkage intensity %.3f\n", mm, lw$delta)); rm(Sig, R); invisible(gc())
  ## STAR
  Sig <- cov_star(ER$q[[mm]]); R <- chol(Sig)
  LSday[[paste0(mm, "_STAR")]] <- ls_chol(R, e_star); JS[[paste0(mm, "_STAR")]] <- block_scores(e_star, Sig, paste0(mm, "_STAR")); rm(Sig, R); invisible(gc())
  cat(mm, "joint done\n") }
LS <- sapply(LSday, mean); cat("\nmean joint log score per site (lower is better):\n"); print(round(LS, 4))
BS <- do.call(rbind, lapply(names(JS), function(k) do.call(rbind, lapply(names(JS[[k]]), function(b) data.frame(model = k, block = b, t(JS[[k]][[b]]))))))
cat("\nblock-mean CRPS and 90% coverage:\n"); print(format(BS, digits = 3), row.names = FALSE)
DMj <- do.call(rbind, lapply(c(7, 30, 90), function(Lb) do.call(rbind, lapply(c("bandOLS", "bandGLS"), function(mm) {
  rbind(data.frame(A = paste0(mm, "_STAR"), B = paste0(mm, "_siteAR1_LW"), L = Lb, t(dm(LSday[[paste0(mm, "_STAR")]], LSday[[paste0(mm, "_siteAR1_LW")]], Lb))),
        data.frame(A = paste0(mm, "_STAR"), B = paste0(mm, "_siteAR1"), L = Lb, t(dm(LSday[[paste0(mm, "_STAR")]], LSday[[paste0(mm, "_siteAR1")]], Lb)))) }))))
cat("\nDM on day-level joint log score:\n"); print(format(DMj, digits = 3), row.names = FALSE)
## (3) moving-block bootstrap p-values (review round 2, m1: the HAC DM test with L = 90 and 366 days is over-sized).
## Circular blocks of 30 days, B = 19999, statistic = mean loss difference, centred under H0.
cbb <- function(d, blk = 30, B = 19999, seed = 1) { set.seed(seed); T <- length(d); dc <- d - mean(d); nb <- ceiling(T / blk)
  st <- replicate(B, { s0 <- sample.int(T, nb, replace = TRUE); idx <- (as.vector(outer(0:(blk - 1), s0, "+")) - 1) %% T + 1; mean(dc[idx[1:T]]) })
  (1 + sum(abs(st) >= abs(mean(d)))) / (B + 1) }
BOOT <- do.call(rbind, lapply(cmp, function(pp) data.frame(A = pp[1], B = pp[2], rel = mean(C[, pp[1]] - C[, pp[2]]) / mean(C[, pp[2]]), p_boot = cbb(C[, pp[1]] - C[, pp[2]]))))
BOOT$p_boot_holm <- p.adjust(BOOT$p_boot, "holm")
cat("\nblock-bootstrap p-values, marginal CRPS:\n"); print(format(BOOT, digits = 3), row.names = FALSE)
jb <- list(c("bandOLS_STAR", "bandOLS_siteAR1_LW"), c("bandOLS_STAR", "bandOLS_siteAR1"))
BJ <- do.call(rbind, c(lapply(jb, function(pp) data.frame(A = pp[1], B = pp[2], score = "joint log score", diff = mean(LSday[[pp[1]]] - LSday[[pp[2]]]),
                                                          p_boot = cbb(LSday[[pp[1]]] - LSday[[pp[2]]]))),
                       lapply(c("b3", "b9", "all"), function(bn) do.call(rbind, lapply(jb, function(pp) { d <- BDAY[[paste(pp[1], bn)]] - BDAY[[paste(pp[2], bn)]]
                         data.frame(A = pp[1], B = pp[2], score = paste("block CRPS", bn), diff = mean(d), p_boot = cbb(d)) })))))
BJ$p_boot_holm <- p.adjust(BJ$p_boot, "holm")
cat("\nblock-bootstrap p-values, joint scores (STAR vs LW / independent):\n"); print(format(BJ, digits = 3), row.names = FALSE)
saveRDS(list(DM_crps = DMm, logscore = LS, logscore_day = LSday, blocks = BS, DM_joint = DMj, boot_crps = BOOT, boot_joint = BJ, block_day = BDAY), sprintf("results_buf/eval_buf%s.rds", suf))
cat("wrote", sprintf("results_buf/eval_buf%s.rds", suf), "\n")
