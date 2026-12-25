## =============================================================================
## star_suffstat.R -- the collapsed STAR likelihood (sigma_e^2 = 0) from per-mode sufficient statistics,
## for long series (multi-year ERA5) where the T x n x p spectral arrays do not fit in memory.
##
## With sigma_e^2 = 0 the Kalman filter of star_kernel.cpp reduces, for each spectral mode j, to the exact AR(1)
## likelihood with a stationary start: innovation a_1 with variance q/(1 - phi^2), then a_t - phi a_{t-1} with
## variance q (q = sigma_q / lambda_j), applied jointly to a_t = (y_tj, x_tj') (length p + 1).  Hence
##   slf_j = log(q / (1 - phi^2)) + (T - 1) log q,
##   Q_j   = (1/q) [ (1 + phi^2) G_j - phi^2 (a_1 a_1' + a_T a_T') - phi (H_j + H_j') ],
## with G_j = sum_{t=1}^T a_t a_t' and H_j = sum_{t=2}^T a_t a_{t-1}'.  yy, Xy and XX of the kernel are the
## (1,1), (2:, 1) and (2:, 2:) blocks of sum_j Q_j.  Derivation: expand sum_t (a_t - phi a_{t-1})(...)' and use
## sum_{t=2}^T a_{t-1} a_{t-1}' = G - a_T a_T', sum_{t=2}^T a_t a_t' = G - a_1 a_1'.  Verified against the C++
## kernel to machine precision in tests/test_suffstat.R.
## Storage per mode: the upper triangles of G and Hs = H + H' and the vectors a_1, a_T: O(n p^2) memory,
## independent of T; one likelihood evaluation costs O(n p^2).
## =============================================================================

## index pairs of the upper triangle (including the diagonal) of a d x d matrix
ut_index <- function(d) { ij <- which(upper.tri(diag(d), diag = TRUE), arr.ind = TRUE); ij[order(ij[, 2], ij[, 1]), , drop = FALSE] }
## rebuild a symmetric d x d matrix from its upper triangle u (length d(d+1)/2) in ut_index order
ut_to_sym <- function(u, d, ij = ut_index(d)) { M <- matrix(0, d, d); M[ij] <- u; M[ij[, 2:1]] <- u; M }

## separable DCT-II (orthonormal, the Neumann basis of star_prep): rows of A are sites s = (i - 1) m2 + j
## (latitude j fastest), columns are variables; returns the spectral coefficients E' A (same layout, n x k).
dct_basis <- function(m) { k <- seq_len(m); p <- 0:(m - 1); E <- outer(k, p, function(k, p) cos(pi * p * (k - 0.5) / m))
  list(E = sweep(E, 2, c(sqrt(1 / m), rep(sqrt(2 / m), m - 1)), `*`), d = 2 * cos(pi * p / m)) }
spec_transform <- function(A, B1, B2) {
  m1 <- nrow(B1$E); m2 <- nrow(B2$E); out <- matrix(0, nrow(A), ncol(A))
  for (k in seq_len(ncol(A))) out[, k] <- as.vector(crossprod(B2$E, matrix(A[, k], m2, m1)) %*% B1$E)
  out
}
inv_transform <- function(Z, B1, B2) {           # E Z: spectral -> sites
  m1 <- nrow(B1$E); m2 <- nrow(B2$E); out <- matrix(0, nrow(Z), ncol(Z))
  for (k in seq_len(ncol(Z))) out[, k] <- as.vector(B2$E %*% matrix(Z[, k], m2, m1) %*% t(B1$E))
  out
}
## the mode structure star_modes() needs, without data
star_light_pr <- function(m1, m2) {
  B1 <- dct_basis(m1); B2 <- dct_basis(m2)
  D1 <- rep(B1$d, each = m2); D2 <- rep(B2$d, times = m1)
  list(B1 = B1, B2 = B2, D1 = D1, D2 = D2, j0 = which(D1 == 2 & D2 == 2), n = m1 * m2, m1 = m1, m2 = m2)
}

## accumulator: call ss_add(acc, A_t) for t = 1..T in order (A_t: n x d matrix of one day, rows = modes or sites)
ss_new <- function(n, d) { ij <- ut_index(d)
  list(n = n, d = d, ij = ij, G = matrix(0, n, nrow(ij)), Hs = matrix(0, n, nrow(ij)), first = NULL, last = NULL, T = 0L) }
ss_add <- function(acc, A) {
  i <- acc$ij[, 1]; j <- acc$ij[, 2]
  acc$G <- acc$G + A[, i, drop = FALSE] * A[, j, drop = FALSE]
  if (!is.null(acc$last)) acc$Hs <- acc$Hs + A[, i, drop = FALSE] * acc$last[, j, drop = FALSE] + acc$last[, i, drop = FALSE] * A[, j, drop = FALSE]
  else acc$first <- A
  acc$S <- if (is.null(acc$S)) A else acc$S + A          # per-mode/per-site time sums (for per-mode means; 2026-12-10)
  acc$last <- A; acc$T <- acc$T + 1L; acc
}

## per-mode quadratic forms Q_j (upper-triangle rows, n x d(d+1)/2) and slf, for modes 'idx'
ss_quad <- function(acc, idx, lam, phi, sq) {
  q <- sq / lam; ph <- phi; i <- acc$ij[, 1]; j <- acc$ij[, 2]
  F1 <- acc$first[idx, i, drop = FALSE] * acc$first[idx, j, drop = FALSE]
  FT <- acc$last[idx, i, drop = FALSE] * acc$last[idx, j, drop = FALSE]
  Q <- ((1 + ph^2) * acc$G[idx, , drop = FALSE] - ph^2 * (F1 + FT) - ph * acc$Hs[idx, , drop = FALSE]) / q
  list(Q = Q, slf = sum(log(q / (1 - ph^2))) + (acc$T - 1) * sum(log(q)))
}
## kernel-equivalent output (slf, yy, Xy, XX) for modes idx and design columns 'cols' (1-based, of x; y is column 1)
ss_kernel <- function(acc, idx, cols, lam, phi, sq) {
  r <- ss_quad(acc, idx, lam, phi, sq); S <- ut_to_sym(colSums(r$Q), acc$d, acc$ij)
  k <- 1 + cols
  list(slf = r$slf, yy = S[1, 1], Xy = S[k, 1], XX = S[k, k, drop = FALSE])
}
## quadratic form of the combination r = a' c (e.g. c = (1, -beta) for residuals): slf and c'Qc summed over idx
ss_kernel_comb <- function(acc, idx, cvec, lam, phi, sq) {
  r <- ss_quad(acc, idx, lam, phi, sq); S <- ut_to_sym(colSums(r$Q), acc$d, acc$ij)
  list(slf = r$slf, yy = drop(crossprod(cvec, S %*% cvec)))
}
## total (all-mode or all-site) sums: G summed, as a symmetric matrix
ss_Gsum <- function(acc, rows = seq_len(acc$n)) ut_to_sym(colSums(acc$G[rows, , drop = FALSE]), acc$d, acc$ij)

## ---- seasonal (binned) innovation variance (2026-12-06) -------------------------------------------------
## Innovation variance of mode j on day t: g_{b(t)} q_j, b(t) = calendar month of day t (12 bins).  With
## e_t = a_t - phi a_{t-1} (t >= 2) the exact log-likelihood needs, per mode and bin,
##   S0_b = sum_{t in b, t>=2} a_t a_t',  S00_b = sum_{t in b, t>=2} a_{t-1} a_{t-1}',  S1s_b = sum (a_t a_{t-1}' + a_{t-1} a_t'),
## and the first day a_1 with variance g_{b(1)} q_j / (1 - phi^2):
##   Q_j = (1 - phi^2) a_1 a_1' / (g_{b1} q_j) + sum_b (S0_b - phi S1s_b + phi^2 S00_b) / (g_b q_j).
## (Equals ss_quad when all g_b = 1; checked in tests/test_suffstat.R.)  Accumulated in an environment so the
## per-bin matrices are updated in place.
ssb_new <- function(n, d, nb = 12L) { e <- new.env(); e$ij <- ut_index(d); e$n <- n; e$d <- d; e$nb <- nb
  z <- function() replicate(nb, matrix(0, n, nrow(e$ij)), simplify = FALSE)
  e$S0 <- z(); e$S00 <- z(); e$S1s <- z(); e$cnt <- integer(nb); e$first <- NULL; e$b1 <- NA_integer_; e$last <- NULL; e$T <- 0L; e }
ssb_add <- function(e, A, b) {
  i <- e$ij[, 1]; j <- e$ij[, 2]
  if (is.null(e$last)) { e$first <- A; e$b1 <- b } else {
    P <- e$last
    e$S0[[b]]  <- e$S0[[b]]  + A[, i, drop = FALSE] * A[, j, drop = FALSE]
    e$S00[[b]] <- e$S00[[b]] + P[, i, drop = FALSE] * P[, j, drop = FALSE]
    e$S1s[[b]] <- e$S1s[[b]] + A[, i, drop = FALSE] * P[, j, drop = FALSE] + P[, i, drop = FALSE] * A[, j, drop = FALSE]
    e$cnt[b] <- e$cnt[b] + 1L }
  e$last <- A; e$T <- e$T + 1L; invisible(e)
}
## summed quadratic form (symmetric d x d) and slf over modes idx, for bin factors g (length nb)
ssb_quadsum <- function(e, idx, lam, phi, sq, g) {
  q <- sq / lam; i <- e$ij[, 1]; j <- e$ij[, 2]; ph <- phi
  F1 <- e$first[idx, i, drop = FALSE] * e$first[idx, j, drop = FALSE]
  u <- drop(crossprod((1 - ph^2) / q, F1)) / g[e$b1]
  w0 <- 1 / q; w1 <- -ph / q; w2 <- ph^2 / q
  for (b in seq_len(e$nb)) if (e$cnt[b] > 0)
    u <- u + (drop(crossprod(w0, e$S0[[b]][idx, , drop = FALSE])) + drop(crossprod(w1, e$S1s[[b]][idx, , drop = FALSE])) +
              drop(crossprod(w2, e$S00[[b]][idx, , drop = FALSE]))) / g[b]
  slf <- sum(log(g[e$b1] * q / (1 - ph^2))) + sum(e$cnt * log(g)) * length(idx) + (e$T - 1) * sum(log(q))
  list(S = ut_to_sym(u, e$d, e$ij), slf = slf)
}
## faster version for several groups of modes at once (bands): one pass over each binned matrix,
## no row subsetting (weights are zero outside a group).  Returns a list of (S, slf), one per group.
ssb_quadsum_groups <- function(e, groups, lam, phi, sq, g) {
  q <- sq / lam; ph <- phi; n <- e$n; G <- length(groups)
  if (is.null(e$F1)) { i <- e$ij[, 1]; j <- e$ij[, 2]; e$F1 <- e$first[, i, drop = FALSE] * e$first[, j, drop = FALSE] }
  ind <- matrix(0, n, G); for (k in seq_len(G)) ind[groups[[k]], k] <- 1
  U <- crossprod(ind * ((1 - ph^2) / q), e$F1) / g[e$b1]
  W0 <- ind / q; W1 <- ind * (-ph / q); W2 <- ind * (ph^2 / q)
  for (b in seq_len(e$nb)) if (e$cnt[b] > 0)
    U <- U + (crossprod(W0, e$S0[[b]]) + crossprod(W1, e$S1s[[b]]) + crossprod(W2, e$S00[[b]])) / g[b]
  lapply(seq_len(G), function(k) { idx <- groups[[k]]
    list(S = ut_to_sym(U[k, ], e$d, e$ij),
         slf = sum(log(g[e$b1] * q[idx] / (1 - ph[idx]^2))) + sum(e$cnt * log(g)) * length(idx) + (e$T - 1) * sum(log(q[idx]))) })
}
