## cbb_size_sim.R -- (2026-12-13; adopted from the round-3 independent review, chk_boot.R) empirical size at nominal 5% of
## the paper's circular block bootstrap (30-day blocks, non-studentised) and of DM with L = 30 / 90, for T = 366 and AR(1)
## loss differentials. Output: results_buf/cbb_size.rds
nw <- function(d, L) { d <- d - mean(d); T <- length(d); g0 <- mean(d^2)
  g0 + 2 * sum(sapply(seq_len(L), function(l) (1 - l / (L + 1)) * sum(d[-(1:l)] * d[1:(T - l)]) / T)) }
dm <- function(d, L) { T <- length(d); st <- mean(d) / sqrt(nw(d, L) / T) * sqrt((T - 1) / T); c(stat = st, p = 2 * pt(-abs(st), T - 1)) }
cbb <- function(d, blk = 30, B = 19999, seed = 1) { set.seed(seed); T <- length(d); dc <- d - mean(d); nb <- ceiling(T / blk)
  st <- replicate(B, { s0 <- sample.int(T, nb, replace = TRUE); idx <- (as.vector(outer(0:(blk - 1), s0, "+")) - 1) %% T + 1; mean(dc[idx[1:T]]) })
  (1 + sum(abs(st) >= abs(mean(d)))) / (B + 1) }
## size simulation: AR(1) loss differentials and AR(1)+annual cycle (zero mean over the year is NOT imposed: cycle phase random)
set.seed(11); T <- 366; R <- 1000; B <- 999
fastcbb <- function(d, blk = 30, B = 999) { T <- length(d); dc <- d - mean(d); nb <- ceiling(T / blk)
  S0 <- matrix(sample.int(T, nb * B, replace = TRUE), nb, B); cs <- c(0, cumsum(c(dc, dc)))   # circular block sums via cumsum
  bs <- matrix(cs[S0 + blk] - cs[S0], nb, B)                                  # nb*blk = 390 > T: truncate below
  ## exact truncation: last block partially used
  lastlen <- T - (nb - 1) * blk; tot <- colSums(bs[-nb, , drop = FALSE]) + (cs[S0[nb, ] + lastlen] - cs[S0[nb, ]])
  st <- tot / T; (1 + sum(abs(st) >= abs(mean(d)))) / (B + 1) }
SZ <- round(t(sapply(list(ar0 = 0, ar0.5 = 0.5, ar0.8 = 0.8, ar0.9 = 0.9), function(r) {
  m <- replicate(R, { e <- as.numeric(arima.sim(list(ar = r), T)); c(cbb = fastcbb(e) < 0.05, dm30 = unname(dm(e, 30)[2] < 0.05), dm90 = unname(dm(e, 90)[2] < 0.05)) }); rowMeans(m) })), 3); print(SZ); saveRDS(SZ, "results_buf/cbb_size.rds")
