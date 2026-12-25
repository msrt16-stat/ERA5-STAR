## Convergence summaries in base R (coda not installable here):
## ess1: Geyer initial monotone sequence ESS; rhat: split-R-hat (Gelman et al. 2013, BDA3 sec. 11.4)
ess1 <- function(x) { n <- length(x); x <- x - mean(x); if (sum(x^2) == 0) return(NA)
  ac <- acf(x, lag.max = min(n - 1, 3000), plot = FALSE, demean = FALSE)$acf[, 1, 1]
  m <- floor((length(ac) - 1) / 2); P <- ac[2 * (0:(m - 1)) + 1] + ac[2 * (0:(m - 1)) + 2]
  k <- which(P <= 0)[1]; if (is.na(k)) k <- length(P) + 1; P <- cummin(P[seq_len(k - 1)]); n / (-1 + 2 * sum(P)) }
rhat_split <- function(M) {            # M: n x m (draws x chains)
  n <- nrow(M) %/% 2; S <- cbind(M[1:n, , drop = FALSE], M[(n + 1):(2 * n), , drop = FALSE])
  W <- mean(apply(S, 2, var)); B <- n * var(colMeans(S)); sqrt(((n - 1) / n * W + B / n) / W) }
conv_table <- function(chs, what = "theta", cols = NULL) {
  L <- lapply(chs, function(ch) ch[[what]][(ch$burn + 1):nrow(ch[[what]]), , drop = FALSE])
  if (is.null(cols)) cols <- colnames(L[[1]])
  t(sapply(cols, function(j) { M <- sapply(L, function(x) x[, j]); x <- as.vector(M)
    c(mean = mean(x), median = median(x), sd = sd(x), q025 = unname(quantile(x, .025)), q975 = unname(quantile(x, .975)),
      ess = sum(apply(M, 2, ess1)), rhat = rhat_split(M)) }))
}
