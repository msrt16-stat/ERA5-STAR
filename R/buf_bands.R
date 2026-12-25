## buf_bands.R -- (2026-12-13) frequency bands of Paper1_v2: B0 (constant mode), B1 (0 < w < 0.05) and B2 (w >= 0.05),
## with B2 optionally split into K sub-bands of equal width in log w between 0.05 and 8. w = (2-d1) + (2-d2).
## The suffix convention of the result files: "" for K = 1, "_K<K>" otherwise; scripts read K from the environment
## variable BUF_K (default 1).
buf_K <- function() as.integer(Sys.getenv("BUF_K", "1"))
buf_suf <- function(K = buf_K()) if (K > 1) sprintf("_K%d", K) else ""
buf_bands <- function(L, K = buf_K(), cut = 0.05) {
  w <- (2 - L$D1) + (2 - L$D2); b2 <- which(w >= cut)
  if (K == 1) return(list(B0 = L$j0, B1 = which(w > 0 & w < cut), B2 = b2))
  cuts <- exp(seq(log(cut), log(8), length.out = K + 1)); g2 <- cut(w[b2], cuts, include.lowest = TRUE, labels = FALSE)
  c(list(B0 = L$j0, B1 = which(w > 0 & w < cut)), setNames(lapply(seq_len(K), function(k) b2[g2 == k]), paste0("B2_", seq_len(K)))) }
