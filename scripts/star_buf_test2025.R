## star_buf_test2025.R -- (2026-12-13) second test year: DM (Bartlett HAC, L = 7/30/90, HLN factor, Holm over the
## comparisons of each L) and circular block bootstrap (30-day blocks, B = 19999) on day-level CRPS for 2025 (and, for
## the comparisons added with 2025, also for 2024), from score_years{,_K5}.rds. Same test functions as star_buf_eval.R.
## Output: results_buf/test2025.rds
nw <- function(d, L) { d <- d - mean(d); T <- length(d); g0 <- mean(d^2)
  g0 + 2 * sum(sapply(seq_len(L), function(l) (1 - l / (L + 1)) * sum(d[-(1:l)] * d[1:(T - l)]) / T)) }
dm <- function(a, b, L) { d <- a - b; T <- length(d); st <- mean(d) / sqrt(nw(d, L) / T) * sqrt((T - 1) / T)
  c(diff = mean(d), rel = mean(d) / mean(b), stat = st, p = 2 * pt(-abs(st), T - 1)) }
cbb <- function(d, blk = 30, B = 19999, seed = 1) { set.seed(seed); T <- length(d); dc <- d - mean(d); nb <- ceiling(T / blk)
  st <- replicate(B, { s0 <- sample.int(T, nb, replace = TRUE); idx <- (as.vector(outer(0:(blk - 1), s0, "+")) - 1) %% T + 1; mean(dc[idx[1:T]]) })
  (1 + sum(abs(st) >= abs(mean(d)))) / (B + 1) }
S5 <- readRDS("results_buf/score_years_K5.rds"); S1 <- readRDS("results_buf/score_years.rds")
OUT <- list()
for (y in c("2024", "2025")) {
  C <- cbind(S5[[y]]$crps_day, K1_bandOLS_STAR = S1[[y]]$crps_day[, "bandOLS_STAR"], K1_bandGLS_STAR = S1[[y]]$crps_day[, "bandGLS_STAR"])
  cmp <- list(c("bandGLS_STAR", "pooled_siteAR1"), c("bandOLS_STAR", "pooled_siteAR1"), c("bandOLS_siteAR1", "pooled_siteAR1"),
              c("bandOLS_STAR", "bandOLS_siteAR1"), c("bandGLS_STAR", "bandOLS_STAR"), c("pooled_STAR", "pooled_siteAR1"), c("bandGLS_STAR", "bandGLS_siteAR1"),
              c("bandOLS_STAR", "K1_bandOLS_STAR"), c("QD1_STAR", "bandOLS_STAR"))
  DMm <- do.call(rbind, lapply(c(7, 30, 90), function(Lb) { t <- do.call(rbind, lapply(cmp, function(pp) data.frame(A = pp[1], B = pp[2], L = Lb, t(dm(C[, pp[1]], C[, pp[2]], Lb)))))
    t$p_holm <- p.adjust(t$p, "holm"); t }))
  BOOT <- do.call(rbind, lapply(cmp, function(pp) data.frame(A = pp[1], B = pp[2], rel = mean(C[, pp[1]] - C[, pp[2]]) / mean(C[, pp[2]]), p_boot = cbb(C[, pp[1]] - C[, pp[2]]))))
  BOOT$p_boot_holm <- p.adjust(BOOT$p_boot, "holm")
  cat("\n====", y, "DM (diff < 0: A better)\n"); print(format(DMm, digits = 3), row.names = FALSE); cat("bootstrap:\n"); print(format(BOOT, digits = 3), row.names = FALSE)
  OUT[[y]] <- list(DM = DMm, boot = BOOT) }
saveRDS(OUT, "results_buf/test2025.rds")
