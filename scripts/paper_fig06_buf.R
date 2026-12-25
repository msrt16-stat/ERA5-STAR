## paper_fig06_buf.R -- (2026-12-13, revised after review round 2, m5/N3) Fig06: spatial calibration of the one-step
## predictive variance. (a) mean z^2 in 2024 by distance to the edge of the buffered grid, drawn as two separate
## segments: the buffer ring (all cells at distance 1-12, from the capped profile of star_fe_buf.R) and the scored
## study domain (distance >= 13). (b) model one-step variance v_s = sum_j E_sj^2 q_j of the main model on the whole grid
## by distance, split into the B1 and B2 contributions, with the observed mean squared one-step error on the scored cells.
## Output: paper/Images/Fig06_calibration_edge.png, results_buf/z2_profile.rds
source(file.path("R", "star_suffstat.R")); source(file.path("R", "star_mcmc.R")); source(file.path("R", "buf_bands.R")); suf <- buf_suf()  # main analysis: BUF_K=5
F <- readRDS(sprintf("results_buf/fe_buf%s.rds", suf)); ER <- readRDS(sprintf("results_buf/fe_buf%s_errors.rds", suf)); m1 <- F$grid[["m1"]]; m2 <- F$grid[["m2"]]; L <- star_light_pr(m1, m2)
Emul2 <- function(q) as.vector((L$B2$E^2) %*% matrix(q, m2, m1) %*% t(L$B1$E^2))
cells <- ER$cells; dist_c <- F$dist[cells]; dist <- F$dist
z2 <- list(bandOLS_STAR = colMeans(ER$err$bandOLS_STAR^2) / Emul2(ER$q$bandOLS)[cells],
           bandOLS_siteAR1 = colMeans(ER$err$bandOLS_siteAR1^2) / ER$sd_site$bandOLS^2,
           bandGLS_STAR = colMeans(ER$err$bandGLS_STAR^2) / Emul2(ER$q$bandGLS)[cells])
prof_in <- sapply(z2, function(z) tapply(z, dist_c, mean)); dd_in <- as.integer(rownames(prof_in))
ring <- F$z2_edge[as.character(1:12), names(z2)]
## model variance by band (main model)
w <- (2 - L$D1) + (2 - L$D2); q <- ER$q$bandOLS
qb1 <- q * (w > 0 & w < 0.05); qb2 <- q * (w >= 0.05); qb0 <- q * (w == 0)
vs <- cbind(total = Emul2(q), B0 = Emul2(qb0), B1 = Emul2(qb1), B2 = Emul2(qb2))
vprof <- apply(vs, 2, function(v) tapply(v, dist, mean)); dv <- as.integer(rownames(vprof))
emp <- tapply(colMeans(ER$err$bandOLS_STAR^2), dist_c, mean)
saveRDS(list(d = c(1:12, dd_in), z2 = rbind(ring, prof_in), ring = ring, study = prof_in, v_model = vprof, v_emp_study = emp), sprintf("results_buf/z2_profile%s.rds", suf))
print(round(vprof[c(1, 6, 12, 18, 22, 28, nrow(vprof)), ], 3)); print(round(emp[c(1, 10, 20, 30)], 3))
m6 <- c(bandOLS_STAR = "#1b6ca8", bandOLS_siteAR1 = "#edae49", bandGLS_STAR = "#d1495b"); lab <- c("STAR, band beta (OLS)", "site AR(1), band beta (OLS)", "STAR, band beta (GLS)")
png(file.path("paper", "Images", "Fig06_calibration_edge.png"), 2200, 950, res = 200); par(mfrow = c(1, 2), mar = c(4, 4.2, 1.5, 1))
yl <- range(c(ring, prof_in))
plot(NA, xlim = c(1, max(dd_in)), ylim = yl, xlab = "Distance to the grid edge (cells)", ylab = expression("Mean " * z^2 * " (2024)"), main = "(a)", cex.main = 0.9)
for (k in names(m6)) { lines(1:12, ring[, k], col = m6[k], lwd = 1.8, lty = 3); lines(dd_in, prof_in[, k], col = m6[k], lwd = 1.8) }
abline(h = 1, lty = 2, col = "grey40"); abline(v = 12.5, lty = 3, col = "grey60")
legend("topleft", c(lab, "buffer ring (all cells)", "study domain"), col = c(m6, "grey30", "grey30"), lwd = 1.8, lty = c(1, 1, 1, 3, 1), bty = "n", cex = 0.7)
plot(NA, xlim = c(1, max(dv)), ylim = c(0, max(vprof[, "total"])), xlab = "Distance to the grid edge (cells)", ylab = "One-step variance (deg C^2)", main = "(b)", cex.main = 0.9)
lines(dv, vprof[, "total"], lwd = 2, col = "#1b6ca8"); lines(dv, vprof[, "B1"], lwd = 1.5, lty = 2, col = "#1b6ca8"); lines(dv, vprof[, "B2"], lwd = 1.5, lty = 3, col = "#1b6ca8")
points(as.integer(names(emp)), emp, pch = 16, cex = 0.5, col = "grey20"); abline(v = 12.5, lty = 3, col = "grey60")
legend("topright", c("model: total", "model: B1 modes", "model: B2 modes", "observed MSE (study domain)"), col = c(rep("#1b6ca8", 3), "grey20"),
       lwd = c(2, 1.5, 1.5, NA), lty = c(1, 2, 3, NA), pch = c(NA, NA, NA, 16), bty = "n", cex = 0.7)
dev.off()
