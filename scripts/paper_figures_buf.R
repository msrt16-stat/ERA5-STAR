## paper_figures_buf.R -- (2026-12-13) figures and derived numbers of Section 3 for the buffered-domain analysis.
## Fig02 and Fig03 (study-domain description) are unchanged and come from paper_figures.R.
## Output: paper/Images/Fig01, Fig04, Fig05, Fig06 (*.png) and results_buf/numbers_buf.rds. Base R graphics only.
source(file.path("R", "star_suffstat.R")); source(file.path("R", "star_mcmc.R"))
out <- file.path("paper", "Images"); num <- list()
F <- readRDS("results_buf/fe_buf.rds"); m1 <- F$grid[["m1"]]; m2 <- F$grid[["m2"]]; n <- m1 * m2
## ---- Fig01: training-mean temperature on the buffered grid, study domain outlined ----
site_sum <- 0; nday <- 0
for (y in 2019:2023) { d <- as.data.frame(readRDS(file.path("data", sprintf("era5_buf15_%d_daily_h24.rds", y)))); d <- d[order(d$date, d$x, d$y), ]
  site_sum <- site_sum + colSums(matrix(d$temp_C, ncol = n, byrow = TRUE)); nday <- nday + length(unique(d$date))
  if (y == 2019) first <- d[seq_len(n), c("x", "y")]; rm(d); invisible(gc()) }
site_mean <- site_sum / nday; num$site_mean_range_buf <- range(site_mean)
lon <- sort(unique(first$x)); lat <- sort(unique(first$y)); Z <- matrix(site_mean, nrow = m1, byrow = TRUE)
png(file.path(out, "Fig01_mean_temperature_2019_2023.png"), 1800, 1350, res = 200)
par(mar = c(4, 4, 1, 5)); pal <- hcl.colors(64, "YlOrRd", rev = TRUE)
image(lon, lat, Z, col = pal, xlab = "Longitude (deg E)", ylab = "Latitude (deg N)", useRaster = TRUE)
contour(lon, lat, Z, add = TRUE, col = "grey30", lwd = 0.6, labcex = 0.6)
rect(5 - 0.125, 42 - 0.125, 25 + 0.125, 55 + 0.125, border = "black", lwd = 2.2, lty = 2)
zr <- range(Z); yy <- seq(zr[1], zr[2], length.out = 65)
par(new = TRUE, mar = c(4, 0, 1, 1.5), fig = c(0.92, 0.96, 0.1, 0.9)); image(1, yy[-1], t(seq_along(pal)), col = pal, axes = FALSE, xlab = "", ylab = "")
axis(4, las = 1, cex.axis = 0.8); mtext("deg C", 3, 0.2, cex = 0.8); dev.off()
## ---- Fig04: trace plots of the band-GLS (Bayesian) chains, after burn-in ----
ch <- lapply(1:4, function(k) readRDS(file.path("results_buf", sprintf("chain_%d.rds", k))))
pars <- c("b100", "b010", "b110", "b001", "b011", "b101", "b111", "phi0", "sigma_q", "kappa1")
labs <- c(expression(psi["100"]), expression(psi["010"]), expression(psi["110"]), expression(psi["001"]), expression(psi["011"]),
          expression(psi["101"]), expression(psi["111"]), expression(phi[0]), expression(sigma[q]^2), expression(kappa[1]))
cols <- c("#1b6ca8", "#d1495b", "#2e8b57", "#edae49")
png(file.path(out, "Fig04_traces_multiyear.png"), 2000, 1800, res = 200); par(mfrow = c(5, 2), mar = c(2, 4.2, 0.6, 0.6))
for (i in seq_along(pars)) { b <- ch[[1]]$burn; X <- sapply(ch, function(z) z$draws[(b + 1):nrow(z$draws), pars[i]])
  matplot(seq_len(nrow(X)), X, type = "l", lty = 1, col = cols, lwd = 0.4, ylab = labs[i], xlab = "") }
dev.off(); num$chain_minutes <- sapply(ch, `[[`, "minutes")
## ---- Fig05: monthly CRPS 2024 on the study domain ----
source(file.path("R", "buf_bands.R")); M <- readRDS(sprintf("results_buf/fe_buf%s.rds", buf_suf()))$by_month  # main analysis: BUF_K=5
mc <- c(bandOLS_STAR = "#1b6ca8", bandOLS_siteAR1 = "#edae49", bandGLS_STAR = "#d1495b", pooled_siteAR1 = "#2e8b57")
nm <- c(bandOLS_STAR = "STAR, band beta (OLS) - main model", bandOLS_siteAR1 = "site AR(1), band beta (OLS)",
        bandGLS_STAR = "STAR, band beta (GLS, joint likelihood)", pooled_siteAR1 = "site AR(1), common beta")
pc <- c(16, 18, 17, 15)
png(file.path(out, "Fig05_monthly_crps_2024.png"), 1800, 1000, res = 200); par(mar = c(4, 4, 1, 1))
matplot(1:12, M[, names(mc)], type = "b", pch = pc, lty = 1, col = mc, xaxt = "n", xlab = "Month (2024)", ylab = "Mean CRPS (deg C)")
axis(1, 1:12, month.abb); legend("topright", nm[names(mc)], col = mc, pch = pc, lty = 1, bty = "n", cex = 0.8); dev.off()
## Fig06 is drawn by scripts/paper_fig06_buf.R
## ---- numbers: eigenvalue ranges at the posterior medians of the main model ----
R <- readRDS("results_buf/reschain.rds"); ps <- R$psi[, "median"]; L <- star_light_pr(m1, m2)
lam <- 1 + ps[["b100"]] * L$D2 + ps[["b010"]] * L$D1 + ps[["b110"]] * L$D1 * L$D2
phi <- ps[["b001"]] + ps[["b101"]] * L$D2 + ps[["b011"]] * L$D1 + ps[["b111"]] * L$D1 * L$D2
num$lam_range_nonj0 <- range(lam[-L$j0]); num$phi_range_nonj0 <- range(phi[-L$j0])
num$sep_check <- c(b110 = ps[["b110"]], prod = ps[["b100"]] * ps[["b010"]])
num$n_B1 <- sum((2 - L$D1) + (2 - L$D2) > 0 & (2 - L$D1) + (2 - L$D2) < 0.05)
saveRDS(num, "results_buf/numbers_buf.rds"); str(num)
