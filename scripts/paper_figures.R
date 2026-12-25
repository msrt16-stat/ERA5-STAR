## paper_figures.R -- figures and descriptive numbers for Section 3 of Paper1_v2 (2026-12-08).
## Output: paper/Images/Fig*.png and results_paper/numbers.rds. Base R graphics only.
source(file.path("R", "era5_design.R")); source(file.path("R", "star_suffstat.R"))
dir.create("results_paper", showWarnings = FALSE); out <- file.path("paper", "Images"); num <- list()
yrs <- 2019:2024; m1 <- 81; m2 <- 53; n <- m1 * m2
## ---- daily spatial means, site means (training), correlations ----
dm <- list(); site_sum <- 0; nday <- 0; cs <- NULL
for (y in yrs) {
  d <- readRDS(file.path("data", sprintf("era5_europe_%d_daily_h24.rds", y))); d <- as.data.frame(d)
  d <- d[order(d$date, d$x, d$y), ]
  dd <- tapply(d$temp_C, d$date, function(v) c(mean(v), sd(v))); dm[[as.character(y)]] <- data.frame(date = as.Date(names(dd)), m = sapply(dd, `[`, 1), s = sapply(dd, `[`, 2))
  if (y <= 2023) {
    nd <- length(unique(d$date)); site_sum <- site_sum + colSums(matrix(d$temp_C, ncol = n, byrow = TRUE)); nday <- nday + nd
    v <- data.frame(temp = d$temp_C, dewpoint = d[["2m_dewpoint_temperature"]], mslp = d$mean_sea_level_pressure,
                    sp = d$surface_pressure, wind = sqrt(d[["10m_u_component_of_wind"]]^2 + d[["10m_v_component_of_wind"]]^2),
                    cloud = d$total_cloud_cover, solar = d$surface_solar_radiation_downwards, precip = d$total_precipitation,
                    soil = d$volumetric_soil_water_layer_1, snow = d$snow_depth, elev = d$elevation_m, lsm = d$land_sea_mask)
    M <- as.matrix(v); cs <- if (is.null(cs)) list(n = nrow(M), s = colSums(M), ss = crossprod(M)) else
      list(n = cs$n + nrow(M), s = cs$s + colSums(M), ss = cs$ss + crossprod(M))
    if (y == 2019) { first <- d[seq_len(n), c("x", "y")] }
  }
  rm(d); gc()
}
mu <- cs$s / cs$n; C <- (cs$ss - cs$n * outer(mu, mu)) / (cs$n - 1); R <- cov2cor(C)
num$cor <- R
Rx <- R[-1, -1]; vif <- diag(solve(Rx)); num$vif_with_sp <- vif
Rx2 <- Rx[rownames(Rx) != "sp", colnames(Rx) != "sp"]; num$vif_no_sp <- diag(solve(Rx2))
DM <- do.call(rbind, dm); num$daily_mean_range <- range(DM$m)
site_mean <- site_sum / nday; num$site_mean_range <- range(site_mean)

## Fig01: mean temperature map (training years)
png(file.path(out, "Fig01_mean_temperature_2019_2023.png"), 1800, 1150, res = 200)
par(mar = c(4, 4, 1, 5)); lon <- sort(unique(first$x)); lat <- sort(unique(first$y))
Z <- matrix(site_mean, nrow = m1, byrow = TRUE)          # rows = longitude, cols = latitude
pal <- hcl.colors(64, "YlOrRd", rev = TRUE)
image(lon, lat, Z, col = pal, xlab = "Longitude (deg E)", ylab = "Latitude (deg N)", useRaster = TRUE)
contour(lon, lat, Z, add = TRUE, col = "grey30", lwd = 0.6, labcex = 0.6)
zr <- range(Z); yy <- seq(zr[1], zr[2], length.out = 65)
par(new = TRUE, mar = c(4, 0, 1, 1.5), fig = c(0.92, 0.96, 0.1, 0.9)); image(1, yy[-1], t(seq_along(pal)), col = pal, axes = FALSE, xlab = "", ylab = "")
axis(4, las = 1, cex.axis = 0.8); mtext("deg C", 3, 0.2, cex = 0.8); dev.off()

## Fig02: daily spatial mean +- 1 spatial SD, 2019-2024
png(file.path(out, "Fig02_daily_spatial_mean_2019_2024.png"), 2000, 900, res = 200)
par(mar = c(4, 4, 1, 1)); plot(DM$date, DM$m, type = "n", ylim = range(DM$m - DM$s, DM$m + DM$s), xlab = "", ylab = "Temperature (deg C)")
polygon(c(DM$date, rev(DM$date)), c(DM$m - DM$s, rev(DM$m + DM$s)), col = "grey85", border = NA)
lines(DM$date, DM$m, lwd = 0.8, col = "grey15"); abline(v = as.Date("2024-01-01"), lty = 2, col = "firebrick")
text(as.Date("2024-01-01"), max(DM$m + DM$s), "test year", pos = 4, cex = 0.8, col = "firebrick"); dev.off()

## Fig03: correlation matrix
png(file.path(out, "Fig03_predictor_correlation_2019_2023.png"), 1500, 1400, res = 200)
k <- ncol(R); par(mar = c(5, 5, 1, 1)); pal2 <- hcl.colors(41, "Blue-Red 3")
image(1:k, 1:k, R[, k:1], col = pal2, zlim = c(-1, 1), axes = FALSE, xlab = "", ylab = "")
axis(1, 1:k, colnames(R), las = 2, cex.axis = 0.75); axis(2, 1:k, rev(colnames(R)), las = 1, cex.axis = 0.75)
for (i in 1:k) for (j in 1:k) text(i, k + 1 - j, sprintf("%.2f", R[i, j]), cex = 0.5, col = ifelse(abs(R[i, j]) > 0.6, "white", "black"))
dev.off()

## Fig04: trace plots, 4 chains after burn-in
ch <- lapply(1:4, function(k) readRDS(file.path("results_my", sprintf("chain_cspl8_band_20000_%d.rds", k))))
pars <- c("b100", "b010", "b110", "b001", "b011", "b101", "b111", "phi0", "sigma_q", "kappa1")
labs <- c(expression(psi["100"]), expression(psi["010"]), expression(psi["110"]), expression(psi["001"]), expression(psi["011"]),
          expression(psi["101"]), expression(psi["111"]), expression(phi[0]), expression(sigma[q]^2), expression(kappa[1]))
cols <- c("#1b6ca8", "#d1495b", "#2e8b57", "#edae49")
png(file.path(out, "Fig04_traces_multiyear.png"), 2000, 1800, res = 200); par(mfrow = c(5, 2), mar = c(2, 4.2, 0.6, 0.6))
for (i in seq_along(pars)) { b <- ch[[1]]$burn; X <- sapply(ch, function(z) z$draws[(b + 1):nrow(z$draws), pars[i]])
  matplot(seq_len(nrow(X)), X, type = "l", lty = 1, col = cols, lwd = 0.4, ylab = labs[i], xlab = "") }
dev.off()

## Fig05: monthly CRPS, 2024 (incl. the band-OLS + site AR(1) cell of star_my_intermediate.R)
M <- readRDS(file.path("results_my", "intermediate.rds"))$by_month
png(file.path(out, "Fig05_monthly_crps_2024.png"), 1800, 1000, res = 200); par(mar = c(4, 4, 1, 1))
mc <- c(bandGLS_STAR = "#1b6ca8", bandOLS_siteAR1 = "#edae49", OLS_STAR = "#d1495b", OLS_siteAR1 = "#2e8b57")
nm <- c(bandGLS_STAR = "STAR, band beta (proposed)", bandOLS_siteAR1 = "site AR(1), band beta (OLS)", OLS_STAR = "STAR, RSR", OLS_siteAR1 = "site AR(1), fixed beta")
pc <- c(16, 18, 17, 15)
matplot(1:12, M[, names(mc)], type = "b", pch = pc, lty = 1, col = mc, xaxt = "n", xlab = "Month (2024)", ylab = "Mean CRPS (deg C)")
axis(1, 1:12, month.abb); legend("topright", nm[names(mc)], col = mc, pch = pc, lty = 1, bty = "n", cex = 0.8); dev.off()

## eigenvalue summaries at the posterior medians
S <- readRDS(file.path("results_my", "chain_summary_cspl8_20000.rds")); ps <- S$psi[, "median"]
L <- star_light_pr(m1, m2); lam <- 1 + ps[["b100"]] * L$D2 + ps[["b010"]] * L$D1 + ps[["b110"]] * L$D1 * L$D2
phi <- ps[["b001"]] + ps[["b101"]] * L$D2 + ps[["b011"]] * L$D1 + ps[["b111"]] * L$D1 * L$D2
num$lam_range_nonj0 <- range(lam[-L$j0]); num$phi_range_nonj0 <- range(phi[-L$j0])
num$sep_check <- c(b110 = ps[["b110"]], prod = ps[["b100"]] * ps[["b010"]])
saveRDS(num, file.path("results_paper", "numbers.rds")); print(num[c("vif_with_sp", "vif_no_sp", "daily_mean_range", "site_mean_range", "lam_range_nonj0", "phi_range_nonj0", "sep_check")])
print(round(R, 2))
