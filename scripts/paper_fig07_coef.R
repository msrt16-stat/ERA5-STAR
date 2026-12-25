## paper_fig07_coef.R -- (2026-12-13) Fig07: coefficients of the eight meteorological covariates by spatial scale
## (main model, B2 in five sub-bands): two-stage (within-OLS) estimate +/- 2 Driscoll-Kraay SE (L = 30), and the
## joint-model (GLS, ML) estimate. Scale = wavelength range of the band in grid steps (2*pi/sqrt(w); 1 step = 0.25 deg).
## Output: paper/Images/Fig07_coef_by_scale.png
T <- readRDS("results_buf/se_buf_K5.rds")$table
v <- c(dewpoint_2m = "Dew point", mslp = "Mean sea-level pressure", wind_speed = "Wind speed", cloud_cover = "Cloud cover",
       solar_rad = "Solar radiation", precip = "Precipitation", soil_moisture = "Soil moisture", snow_depth = "Snow depth")
bands <- c("B0", "B1", paste0("B2_", 1:5)); cuts <- exp(seq(log(0.05), log(8), length.out = 6)); wl <- 2 * pi / sqrt(cuts)
lab <- c("domain\nmean", sprintf(">%.0f", wl[1]), sprintf("%.0f-%.0f", wl[-1], wl[-6]))
png(file.path("paper", "Images", "Fig07_coef_by_scale.png"), 2200, 1380, res = 200); par(mfrow = c(2, 4), mar = c(4.2, 3.6, 1.8, 0.6), mgp = c(2.2, 0.6, 0), oma = c(0, 0, 1.6, 0))
for (k in names(v)) { r <- T[T$var == k, ]; r <- r[match(bands, r$band), ]; x <- seq_along(bands)
  yl <- range(c(r$ols - 2 * r$dk30, r$ols + 2 * r$dk30, r$gls_post_median, 0), na.rm = TRUE)
  plot(x, r$ols, ylim = yl, xaxt = "n", pch = 16, col = "#1b6ca8", xlab = "", ylab = "deg C per SD", main = v[[k]], cex.main = 0.95)
  axis(1, x, lab, cex.axis = 0.62, padj = 0.4); mtext("wavelength (grid steps)", 1, 2.9, cex = 0.55)
  arrows(x, r$ols - 2 * r$dk30, x, r$ols + 2 * r$dk30, angle = 90, code = 3, length = 0.02, col = "#1b6ca8")
  points(x, r$gls_post_median, pch = 1, col = "#d1495b"); abline(h = 0, lty = 3, col = "grey50"); abline(v = 2.5, lty = 2, col = "grey80") }
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE); plot.new()
legend("top", c("two-stage (within-OLS) +/- 2 DK SE", "joint model (GLS)"), pch = c(16, 1), col = c("#1b6ca8", "#d1495b"), horiz = TRUE, bty = "n", cex = 0.8, inset = 0, xpd = NA)
dev.off()
