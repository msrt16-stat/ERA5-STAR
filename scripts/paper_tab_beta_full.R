## paper_tab_beta_full.R -- (2026-12-13) appendix table tab:beta_full: two-stage (within-OLS) coefficients with
## Driscoll-Kraay SE (L = 30) and joint-model ML estimates, eight meteorological covariates x seven bands (BUF_K = 5).
## Output: paper/build/tab_beta_full.tex (pasted into Paper1_v2.tex)
T <- readRDS("results_buf/se_buf_K5.rds")$table
v <- c(dewpoint_2m = "دمای نقطۀ شبنم", mslp = "فشار سطح دریا", wind_speed = "سرعت باد", cloud_cover = "پوشش ابر",
       solar_rad = "تابش خورشیدی", precip = "بارش", soil_moisture = "رطوبت خاک", snow_depth = "عمق برف")
bands <- c("B0", "B1", paste0("B2_", 1:5)); f2 <- function(x) sprintf("%.2f", x); fse <- function(x) if (x < 0.01) sprintf("%.3f", x) else sprintf("%.2f", x)
L <- c()
for (k in names(v)) { r <- T[T$var == k, ]; r <- r[match(bands, r$band), ]
  L <- c(L, paste0(v[[k]], " & ", paste(sprintf("$%s\\,(%s)$", f2(r$ols), sapply(r$dk30, fse)), collapse = " & "), "\\\\"),
            paste0(" & ", paste(sprintf("$%s$", f2(r$gls_post_median)), collapse = " & "), "\\\\[2pt]")) }
writeLines(L, "paper/build/tab_beta_full.tex"); cat(L, sep = "\n")
