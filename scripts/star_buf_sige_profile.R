## star_buf_sige_profile.R -- (2026-12-12) profile of the log-likelihood in sigma_e^2 with the STAR parameters fixed at
## their sigma_e^2 = 0 ML estimate (main model, buffered domain). Usage: Rscript scripts/run_buf15.R scripts/star_buf_sige_profile.R
## Output printed (saved as results_buf/sige_prof.log).
src <- readLines("scripts/star_buf_sige.R"); i <- grep("^th0 <- ", src); eval(parse(text = src[1:i]))
f <- function(ls) ll_kf(c(th0, ls)); ll0 <- ll_kf(th0)
o <- optimize(f, c(-14, -1), maximum = TRUE, tol = 1e-3)
cat(sprintf("profile (STAR parameters fixed at sigma_e^2 = 0 MLE): best sigma_e^2 = %.4g, loglik gain %.2f\n", exp(o$maximum), o$objective - ll0))
for (ls in c(-12, -9, -7, -5)) cat(sprintf("  log se2 %d: gain %.2f\n", ls, f(ls) - ll0))
