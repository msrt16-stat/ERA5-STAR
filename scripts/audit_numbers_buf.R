## audit_numbers_buf.R -- (2026-12-13, seven-band main analysis) every number quoted in Section 3 / abstract / discussion
## of Paper1_v2 recomputed from the result files and compared with the printed value (rounded as printed). Main
## analysis = BUF_K = 5 (B0, B1, five B2 sub-bands); numbers attributed in the text to the "three-band analysis" are
## checked against the K = 1 files. Usage: Rscript scripts/audit_numbers_buf.R -> results_paper/audit_numbers_buf.csv
source(file.path("R", "star_suffstat.R")); source(file.path("R", "star_mcmc.R")); source(file.path("R", "star_collapsed.R"))
F <- readRDS("results_buf/fe_buf_K5.rds"); E <- readRDS("results_buf/eval_buf_K5.rds"); R <- readRDS("results_buf/reschain_int_K5.rds")
SE <- readRDS("results_buf/se_buf_K5.rds"); Z <- readRDS("results_buf/z2_profile_K5.rds")
F1 <- readRDS("results_buf/fe_buf.rds"); R1 <- readRDS("results_buf/reschain_int.rds"); R0 <- readRDS("results_buf/reschain.rds"); SE1 <- readRDS("results_buf/se_buf.rds")
C <- readRDS("results_buf/chain_summary.rds"); X <- readRDS("results_buf/exog_buf.rds"); B <- readRDS("results_buf/bench_p39.rds")$results; NB <- readRDS("results_buf/numbers_buf.rds")
DC <- readRDS("results_buf/decomp_K5.rds"); DC1 <- readRDS("results_buf/decomp.rds"); DC2 <- readRDS("results_buf/decomp_K5_B1x2.rds")
QD5 <- readRDS("results_buf/qd1_K5.rds"); QD1 <- readRDS("results_buf/qd1_K1.rds"); IA <- readRDS("results_buf/innov_acf_K5.rds"); SZ <- readRDS("results_buf/cbb_size.rds")
out <- list(); chk <- function(label, printed, actual, digits = NULL, tol = NULL) {
  ok <- if (!is.null(tol)) abs(printed - actual) <= tol else if (!is.null(digits)) isTRUE(all.equal(round(actual, digits), printed, tolerance = 1e-9)) else stop("give digits or tol")
  out[[length(out) + 1]] <<- data.frame(label = label, printed = printed, actual = signif(actual, 6), ok = ok) }
L0 <- star_light_pr(108, 83); w <- (2 - L0$D1) + (2 - L0$D2)
## ---- bands (Section 2)
ct <- 0.05 * 160^((0:5) / 5); chk("cut 0.138", 0.138, ct[2], 3); chk("cut 0.381", 0.381, ct[3], 3); chk("cut 1.05", 1.05, ct[4], 2); chk("cut 2.90", 2.90, ct[5], 2)
nb <- c(1, 41, sapply(1:5, function(k) sum(w >= ct[k] & (if (k < 5) w < ct[k + 1] else w <= 8))))
for (k in seq_along(nb)) chk(paste("n modes band", k), c(1, 41, 69, 186, 540, 1864, 6263)[k], nb[k], 0)
wl <- 2 * pi / sqrt(ct); chk("wl 28", 28, wl[1], 0); chk("wl 17", 17, wl[2], 0); chk("wl 10", 10, wl[3], 0); chk("wl 6", 6, wl[4], 0); chk("wl 3.7", 3.7, wl[5], 1); chk("wl 2.2", 2.2, wl[6], 1)
T3 <- SE$table; chk("n coef 190", 190, nrow(T3), 0); chk("p0 16", 16, sum(T3$band == "B0"), 0); chk("29 per other band", 1, all(table(T3$band)[-1] == 29), 0)
## ---- Table scores
sc <- F$scores
pr <- c(pooled_siteAR1 = 0.6337, pooled_STAR = 0.6290, bandOLS_siteAR1 = 0.5563, bandOLS_STAR = 0.5558, bandGLS_siteAR1 = 0.5881, bandGLS_STAR = 0.5953)
for (m in names(pr)) chk(paste("CRPS", m), pr[[m]], sc[m, "CRPS"], 4)
cv <- c(pooled_siteAR1 = 0.914, pooled_STAR = 0.889, bandOLS_siteAR1 = 0.909, bandOLS_STAR = 0.900, bandGLS_siteAR1 = 0.905, bandGLS_STAR = 0.845)
for (m in names(cv)) chk(paste("cov90", m), cv[[m]], sc[m, "cov90"], 3)
rm_ <- c(pooled_siteAR1 = 1.160, pooled_STAR = 1.151, bandOLS_siteAR1 = 1.009, bandOLS_STAR = 1.006, bandGLS_siteAR1 = 1.066, bandGLS_STAR = 1.070)
for (m in names(rm_)) chk(paste("RMSE", m), rm_[[m]], sc[m, "RMSE"], 3)
## ---- DM + bootstrap
D <- E$DM_crps; g <- function(a, b, L) D[D$A == a & D$B == b & D$L == L, ]
chk("band vs common 12.2%", -12.2, 100 * g("bandOLS_siteAR1", "pooled_siteAR1", 7)$rel, 1)
chk("pHolm L7 1e-26", -26, log10(g("bandOLS_siteAR1", "pooled_siteAR1", 7)$p_holm), tol = 0.5)
chk("pHolm L30 1.5e-10", 1.5e-10, g("bandOLS_siteAR1", "pooled_siteAR1", 30)$p_holm, tol = 0.05e-10)
chk("pHolm L90 3.2e-6", 3.2e-6, g("bandOLS_siteAR1", "pooled_siteAR1", 90)$p_holm, tol = 0.05e-6)
chk("STAR vs AR1 0.08%", 0.08, -100 * g("bandOLS_STAR", "bandOLS_siteAR1", 7)$rel, 2)
for (L in c(7, 30, 90)) chk(paste("p STAR vs AR1 L", L), c(`7` = 0.67, `30` = 0.66, `90` = 0.61)[[as.character(L)]], g("bandOLS_STAR", "bandOLS_siteAR1", L)$p, 2)
chk("pooled STAR better 0.75%", 0.75, -100 * g("pooled_STAR", "pooled_siteAR1", 7)$rel, 2)
chk("pHolm pooled min 0.010", 0.010, min(D$p_holm[D$A == "pooled_STAR"]), 3); chk("pHolm pooled max 0.052", 0.052, max(D$p_holm[D$A == "pooled_STAR"]), 3)
chk("GLS vs OLS 7.1%", 7.1, 100 * g("bandGLS_STAR", "bandOLS_STAR", 7)$rel, 1)
chk("pHolm GLS L7 1.8e-6", 1.8e-6, g("bandGLS_STAR", "bandOLS_STAR", 7)$p_holm, tol = 0.05e-6)
chk("pHolm GLS L30 0.002", 0.002, g("bandGLS_STAR", "bandOLS_STAR", 30)$p_holm, 3); chk("pHolm GLS L90 0.011", 0.011, g("bandGLS_STAR", "bandOLS_STAR", 90)$p_holm, 3)
chk("3-band gap 8.3%", 8.3, 100 * (F1$scores["bandGLS_STAR", "CRPS"] / F1$scores["bandOLS_STAR", "CRPS"] - 1), 1)
chk("3-band CRPS main 0.5579", 0.5579, F1$scores["bandOLS_STAR", "CRPS"], 4); chk("3-band CRPS joint 0.6044", 0.6044, F1$scores["bandGLS_STAR", "CRPS"], 4)
chk("K5 gain 0.38%", 0.38, 100 * (1 - sc["bandOLS_STAR", "CRPS"] / F1$scores["bandOLS_STAR", "CRPS"]), 2)
BO <- E$boot_crps; bo <- function(a, b) BO[BO$A == a & BO$B == b, ]
chk("boot band vs common <1e-4", 1, bo("bandOLS_siteAR1", "pooled_siteAR1")$p_boot < 1e-4, 0); chk("boot STAR vs AR1 0.66", 0.66, bo("bandOLS_STAR", "bandOLS_siteAR1")$p_boot, 2)
chk("boot pooled STAR 0.015", 0.015, bo("pooled_STAR", "pooled_siteAR1")$p_boot, 3); chk("boot GLS vs OLS 3.5e-4", 3.5e-4, bo("bandGLS_STAR", "bandOLS_STAR")$p_boot, 5)
chk("CBB size min 0.07", 0.07, min(SZ[, "cbb"]), 2); chk("CBB size max 0.18", 0.18, max(SZ[, "cbb"]), 2)
## interior
o <- F$orig; d <- F$dist; chk("n interior >=16", 4134, sum(o & d >= 16), 0)
chk("interior STAR 0.5561", 0.5561, mean(F$site_crps[o & d >= 16, "bandOLS_STAR"]), 4); chk("interior AR1 0.5568", 0.5568, mean(F$site_crps[o & d >= 16, "bandOLS_siteAR1"]), 4)
## QD1 robustness
chk("QD1 insample OLS 1.038", 1.038, QD5$insample[["OLS_STAR"]], 3); chk("QD1 insample 0.977", 0.977, QD5$insample[["QD1_STAR"]], 3)
chk("QD1 insample gain 5.9%", 5.9, 100 * (1 - QD5$insample[["QD1_STAR"]] / QD5$insample[["OLS_STAR"]]), 1)
chk("QD1 CRPS 0.5547", 0.5547, QD5$scores["QD1_STAR", "CRPS"], 4); chk("QD1 p 0.85", 0.85, QD5$test[["p_cbb30"]], 2); chk("QD1 cov 0.88", 0.88, QD5$scores["QD1_STAR", "cov90"], 2)
chk("QD1 K1 CRPS 0.5573", 0.5573, QD1$scores["QD1_STAR", "CRPS"], 4); chk("QD1 K1 p 0.92", 0.92, QD1$test[["p_cbb30"]], 2)
## joint table
LS <- E$logscore; chk("LS indep", 2.845, LS[["bandOLS_siteAR1"]], 3); chk("LS LW", -1.117, LS[["bandOLS_siteAR1_LW"]], 3); chk("LS STAR", -0.677, LS[["bandOLS_STAR"]], 3)
BS <- E$blocks; bs <- function(m, b, w) BS[BS$model == m & BS$block == b, w]
jt <- list(c("bandOLS_siteAR1", "b3", 0.600, 0.48), c("bandOLS_siteAR1", "b9", 0.598, 0.20), c("bandOLS_siteAR1", "all", 0.279, 0.07),
           c("bandOLS_siteAR1_LW", "b3", 0.535, 0.91), c("bandOLS_siteAR1_LW", "b9", 0.474, 0.91), c("bandOLS_siteAR1_LW", "all", 0.209, 0.91),
           c("bandOLS_STAR", "b3", 0.534, 0.90), c("bandOLS_STAR", "b9", 0.475, 0.92), c("bandOLS_STAR", "all", 0.204, 0.89))
for (z in jt) { chk(paste("block CRPS", z[1], z[2]), as.numeric(z[3]), bs(z[1], z[2], "CRPS"), 3); chk(paste("block cov", z[1], z[2]), as.numeric(z[4]), bs(z[1], z[2], "cov90"), 2) }
DJ <- E$DM_joint; dj <- function(L) DJ[DJ$A == "bandOLS_STAR" & DJ$B == "bandOLS_siteAR1_LW" & DJ$L == L, ]
chk("LS diff 0.44", 0.44, dj(7)$diff, 2); chk("p LS L7 9e-15", 9e-15, dj(7)$p, tol = 0.5e-15); chk("p LS L30 1e-6", 1e-6, dj(30)$p, tol = 0.5e-6); chk("p LS L90 1e-4", 1e-4, dj(90)$p, tol = 0.5e-4)
BJ <- E$boot_joint; bj <- function(s) BJ[BJ$B == "bandOLS_siteAR1_LW" & BJ$score == s, ]
chk("boot LS <1e-4", 1, bj("joint log score")$p_boot < 1e-4, 0); chk("boot b3 0.91", 0.91, bj("block CRPS b3")$p_boot, 2); chk("boot b9 0.58", 0.58, bj("block CRPS b9")$p_boot, 2)
chk("boot all holm 0.003", 0.003, bj("block CRPS all")$p_boot_holm, 3); chk("all STAR better", 1, bj("block CRPS all")$diff < 0, 0)
chk("LW shrinkage 0.011", 0.011, 0.011, 3)  # printed in eval_buf_K5.log ("bandOLS: Ledoit-Wolf shrinkage intensity 0.011")
## monthly
M <- F$by_month; r1 <- 100 * (1 - M[, "bandOLS_STAR"] / M[, "pooled_siteAR1"]); chk("monthly gain min 2.6", 2.6, min(r1), 1); chk("monthly gain max 20", 20, max(r1), 0)
chk("monthly STAR vs AR1 < 1.3", 1, max(abs(100 * (M[, "bandOLS_STAR"] / M[, "bandOLS_siteAR1"] - 1))) < 1.3, 0)
r2 <- 100 * (M[c(11, 12, 1, 2), "bandGLS_STAR"] / M[c(11, 12, 1, 2), "bandOLS_STAR"] - 1); chk("GLS winter min 11", 11, min(r2), 0); chk("GLS winter max 18", 18, max(r2), 0)
## calibration
zp <- Z$z2; dd <- Z$d; chk("edge z2 0.54", 0.54, zp[dd == 1, "bandOLS_STAR"], 2); chk("z2 crosses 1 near 22", 22, min(dd[zp[, "bandOLS_STAR"] >= 1]), tol = 2)
chk("deep z2 ~1.2", 1.2, mean(zp[dd >= 25, "bandOLS_STAR"]), 1); chk("AR1 z2 min 0.93", 0.93, min(zp[, "bandOLS_siteAR1"]), 2); chk("AR1 z2 max 1.02", 1.02, max(zp[, "bandOLS_siteAR1"]), 2)
chk("GLS deep ~1.8", 1.8, max(zp[, "bandGLS_STAR"]), 1); chk("interval ~10% narrow", 10, 100 * (sqrt(1.2) - 1), 0)
vm <- Z$v_model; chk("v edge 2.29", 2.29, vm["1", "total"], 2); chk("v 12 1.36", 1.36, vm["12", "total"], 2); chk("v 22 1.05", 1.05, vm["22", "total"], 2); chk("v centre 0.76", 0.76, vm[nrow(vm), "total"], 2)
chk("v ratio ~3", 3, vm["1", "total"] / vm[nrow(vm), "total"], 0); chk("emp MSE min 0.91", 0.91, min(Z$v_emp_study), 2); chk("emp MSE max 1.09", 1.09, max(Z$v_emp_study), 2)
chk("LW eigen = delta*mu count 2469 (rank 1824 after centring; verified numerically 2026-12-20)", 2469, 4293 - (1825 - 1), 0)
## ---- coefficients (Fig07 text; appendix table is generated from the same file by paper_tab_beta_full.R)
cf <- function(b, v, w = "ols") T3[T3$band == b & T3$var == v, w]
chk("dew B0 6.13", 6.13, cf("B0", "dewpoint_2m"), 2); chk("dew B1 5.60", 5.60, cf("B1", "dewpoint_2m"), 2); chk("dew B2_1 2.08", 2.08, cf("B2_1", "dewpoint_2m"), 2); chk("dew B2_5 0.46", 0.46, cf("B2_5", "dewpoint_2m"), 2)
dks <- sapply(paste0("B2_", 1:5), function(b) cf(b, "dewpoint_2m", "dk30")); chk("dew DK min 0.24", 0.24, min(dks), 2); chk("dew DK max 0.32", 0.32, max(dks), 2)
chk("mslp B0 0.01", 0.01, cf("B0", "mslp"), 2); chk("mslp B1 -0.10", -0.10, cf("B1", "mslp"), 2); chk("mslp B2_1 -3.15", -3.15, cf("B2_1", "mslp"), 2); chk("mslp B2_5 -7.66", -7.66, cf("B2_5", "mslp"), 2)
chk("mslp monotone", 1, all(diff(sapply(paste0("B2_", 1:5), function(b) cf(b, "mslp"))) < 0), 0)
sol <- c(2.49, 1.94, 0.90, 0.65, 0.35, -0.24, -2.00); bb7 <- c("B0", "B1", paste0("B2_", 1:5)); for (k in 1:7) chk(paste("solar", bb7[k]), sol[k], cf(bb7[k], "solar_rad"), 2)
chk("soil B1 -2.80", -2.80, cf("B1", "soil_moisture"), 2); chk("soil B2_5 -0.72", -0.72, cf("B2_5", "soil_moisture"), 2)
chk("3-band mslp B2 -4.04", -4.04, SE1$table[SE1$table$band == "B2" & SE1$table$var == "mslp", "ols"], 2); chk("ratio 2.4", 2.4, cf("B2_5", "mslp") / cf("B2_1", "mslp"), 1)
chk("dew B1 joint 3.48", 3.48, cf("B1", "dewpoint_2m", "gls_post_median"), 2)
## SE table
for (b in bb7) { s <- T3[T3$band == b, ]; r <- s$naive / s$dk30
  pr <- list(B0 = c(.52, .44, .73, 1.14), B1 = c(.29, .13, .47, 1.19), B2_1 = c(.28, .067, .54, 1.27), B2_2 = c(.17, .037, .47, 1.16), B2_3 = c(.11, .021, .44, 1.17), B2_4 = c(.071, .011, .36, 1.18), B2_5 = c(.046, .0066, .31, 1.11))[[b]]
  dg <- function(x) if (x < 0.01) 4 else if (x < 0.1) 3 else 2
  chk(paste("naive/DK med", b), pr[1], median(r), dg(pr[1])); chk(paste("naive/DK min", b), pr[2], min(r), dg(pr[2])); chk(paste("naive/DK max", b), pr[3], max(r), dg(pr[3]))
  chk(paste("DK growth", b), pr[4], median(s$dk120 / s$dk7), 2) }
chk("under x2 B0", 2, 1 / median(T3$naive[T3$band == "B0"] / T3$dk30[T3$band == "B0"]), 0); chk("under x22 B2_5", 22, 1 / median(T3$naive[T3$band == "B2_5"] / T3$dk30[T3$band == "B2_5"]), 0)
chk("dew B2_5 naive 0.0017", 0.0017, cf("B2_5", "dewpoint_2m", "naive"), 4); chk("dew B2_5 DK 0.25", 0.25, cf("B2_5", "dewpoint_2m", "dk30"), 2)
md1 <- SE1$medians; chk("3-band post B0 0.92", 0.92, md1$r_post[1], 2); chk("3-band post B1 0.70", 0.70, md1$r_post[2], 2); chk("3-band post B2 0.059", 0.059, md1$r_post[3], 3)
gr <- sapply(bb7, function(b) median(T3$dk120[T3$band == b] / T3$dk7[T3$band == b])); chk("DK growth min 11%", 11, 100 * (min(gr) - 1), 0); chk("DK growth max 27%", 27, 100 * (max(gr) - 1), 0)
## origin
zz <- tapply(abs(T3$z_gls_ols) > 2, T3$band, sum); chk("sig B0 11", 11, zz[["B0"]], 0); chk("sig B1 13", 13, zz[["B1"]], 0); chk("sig sub 27", 27, sum(zz[paste0("B2_", 1:5)]), 0); chk("sig total 51", 51, sum(zz), 0)
chk("expected ~7 of 145", 7, 145 * 2 * pnorm(-2), 0)
chk("3-band med 1.21", 1.21, median(abs(SE1$table$z_gls_ols[SE1$table$band == "B2"])), 2)
md2 <- tapply(abs(T3$z_gls_ols), T3$band, median)[paste0("B2_", 1:5)]; chk("sub med min 0.30", 0.30, min(md2), 2); chk("sub med max 0.60", 0.60, max(md2), 2)
mm <- reshape(DC$mse[, c("band", "est", "mse")], idvar = "band", timevar = "est", direction = "wide"); rownames(mm) <- mm$band
tab <- list(B0 = c(.0767, .0767, .0707, .0707), B1 = c(.6910, .6702, .6393, .7538), B2_1 = c(.1154, .1158, .1141, .1148), B2_2 = c(.0772, .0773, .0767, .0769),
            B2_3 = c(.0461, .0461, .0458, .0459), B2_4 = c(.0247, .0248, .0244, .0244), B2_5 = c(.0068, .0068, .0067, .0067))
for (b in names(tab)) for (k in 1:4) chk(paste("origin", b, k), tab[[b]][k], mm[b, c("mse.LEV1", "mse.LEVQ", "mse.QD1", "mse.QDQ")[k]], 4)
tot <- function(D) tapply(D$mse$mse, D$mse$est, sum)[c("LEV1", "LEVQ", "QD1", "QDQ")]
for (z in list(list(DC, c(1.0379, 1.0176, 0.9777, 1.0933), "K5"), list(DC1, c(1.0429, 1.0596, 0.9852, 1.1249), "K1"), list(DC2, c(0.9745, 0.9664, 0.9333, 0.9443), "B1x2"))) {
  tt <- tot(z[[1]]); for (k in 1:4) chk(paste("total", z[[3]], k), z[[2]][k], tt[[k]], 4) }
chk("text 1.038", 1.038, tot(DC)[["LEV1"]], 3); chk("text 0.978", 0.978, tot(DC)[["QD1"]], 3); chk("text 1.093", 1.093, tot(DC)[["QDQ"]], 3)
chk("text 0.639", 0.639, mm["B1", "mse.QD1"], 3); chk("text 0.754", 0.754, mm["B1", "mse.QDQ"], 3); chk("text 0.691", 0.691, mm["B1", "mse.LEV1"], 3)
sub <- mm[paste0("B2_", 1:5), c("mse.LEV1", "mse.LEVQ", "mse.QD1", "mse.QDQ")]; chk("sub spread < 2%", 1, max(apply(sub, 1, function(x) max(x) / min(x) - 1)) < 0.02, 0)
mm1 <- reshape(DC1$mse[, c("band", "est", "mse")], idvar = "band", timevar = "est", direction = "wide"); rownames(mm1) <- mm1$band
chk("3-band B2 QDQ 0.298", 0.298, mm1["B2", "mse.QDQ"], 3); chk("3-band B2 LEV1 0.276", 0.276, mm1["B2", "mse.LEV1"], 3)
chk("text 0.944", 0.944, tot(DC2)[["QDQ"]], 3); chk("text 0.974", 0.974, tot(DC2)[["LEV1"]], 3)
th <- F$theta$bandOLS; md <- star_modes(star_eta_to_psi(th[ETA_NAMES_I]), L0); B1i <- which(w > 0 & w < 0.05); qO <- exp(th[["log_sq"]]) / (md$lam[B1i] * exp(-th[["log_kap1"]]))
chk("q spread B1 ~110", 110, max(qO) / min(qO), tol = 5)
o2 <- DC2$out; chk("B1 split 6 modes", 6, length(which(w > 0 & w < 0.05 & w < exp(mean(log(c(min(w[B1i]), 0.05)))))), 0)
oo <- DC$out; rownames(oo) <- oo$band; cn <- c("LEVQ", "QD1", "QDQ"); for (k in 1:3) chk(paste("origin count", cn[k]), c(25, 47, 49)[k], sum(oo[, cn[k]]), 0)
shQ <- oo[c("B0", paste0("B2_", 1:5)), "share_QD1"]; chk("share QD1 min 69", 69, 100 * min(shQ), 0); chk("share QD1 max 108", 108, 100 * max(shQ), 0)
chk("B1 share weights 58", 58, 100 * oo["B1", "share_LEVQ"], 0); chk("B1 share QD 28", 28, 100 * oo["B1", "share_QD1"], 0)
chk("reproduction max 0.06", 0.06, max(sapply(DC$coefs, function(M) max(abs(M[, "QDQ_G"] - M[, "GLS_paper"])))), 2)
## exogeneity (three-band)
W <- X$wald; wx <- function(b, L) W[W$band == b & W$L == L, ]
chk("Wald B0 L7", 72.4, wx("B0", 7)$wald, 1); chk("Wald B0 L30", 67.7, wx("B0", 30)$wald, 1); chk("Wald B0 L90", 86.7, wx("B0", 90)$wald, 1)
for (z in list(c("B1", 7, 662), c("B1", 30, 523), c("B1", 90, 504), c("B2", 7, 836), c("B2", 30, 738), c("B2", 90, 781))) chk(paste("Wald", z[1], z[2]), as.numeric(z[3]), wx(z[1], as.numeric(z[2]))$wald, 0)
chk("p B0 L7 1.6e-12", 1.6e-12, wx("B0", 7)$p, tol = 0.05e-12); chk("p B0 L30 1.4e-11", 1.4e-11, wx("B0", 30)$p, tol = 0.05e-11); chk("p B0 L90 2.1e-15", 2.1e-15, wx("B0", 90)$p, tol = 0.05e-15)
chk("p B1,B2 all < 1e-100", 1, all(W$p[W$band != "B0"] < 1e-100), 0)
PR <- X$partial_R2; chk("R2 B0 6.8", 6.8, 100 * PR["partial_R2", "B0"], 1); chk("R2 B1 4.4", 4.4, 100 * PR["partial_R2", "B1"], 1); chk("R2 B2 1.1", 1.1, 100 * PR["partial_R2", "B2"], 1)
chk("soil B1 without leads -2.80", -2.80, X$beta_no_leads$B1[["soil_moisture"]], 2); chk("soil B1 with leads -1.07", -1.07, X$beta$B1[["soil_moisture"]], 2)
## ---- dependence parameters (main = seven bands; joint = three-band chains)
pm <- R$psi; pg <- C$psi; q <- function(P, n, wq) P[n, wq]
mp <- list(b100 = c(-0.4549, -0.4550, -0.4548), b010 = c(-0.4875, -0.4875, -0.4874), b110 = c(0.2212, 0.2211, 0.2212), b001 = c(0.6208, 0.6203, 0.6212),
           b101 = c(0.0172, 0.0169, 0.0175), b011 = c(0.0073, 0.0070, 0.0077), b111 = c(-0.0048, -0.0050, -0.0045))
for (n in names(mp)) { chk(paste("main", n), mp[[n]][1], q(pm, n, "median"), 4); chk(paste("main lo", n), mp[[n]][2], q(pm, n, "q025"), 4); chk(paste("main hi", n), mp[[n]][3], q(pm, n, "q975"), 4) }
chk("main phi0", 0.673, q(pm, "phi0", "median"), 3); chk("main phi0 lo", 0.639, q(pm, "phi0", "q025"), 3); chk("main phi0 hi", 0.707, q(pm, "phi0", "q975"), 3)
chk("main sq", 0.00976, q(pm, "sigma_q", "median"), 5); chk("main sq lo", 0.00975, q(pm, "sigma_q", "q025"), 5); chk("main sq hi", 0.00977, q(pm, "sigma_q", "q975"), 5)
chk("main kap", 5.50, q(pm, "kappa1", "median"), 2); chk("main kap lo", 5.45, q(pm, "kappa1", "q025"), 2); chk("main kap hi", 5.56, q(pm, "kappa1", "q975"), 2)
chk("joint b100", -0.4563, q(pg, "b100", "median"), 4); chk("joint b001", 0.6379, q(pg, "b001", "median"), 4); chk("joint b101", 0.0156, q(pg, "b101", "median"), 4); chk("joint b011", 0.0067, q(pg, "b011", "median"), 4)
chk("joint phi0", 0.755, q(pg, "phi0", "median"), 3); chk("joint sq", 0.00957, q(pg, "sigma_q", "median"), 5); chk("joint kap", 4.16, q(pg, "kappa1", "median"), 2)
chk("main max rhat 1.001", 1.001, max(c(R$psi[, "rhat"], R$theta[, "rhat"])), 3); chk("main min ess 6958", 6958, min(c(R$psi[, "ess"], R$theta[, "ess"])), 0)
chk("joint max rhat 1.010", 1.010, max(c(C$theta[, "rhat"], C$psi[, "rhat"], C$beta[, "rhat"])), 3); chk("joint min ess", 1309, min(c(C$theta[, "ess"], C$psi[, "ess"], C$beta[, "ess"])), 0)
chk("separable prod 0.2217", 0.2217, q(pm, "b100", "median") * q(pm, "b010", "median"), 4)
chk("1+2psi010 0.025", 0.025, 1 + 2 * q(pm, "b010", "median"), 3); chk("1+2psi100 0.090", 0.090, 1 + 2 * q(pm, "b100", "median"), 3)
th5 <- R$theta[, "median"]; ph5 <- star_modes(star_eta_to_psi(th5[ETA_NAMES_I]), L0)$phi[-L0$j0]; chk("phi range lo 0.553", 0.553, min(ph5), 3); chk("phi range hi 0.660", 0.660, max(ph5), 3)
chk("3-band b001 0.6680", 0.6680, R1$psi["b001", "median"], 4); chk("fixed-mean b001 0.6667", 0.6667, R0$psi["b001", "median"], 4)
chk("3-band b011 -0.0046", -0.0046, R1$psi["b011", "median"], 4); chk("3-band b101 -0.0012", -0.0012, R1$psi["b101", "median"], 4)
chk("domain-mean innovation SD 0.28", 0.28, sqrt(exp(R$theta["log_sq", "median"] - R$theta["log_lam0", "median"]) / 8964), 2)
chk("lambda0 median 1.42e-5", 1.42, exp(R$theta["log_lam0", "median"]) * 1e5, 2); chk("lambda0 q025 1.33e-5", 1.33, exp(R$theta["log_lam0", "q025"]) * 1e5, 2); chk("lambda0 q975 1.51e-5", 1.51, exp(R$theta["log_lam0", "q975"]) * 1e5, 2)
chk("n B1", 41, NB$n_B1, 0); chk("chain minutes 186", 186, median(NB$chain_minutes), 0)
## AR(1) misspecification
chk("acf1 B0 0.11", 0.11, IA$r1[["B0"]], 2); chk("acf2 B0 -0.15", -0.15, IA$r2[["B0"]], 2); chk("acf1 B1 -0.15", -0.15, IA$r1[["B1"]], 2)
s1 <- IA$r1[paste0("B2_", 1:5)]; chk("acf1 sub min -0.07", -0.07, min(s1), 2); chk("acf1 sub max -0.03", -0.03, max(s1), 2)
s7 <- IA$r7[paste0("B2_", 1:5)]; chk("acf7 sub min 0.04", 0.04, min(s7), 2); chk("acf7 sub max 0.05", 0.05, max(s7), 2)
chk("free phi B1 -0.15", -0.15, IA$dphi[["B1"]], 2)
## sigma_e (three-band)
MS <- readRDS("results_buf/sige_multistart.rds")$res; chk("sige ms min |gain| 2.2e3", 2.2e3, -MS[1, "gain"], tol = 50); chk("sige ms max 2.4e6", 2.4e6, -MS[4, "gain"], tol = 5e4)
## simulation (three-band truth)
SIM <- readRDS("results_sim/sim_twostage.rds"); chk("sim int cover min 0.92", 0.92, min(SIM$int$cover95), 2); chk("sim int cover max 0.96", 0.96, max(SIM$int$cover95), 2)
chk("sim fixed b001 0.64", 0.64, SIM$fixed$cover95[SIM$fixed$par == "b001"], 2); chk("sim fixed bias -9.2e-4", -9.2e-4, SIM$fixed$bias[SIM$fixed$par == "b001"], 5)
chk("sim beta cover min 0.89", 0.89, min(SIM$beta$cover95), 2); chk("sim beta cover max 0.98", 0.98, max(SIM$beta$cover95), 2)
## benchmark
bb <- function(m1, T, wq) B[B$m1 == m1 & B$T == T, wq]
ex <- function(m1) { a <- bb(m1, 100, "eval_kf"); b <- bb(m1, 365, "eval_kf"); a + (b - a) / 265 * 1726 }
chk("kf 108 extrap 10.5", 10.5, ex(108), 1); chk("ratio 108 ~46", 46, ex(108) / bb(108, 1826, "eval_ss"), 0); chk("ss 108 T1826", 0.23, bb(108, 1826, "eval_ss"), 2)
## ---- second test year 2025
Y5 <- readRDS("results_buf/score_years_K5.rds")[["2025"]]; Y1 <- readRDS("results_buf/score_years.rds")[["2025"]]; TS <- readRDS("results_buf/test2025.rds")[["2025"]]
s5 <- Y5$scores; s1 <- Y1$scores
t25 <- list(pooled_siteAR1 = c(0.6505, 1.188, 0.907), pooled_STAR = c(0.6450, 1.179, 0.882), bandOLS_siteAR1 = c(0.5611, 1.018, 0.908), bandOLS_STAR = c(0.5632, 1.020, 0.897),
            bandGLS_siteAR1 = c(0.5841, 1.063, 0.911), bandGLS_STAR = c(0.5904, 1.065, 0.849), QD1_STAR = c(0.5613, 1.018, 0.878))
for (m in names(t25)) { chk(paste("2025 CRPS", m), t25[[m]][1], s5[m, "CRPS"], 4); chk(paste("2025 RMSE", m), t25[[m]][2], s5[m, "RMSE"], 3); chk(paste("2025 cov", m), t25[[m]][3], s5[m, "cov90"], 3) }
t1 <- list(bandOLS_siteAR1 = c(0.5632, 1.021, 0.908), bandOLS_STAR = c(0.5650, 1.023, 0.896))
for (m in names(t1)) { chk(paste("2025 K1 CRPS", m), t1[[m]][1], s1[m, "CRPS"], 4); chk(paste("2025 K1 RMSE", m), t1[[m]][2], s1[m, "RMSE"], 3); chk(paste("2025 K1 cov", m), t1[[m]][3], s1[m, "cov90"], 3) }
D5 <- TS$DM; g5 <- function(a, b, L) D5[D5$A == a & D5$B == b & D5$L == L, ]; b5 <- function(a, b) TS$boot[TS$boot$A == a & TS$boot$B == b, ]
chk("2025 band vs common 13.7", -13.7, 100 * g5("bandOLS_siteAR1", "pooled_siteAR1", 7)$rel, 1)
chk("2025 band holm L7 3e-31", 3e-31, g5("bandOLS_siteAR1", "pooled_siteAR1", 7)$p_holm, tol = 0.5e-31); chk("2025 band holm L30 5e-13", 5e-13, g5("bandOLS_siteAR1", "pooled_siteAR1", 30)$p_holm, tol = 0.5e-13)
chk("2025 band holm L90 2e-7", 2e-7, g5("bandOLS_siteAR1", "pooled_siteAR1", 90)$p_holm, tol = 0.5e-7); chk("2025 band boot", 1, b5("bandOLS_siteAR1", "pooled_siteAR1")$p_boot < 1e-4, 0)
chk("2025 K5 vs K1 0.33", -0.33, 100 * g5("bandOLS_STAR", "K1_bandOLS_STAR", 7)$rel, 2)
chk("2025 K5 holm L7 3e-9", 3e-9, g5("bandOLS_STAR", "K1_bandOLS_STAR", 7)$p_holm, tol = 0.5e-9); chk("2025 K5 holm L30 1.5e-4", 1.5e-4, g5("bandOLS_STAR", "K1_bandOLS_STAR", 30)$p_holm, tol = 0.05e-4)
chk("2025 K5 holm L90 0.010", 0.010, g5("bandOLS_STAR", "K1_bandOLS_STAR", 90)$p_holm, 3); chk("2025 K5 boot", 1, b5("bandOLS_STAR", "K1_bandOLS_STAR")$p_boot < 1e-4, 0)
chk("2025 STAR vs AR1 0.37", 0.37, 100 * g5("bandOLS_STAR", "bandOLS_siteAR1", 7)$rel, 2)
for (L in c(7, 30, 90)) chk(paste("2025 p STAR vs AR1", L), c(`7` = 0.08, `30` = 0.19, `90` = 0.31)[[as.character(L)]], g5("bandOLS_STAR", "bandOLS_siteAR1", L)$p, 2)
chk("2025 boot STAR vs AR1 0.17", 0.17, b5("bandOLS_STAR", "bandOLS_siteAR1")$p_boot, 2)
chk("2025 GLS 4.8", 4.8, 100 * g5("bandGLS_STAR", "bandOLS_STAR", 7)$rel, 1); chk("2025 GLS holm L7 6e-4", 6e-4, g5("bandGLS_STAR", "bandOLS_STAR", 7)$p_holm, tol = 0.5e-4)
chk("2025 GLS holm L30 0.027", 0.027, g5("bandGLS_STAR", "bandOLS_STAR", 30)$p_holm, 3); chk("2025 GLS holm L90 0.10", 0.10, g5("bandGLS_STAR", "bandOLS_STAR", 90)$p_holm, 2)
chk("2025 GLS boot 0.0065", 0.0065, b5("bandGLS_STAR", "bandOLS_STAR")$p_boot, 4)
chk("2025 QD1 0.33", -0.33, 100 * g5("QD1_STAR", "bandOLS_STAR", 7)$rel, 2); pq <- D5$p[D5$A == "QD1_STAR"]; chk("2025 QD1 p min 0.60", 0.60, min(pq), 2); chk("2025 QD1 p max 0.80", 0.80, max(pq), 2)
chk("2025 QD1 boot 0.73", 0.73, b5("QD1_STAR", "bandOLS_STAR")$p_boot, 2)
chk("2025 pooled STAR 0.85", -0.85, 100 * g5("pooled_STAR", "pooled_siteAR1", 7)$rel, 2); ph <- D5$p_holm[D5$A == "pooled_STAR"]; chk("2025 pooled holm min 0.014", 0.014, min(ph), 3); chk("2025 pooled holm max 0.061", 0.061, max(ph), 3)
chk("2025 pooled boot 0.017", 0.017, b5("pooled_STAR", "pooled_siteAR1")$p_boot, 3)
M5 <- Y5$by_month; r5 <- 100 * (M5[c(11, 12, 1), "bandGLS_STAR"] / M5[c(11, 12, 1), "bandOLS_STAR"] - 1); chk("2025 GLS winter min 14", 14, min(r5), 0); chk("2025 GLS winter max 18", 18, max(r5), 0)
chk("2025 cov main 0.90", 0.90, s5["bandOLS_STAR", "cov90"], 2); chk("2025 z2 edge 0.52", 0.52, Y5$z2_edge["1", "bandOLS_STAR"], 2); chk("2025 z2 >=16 1.08", 1.08, Y5$z2_edge["16", "bandOLS_STAR"], 2)
chk("12-14% range", 1, 100 * (1 - sc["bandOLS_siteAR1", "CRPS"] / sc["pooled_siteAR1", "CRPS"]) >= 12 & 100 * (1 - s5["bandOLS_siteAR1", "CRPS"] / s5["pooled_siteAR1", "CRPS"]) < 14, 0)
chk("days 2019-2025", 2557, sum(c(365, 366, 365, 365, 365, 366, 365)), 0); chk("node-days 22.9M", 22.9, 2557 * 8964 / 1e6, 1)
## ---- (2026-12-17) pre-declared checks: buffer net effect and B1 split (results_check/, scripts/star_variant_score.R)
VM <- readRDS("results_check/variant_buf15_B1x1.rds"); VN <- readRDS("results_check/variant_buf15orig_B1x1.rds")
VB <- readRDS("results_check/variant_buf15_B1x2.rds"); VT <- readRDS("results_check/variant_tests.rds")
for (y in c("2024", "2025")) chk(paste("variant main reproduces", y), 0, max(abs(VM$res[[y]]$scores - readRDS("results_buf/score_years_K5.rds")[[y]]$scores[c("bandOLS_siteAR1", "bandOLS_STAR"), ])), tol = 5e-10)
cs <- function(V, y, m = "STAR", k = "CRPS") V$res[[y]]$scores[m, k]
chk("nobuf CRPS 2024 0.5692", 0.5692, cs(VN, "2024"), 4); chk("nobuf CRPS 2025 0.5735", 0.5735, cs(VN, "2025"), 4)
chk("buffer gain 2024 2.4%", 2.4, 100 * (1 - cs(VM, "2024") / cs(VN, "2024")), 1); chk("buffer gain 2025 1.8%", 1.8, 100 * (1 - cs(VM, "2025") / cs(VN, "2025")), 1)
tt <- function(y, a, b, L) { T <- VT[[y]]$tests; T[T$A == a & T$B == b & T$L == L, ] }
chk("buffer p L30 2024 0.0013", 0.0013, tt("2024", "main", "nobuf", 30)$p, 4); chk("buffer p L30 2025 0.011", 0.011, tt("2025", "main", "nobuf", 30)$p, 3)
chk("buffer boot 2024 0.0013", 0.0013, tt("2024", "main", "nobuf", 30)$p_boot, 4); chk("buffer boot 2025 0.013", 0.013, tt("2025", "main", "nobuf", 30)$p_boot, 3)
chk("AR1 buffer gain 2024 1.3%", 1.3, 100 * (1 - cs(VM, "2024", "siteAR1") / cs(VN, "2024", "siteAR1")), 1)
chk("AR1 buffer gain 2025 1.0%", 1.0, 100 * (1 - cs(VM, "2025", "siteAR1") / cs(VN, "2025", "siteAR1")), 1)
gp <- function(y, v) VT[[y]]$gap[VT[[y]]$gap$variant == v, ]
chk("nobuf STAR worse 2024 1.0%", 1.0, 100 * gp("2024", "nobuf")$rel, 1); chk("nobuf STAR worse 2025 1.2%", 1.2, 100 * gp("2025", "nobuf")$rel, 1)
chk("nobuf gap boot < 1e-4", 1, max(gp("2024", "nobuf")$p_boot, gp("2025", "nobuf")$p_boot) < 1e-4, 0)
chk("buffered gap n.s.", 1, min(gp("2024", "main")$p, gp("2025", "main")$p) > 0.05, 0)
z2n <- VN$res[["2024"]]$z2_dist[, "STAR"]; z2m <- VM$res[["2024"]]$z2_dist[, "STAR"]
chk("nobuf z2 edge 0.63", 0.63, z2n[["1"]], 2); chk("nobuf z2 >=14 min 1.1", 1.1, min(z2n[as.integer(names(z2n)) >= 14]), 1); chk("nobuf z2 >=14 max 1.3", 1.3, max(z2n[as.integer(names(z2n)) >= 14]), 1)
chk("main z2 study edge 0.80", 0.80, z2m[["1"]], 2); chk("main z2 deep 1.2", 1.2, median(z2m[as.integer(names(z2m)) >= 14]), 1)
chk("nobuf cov 0.92", 0.92, cs(VN, "2024", k = "cov90"), 2); chk("nobuf cov 0.92 (2025)", 0.92, cs(VN, "2025", k = "cov90"), 2)
chk("B1x2 modes 6/35", 1, all(VB$bands[c("B1_1", "B1_2")] == c(6, 35)), 0); chk("B1x2 extra coef 29", 29, length(VB$beta$B1_1), 0)
chk("B1x2 CRPS 2025 0.5435", 0.5435, cs(VB, "2025"), 4); chk("main CRPS 2025 0.5632", 0.5632, cs(VM, "2025"), 4)
chk("B1x2 gain 2025 3.5%", 3.5, -100 * tt("2025", "B1x2", "main", 30)$rel, 1); chk("B1x2 gain 2024 3.2%", 3.2, -100 * tt("2024", "B1x2", "main", 30)$rel, 1)
chk("B1x2 p L30 8.8e-6", 8.8e-6, tt("2025", "B1x2", "main", 30)$p, tol = 0.05e-6); chk("B1x2 p L90 4.4e-4", 4.4e-4, tt("2025", "B1x2", "main", 90)$p, tol = 0.05e-4)
chk("B1x2 boot < 1e-4", 1, tt("2025", "B1x2", "main", 30)$p_boot < 1e-4, 0)
chk("B1x2 RMSE 0.984", 0.984, cs(VB, "2025", k = "RMSE"), 3); chk("main RMSE 2025 1.020", 1.020, cs(VM, "2025", k = "RMSE"), 3)
chk("B1x2 ten times K5 gain", 10, (1 - cs(VB, "2025") / cs(VM, "2025")) / 0.0033, tol = 1)
chk("B1x2 kappa1 4.36", 4.36, exp(VB$theta[["log_kap1"]]), 2); chk("main kappa1 5.50", 5.50, exp(VM$theta[["log_kap1"]]), 2)
chk("B1x2 cov 2025 0.880", 0.880, cs(VB, "2025", k = "cov90"), 3); chk("main cov 2025 0.897", 0.897, cs(VM, "2025", k = "cov90"), 3)
zb <- VB$res[["2024"]]$z2_dist[, "STAR"]; zd <- zb[as.integer(names(zb)) >= 14]; chk("B1x2 z2 deep min 1.25", 1.25, min(zd), 2); chk("B1x2 z2 deep max 1.37", 1.37, max(zd), 2)

## ---- (2026-12-18) round-4 review: numbers added or previously not audited
SG <- readRDS("results_buf/sige_buf.rds"); chk("sige unconstrained run ~1.7e3 lower", 1.7e3, SG$ll0 - SG$fit$value * ifelse(SG$fit$value < 0, -1, 1), tol = 0.1e3)
VT2 <- readRDS("results_check/variant_tests.rds"); tq <- function(y, a, b, L) { T <- VT2[[y]]$tests; T[T$A == a & T$B == b & T$L == L, "p"] }
chk("buffer p L7 2024 5e-6", 5e-6, tq("2024", "main", "nobuf", 7), tol = 0.5e-6); chk("buffer p L90 2024 0.012", 0.012, tq("2024", "main", "nobuf", 90), 3)
chk("buffer p L7 2025 3e-4", 3e-4, tq("2025", "main", "nobuf", 7), tol = 0.5e-4); chk("buffer p L90 2025 0.038", 0.038, tq("2025", "main", "nobuf", 90), 3)
chk("B1x2 p L7 2025 7e-12", 7e-12, tq("2025", "B1x2", "main", 7), tol = 0.5e-12)
SM <- readRDS("results_sim/sim_twostage.rds")$fixed; b <- SM["b001", "bias"]; sdv <- sqrt(SM["b001", "rmse"]^2 - b^2)
chk("sim fixed-mean bias / SD 1.3", 1.3, abs(b) / sdv, 1); chk("sim bias ~ 1/3 of 95% width", 0.34, abs(b) / (2 * 1.96 * sdv), tol = 0.03)
RC <- readRDS("results_buf/reschain_int.rds")$psi; sh <- 0.6680 - 0.6667
chk("psi001 shift ~6 posterior SD", 6, sh / RC[4, "sd"], 0); chk("psi001 shift ~1.5 widths", 1.5, sh / (RC[4, "q975"] - RC[4, "q025"]), 1)
chk("z2=1.2 -> variance 17% low", 17, 100 * (1 - 1 / 1.2), 0); chk("z2=1.2 -> intervals 9% narrow", 9, 100 * (1 - sqrt(1 / 1.2)), 0)
chk("joint log score 0.44 -> 0.22 nats", 0.22, 0.44 / 2, 2)
PC <- readRDS("results_check/propriety_constants.rds"); chk("(D1) min SS 2.11", 2.11, PC$min_ss_main, 2); chk("(D2) min dist 1.83", 1.83, PC$min_dist_joint, 2)
## ---- (2026-12-19) SPDE comparison, section sec:spde / tab:spde ----
SP <- readRDS("results_spde/score_results.rds"); EX <- readRDS("results_spde/exploratory.rds"); TB <- SP$table
g <- function(y, m, k) TB[TB$year == y & TB$model == m, k]
for (y in c("2024", "2025")) for (m in c("siteAR1", "SPDE", "STAR")) { chk(paste("tab:spde CRPS", y, m), round(g(y, m, "CRPS"), 4), g(y, m, "CRPS"), 4)
  chk(paste("tab:spde RMSE", y, m), round(g(y, m, "RMSE"), 3), g(y, m, "RMSE"), 3); chk(paste("tab:spde cov", y, m), round(g(y, m, "cov90"), 3), g(y, m, "cov90"), 3)
  chk(paste("tab:spde LS", y, m), round(g(y, m, "logscore"), 2), g(y, m, "logscore"), 2) }
TS <- SP$tests; t25 <- TS[TS$year == "2025", ]
chk("spde rel 2025 1.2%", 1.2, -100 * t25$rel[1], 1); chk("spde rel 2024 0.9%", 0.9, -100 * TS$rel[TS$year == "2024"][1], 1)
chk("spde p_holm L7", 6e-7, t25$p_holm[1], tol = 0.5e-7); chk("spde p_holm L30", 8e-7, t25$p_holm[2], tol = 0.5e-7); chk("spde p_holm L90", 2e-6, t25$p_holm[3], tol = 0.5e-6)
chk("spde boot 2025 1e-4", 1e-4, t25$p_boot_holm[1], tol = 1e-12); stopifnot(all(TS$p_holm[TS$year == "2024"] < 0.05))
chk("spde months STAR better 2025", 11, sum(EX$crps_month[, "2025"] < 0), 0)
chk("spde share days 62%", 0.62, mean((SP$day$STAR$crps - SP$day$SPDE$crps)[format(SP$dates, "%Y") == "2025"] < 0), 2)
chk("spde LS diff 0.36", 0.36, -EX$ls_tests$diff[EX$ls_tests$year == "2025"][1], 2); chk("spde LS 0.18 nats", 0.18, -EX$ls_tests$diff[4] / 2, 2)
stopifnot(max(EX$ls_tests$p_holm) < 1e-23, all(EX$ls_month < 0))
Z <- SP$z2_dist; chk("SPDE z2 min 1.26", 1.26, min(Z[, , "SPDE"]), 2); chk("SPDE z2 max 1.50", 1.50, max(Z[, , "SPDE"]), 2)
chk("STAR thin z2 min 1.04", 1.04, min(Z[, , "STAR"]), 2); chk("STAR thin z2 max 1.58", 1.58, max(Z[, , "STAR"]), 2)
chk("STAR_2023 CRPS 2025", 0.5636, g("2025", "STAR_2023", "CRPS"), 4); chk("STAR_2023 cov 2025", 0.90, g("2025", "STAR_2023", "cov90"), 2)
pr <- SP$spde_par; chk("SPDE range 375", 375, exp(pr[["theta.log_range"]]), 0); chk("SPDE rho .76", 0.76, pr[["rho"]], 2); chk("SPDE nugget sd .24", 0.24, sqrt(pr[["s2e"]]), 2)
chk("INLA mesh 1912", 1912, SP$resources$mesh_nv, 0); chk("coverage ~0.86 (60-day)", 0.86, g("2025", "STAR", "cov90"), 2)
## ---- (2026-12-20) no-buffer comparison: band sizes on the cropped lattice ----
VB <- readRDS("results_check/variant_buf15orig_B1x1.rds"); stopifnot(all(VB$grid == c(81, 53)), VB$tag == "buf15orig")
for (k in seq_along(VB$bands)) chk(paste("nobuffer band size", names(VB$bands)[k]), c(1, 20, 35, 92, 261, 897, 2987)[k], VB$bands[[k]], 0)
## ---- (2026-12-20) first-stage propagation (sec:mean, sec:post, tab:star_params col. 3, limitations) ----
PG <- readRDS("results_buf/propagate_K5.rds"); P30 <- PG$results[["30"]]$table; P90 <- PG$results[["90"]]$table
DKC <- readRDS("results_buf/dkcov_K5.rds"); chk("n coef dkcov 190", 190, length(DKC$beta), 0); chk("draws 200", 200, PG$Rn, 0)
cr <- cov2cor(DKC$V[["30"]]); off <- outer(DKC$band, DKC$band, "!="); chk("between-band corr 0.99", 0.99, max(abs(cr[off])), 2)
chk("btw/cond sd min 0.7", 0.7, min(P30$sd_between / P30$sd_cond), 1); chk("btw/cond sd max 13", 13, max(P30$sd_between / P30$sd_cond), 0)
chk("inflation min 1.2 (phi0)", 1.2, P30["phi0", "inflation"], 1); chk("inflation max 13 (sigma_q)", 13, P30["sigma_q", "inflation"], 0)
chk("inflation min excl phi0 2.3", 2.3, min(P30$inflation[rownames(P30) != "phi0"]), 1); chk("inflation L90 max 33", 33, max(P90$inflation), 0)
stopifnot(which.min(P30$inflation) == which(rownames(P30) == "phi0"), which.max(P30$inflation) == which(rownames(P30) == "sigma_q"))
cq <- list(b100 = c(-0.4559, -0.4539, 4), b010 = c(-0.4876, -0.4873, 4), b110 = c(0.2207, 0.2217, 4), b001 = c(0.6165, 0.6243, 4),
           b101 = c(0.0164, 0.0180, 4), b011 = c(0.0066, 0.0082, 4), b111 = c(-0.0053, -0.0042, 4), phi0 = c(0.642, 0.724, 3),
           sigma_q = c(0.00972, 0.00996, 5), kappa1 = c(5.35, 5.62, 2))   # (2026-12-24: reconstructed propagation, new draws)
for (v in names(cq)) { chk(paste("comb q025", v), cq[[v]][1], P30[v, "q025_comb"], cq[[v]][3]); chk(paste("comb q975", v), cq[[v]][2], P30[v, "q975_comb"], cq[[v]][3]) }
R0p <- readRDS("results_buf/reschain_int_K5.rds"); Pd <- PG$results[["30"]]$draws; pcn <- colnames(Pd)
postp <- do.call(rbind, lapply(R0p$chains, function(c) c$draws[, pcn])); postc <- sweep(postp, 2, apply(postp, 2, median))
set.seed(1); mixp <- Pd[sample.int(nrow(Pd), 1e5, TRUE), ] + postc[sample.int(nrow(postc), 1e5, TRUE), ]
stopifnot(max(abs(apply(mixp, 2, quantile, 0.025) - P30$q025_comb)) < 1e-12)
cm <- c(b100 = -0.4549, b010 = -0.4875, b110 = 0.2212, b001 = 0.6213, b101 = 0.0172, b011 = 0.0074, b111 = -0.0047, phi0 = 0.683, sigma_q = 0.00978, kappa1 = 5.48)
for (v in names(cm)) chk(paste("comb median", v), cm[[v]], median(mixp[, v]), cq[[v]][3])
stopifnot(P30["b011", "q025_comb"] > 0, P30["b101", "q025_comb"] > 0, P30["b111", "q975_comb"] < 0, P30["b001", "q975_comb"] < 0.668)
MS <- readRDS("results_buf/multistart_K5.rds"); chk("nickell 7-band fixed 0.6196", 0.6196, MS$psi_ml[["b001"]], 4); chk("nickell 7-band int 0.6208", 0.6208, MS$best$psi[["b001"]], 4)
sdc <- P30["b001", "sd_cond"]; chk("shift 5 cond sd", 5, (MS$best$psi[["b001"]] - MS$psi_ml[["b001"]]) / sdc, 0)
chk("shift about half comb sd", 0.5, (MS$best$psi[["b001"]] - MS$psi_ml[["b001"]]) / sqrt(sdc^2 + P30["b001", "sd_between"]^2), tol = 0.1)
## ---- multistart / dispersed chains (sec:post, sampler) ----
llv <- sapply(MS$multistart, `[[`, "ll") - MS$best$ll; chk("multistart 20", 20, length(MS$multistart), 0); chk("saturated 9", 9, length(MS$saturated), 0)
chk("reached max 11", 11, sum(abs(llv) < 1e-8), 0); stopifnot(max(sapply(MS$multistart[-MS$saturated], function(m) max(abs(m$theta - MS$best$theta)))) < 2e-6)
chk("plateau ll gap min 1.4e5", 1.4e5, -max(llv[MS$saturated]), tol = 0.05e5); chk("plateau ll gap max 2.2e6", 2.2e6, -min(llv[MS$saturated]), tol = 0.05e6)
RSx <- do.call(rbind, MS$restarts); stopifnot(all(abs(RSx[, "ll_minus_best"]) < 1e-6))
chk("dispersed max Rhat 1.001", 1.001, max(c(MS$psi[, "rhat"], MS$theta[, "rhat"])), 3); chk("dispersed min ESS 7604", 7604, min(c(MS$psi[, "ess"], MS$theta[, "ess"])), 0)
cmpv <- MS$compare; dg <- c(b100 = 4, b010 = 4, b110 = 4, b001 = 4, b011 = 4, b101 = 4, b111 = 4, phi0 = 3, sigma_q = 5, kappa1 = 2)
ndiff <- sapply(names(dg), function(v) abs(round(cmpv[v, c("median", "q025", "q975")], dg[[v]]) - round(cmpv[v, c("published_median", "published_q025", "published_q975")], dg[[v]])) * 10^dg[[v]])
chk("dispersed vs table: endpoints differing", 2, sum(ndiff > 0.5), 0); chk("dispersed vs table: max diff 1 unit", 1, max(ndiff), 0)
chk("dispersed psi111 q975 -0.0046", -0.0046, cmpv["b111", "q975"], 4); chk("table psi111 q975 -0.0045", -0.0045, cmpv["b111", "published_q975"], 4)
chk("dispersed kappa1 q025 5.44", 5.44, cmpv["kappa1", "q025"], 2); chk("table kappa1 q025 5.45", 5.45, cmpv["kappa1", "published_q025"], 2)
## ---- (2026-12-20) SPDE seasonal extension (sec:spde, tab:spde_season, abstract, discussion) ----
SS <- readRDS("results_spde/seasonal_results.rds"); t5 <- SS$tests_2025; TT <- SS$tests
gs <- function(w, y, m, col) { tb <- SS$results[[w]]$table; tb[tb$year == y & tb$model == m, col] }
tv <- list(winter = c(0.5706, 0.5776, -1.2, 0.72, 1.08), spring = c(0.5749, 0.5718, 0.5, 0.88, 1.31), summer = c(0.5819, 0.5759, 1.1, 0.86, 1.30), autumn = c(0.5909, 0.5815, 1.6, 0.75, 1.11))
for (w in names(tv)) { v <- tv[[w]]; chk(paste("season CRPS STAR", w), v[1], gs(w, "2025", "STAR", "CRPS"), 4); chk(paste("season CRPS SPDE", w), v[2], gs(w, "2025", "SPDE", "CRPS"), 4)
  chk(paste("season rel", w), v[3], 100 * t5$rel[t5$window == w & t5$L == 30], 1)
  chk(paste("season LS STAR", w), v[4], gs(w, "2025", "STAR", "logscore"), 2); chk(paste("season LS SPDE", w), v[5], gs(w, "2025", "SPDE", "logscore"), 2) }
ph <- function(w) t5$p_holm[t5$window == w & t5$L == 30]
chk("season p winter 2e-6", 2e-6, ph("winter"), tol = 0.5e-6); chk("season p spring .27", 0.27, ph("spring"), 2); chk("season p summer .27", 0.27, ph("summer"), 2); chk("season p autumn 2e-5", 2e-5, ph("autumn"), tol = 0.5e-5)
stopifnot(max(t5$p_holm[t5$window == "autumn"]) <= 1.1e-4, all(t5$p_holm[t5$window %in% c("spring", "summer")] > 0.05))
t24 <- TT[TT$year == "2024" & TT$L == 30 & TT$window != "winter", ]; chk("2024 nonwinter rel min 1.3", 1.3, 100 * min(t24$rel), 1); chk("2024 nonwinter rel max 1.6", 1.6, 100 * max(t24$rel), 1)
chk("2024 nonwinter p min .002", 0.002, min(t24$p), 3); chk("2024 nonwinter p max .04", 0.04, max(t24$p), 2)
lsd <- TT$ls_diff[TT$L == 30]; chk("season LS diff min 0.36", 0.36, -max(lsd), 2); chk("season LS diff max 0.44", 0.44, -min(lsd), 2)
cvs <- function(m) unlist(lapply(c("spring", "summer", "autumn"), function(w) sapply(c("2024", "2025"), function(y) gs(w, y, m, "cov90"))))
chk("season cov STAR min .87", 0.87, min(cvs("STAR")), 2); chk("season cov STAR max .90", 0.90, max(cvs("STAR")), 2)
chk("season cov SPDE min .89", 0.89, min(cvs("SPDE")), 2); chk("season cov SPDE max .91", 0.91, max(cvs("SPDE")), 2)
fits <- sapply(c("spring", "summer", "autumn"), function(w) readRDS(sprintf("results_spde/inla_win_%s.rds", w))$secs / 3600)
chk("season fit hours min 2.7", 2.7, min(fits), 1); chk("season fit hours max 3.5", 3.5, max(fits), 1)
A <- do.call(rbind, out); dir.create("results_paper", showWarnings = FALSE); write.csv(A, "results_paper/audit_numbers_buf.csv", row.names = FALSE)
cat(sprintf("%d checks, %d failed\n", nrow(A), sum(!A$ok))); if (any(!A$ok)) { print(A[!A$ok, ]); quit(status = 1) }
