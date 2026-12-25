## spde_exploratory.R -- (2026-12-19; reconstructed 2026-12-23) exploratory checks of the confirmatory STAR vs SPDE
## comparison, NOT pre-registered (Section 5.7): monthly mean CRPS and joint log score differences STAR - SPDE, and
## DM tests (L = 7/30/90) of the daily joint log score difference, Holm over the six tests.
## Input: results_spde/score_results.rds. Output: results_spde/exploratory.rds
src <- readLines("scripts/star_buf_test2025.R"); eval(parse(text = src[grep("^nw <- ", src):(grep("^S5 <- ", src) - 1)]))
SP <- readRDS("results_spde/score_results.rds"); yr <- format(SP$dates, "%Y"); mo <- as.integer(format(SP$dates, "%m"))
dc <- SP$day$STAR$crps - SP$day$SPDE$crps; dl <- SP$day$STAR$logscore - SP$day$SPDE$logscore
crps_month <- sapply(c("2024", "2025"), function(y) tapply(dc[yr == y], mo[yr == y], mean))
ls_month <- sapply(c("2024", "2025"), function(y) tapply(dl[yr == y], mo[yr == y], mean))
ls_tests <- do.call(rbind, lapply(c("2024", "2025"), function(y) do.call(rbind, lapply(c(7, 30, 90), function(Lb) {
  x <- dm(SP$day$STAR$logscore[yr == y], SP$day$SPDE$logscore[yr == y], Lb); data.frame(year = y, L = Lb, diff = x[["diff"]], stat = x[["stat"]], p = x[["p"]]) }))))
ls_tests$p_holm <- p.adjust(ls_tests$p, "holm")
share_days <- sapply(c("2024", "2025"), function(y) mean(dc[yr == y] < 0))
cat("months with STAR better (CRPS):", colSums(crps_month < 0), "| share of days:", round(share_days, 3), "\n"); print(format(ls_tests, digits = 3), row.names = FALSE)
saveRDS(list(crps_month = crps_month, ls_month = ls_month, ls_tests = ls_tests, share_days = share_days), "results_spde/exploratory.rds")
cat("wrote results_spde/exploratory.rds\n")
