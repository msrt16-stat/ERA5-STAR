## star_buf_chain_summary.R -- (2026-12-12) convergence and posterior summary of the 4 buffered-domain chains
## (star_buf_chain.R). Usage: Rscript scripts/star_buf_chain_summary.R  -> results_buf/chain_summary.rds
source(file.path("R", "star_conv2.R"))
chs <- lapply(1:4, function(k) readRDS(file.path("results_buf", sprintf("chain_%d.rds", k))))
psi_cols <- c("b100", "b010", "b110", "b001", "b011", "b101", "b111", "phi0", "sigma_q", "kappa1")
th <- conv_table(chs, "theta"); ps <- conv_table(chs, "draws", psi_cols)
bc <- grep("^B[0-9]:", colnames(chs[[1]]$draws), value = TRUE); be <- conv_table(chs, "draws", bc)
xn <- chs[[1]]$xnames; rownames(be) <- sapply(strsplit(bc, ":"), function(z) paste0(z[1], ":", xn[as.integer(z[2])]))
cat(sprintf("acceptance (post burn-in): %s | minutes per chain: %s\n", paste(sapply(chs, function(c) paste(round(c$acc_rate, 2), collapse = "/")), collapse = "  "),
            paste(round(sapply(chs, `[[`, "minutes")), collapse = " ")))
cat(sprintf("max R-hat %.4f | min ESS %.0f\n\n", max(c(th[, "rhat"], ps[, "rhat"], be[, "rhat"])), min(c(th[, "ess"], ps[, "ess"], be[, "ess"]))))
print(signif(ps[, c("median", "q025", "q975", "ess", "rhat")], 4))
saveRDS(list(theta = th, psi = ps, beta = be), file.path("results_buf", "chain_summary.rds"))
